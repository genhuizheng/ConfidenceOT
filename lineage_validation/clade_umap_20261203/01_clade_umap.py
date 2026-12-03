"""Joint RNA UMAP of the CRISPR lineage units: primary and metastasis cells in one embedding, coloured by CRISPR clade
(user 2026-12-03: "做umap，看看clade之间的RNA相似性，primary和metastasis混在一起"). Runs on TACC, where the counts are.

    python lineage_validation/clade_umap_20261203/01_clade_umap.py --units UNITS.tsv --bundles CRISPR_BUNDLES \
        --clades CELLS_TSV_GZ --out OUT [--unit-ids U ...] [--level L23]

Units: the UNITS.tsv rows of --level (default L23: the 5 KP-Tracer pooled family cases and the 4 Quinn mice), loaded by
the v3 worker's own Inputs (realdata_benchmark/v3_grid/worker.py), so the cells, counts and PCA seed are the OT runs'.
Configurations: 10_score_arms.py's CONFIGS (l5best ranknm256-midrank|none|scale|cos|pca50, logcpm_pca
logcpm|none|noscale|sqeuc|pca30). The coordinates are those v3_common.representations yields for the configuration, two
versions of each:
    ot   after within_side_split+mnncovlocal, the coordinates the OT cost is built from
    pre  the same PCA rows before that correction (captured at the call of run_local_benchmark.correct, not recomputed)
UMAP (umap-learn defaults: n_neighbors 15, min_dist 0.1; random_state 0) on source and target rows together, metric cosine
for the cos configurations and euclidean for sqeuc. Clades exactly as 10_score_arms.clade_of (KP A2 family/clade, Quinn
LineageGroup; minor / unassigned = no clade). Nothing is fitted, gated or scored.

Writes OUT/<unit>/<config>/umap.tsv.gz (observation_id, side, site, clade, umap_ot_1/2, umap_pre_1/2) and run.json
(correction diagnostics, cell counts, clade sizes, id agreement with the bundle). Refuses to overwrite a finished unit.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "realdata_benchmark" / "v3_grid"), str(REPO / "realdata_benchmark"), str(REPO / "src"),
                str(REPO / "cancer_metastasis"), str(REPO)]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


S10 = load_module("score_arms_10", REPO / "lineage_validation" / "rna_cnv_clade_20261123" / "10_score_arms.py")
W = load_module("v3_worker", REPO / "realdata_benchmark" / "v3_grid" / "worker.py")
v3 = W.v3
lb = v3.lb


def coordinates(spec: dict, S, T, seed: int, want: str):
    """(X, Y, X_pre, Y_pre, cos, diag) of configuration `want` (v3 config id with '|'). The correction is wrapped only
    to keep a copy of its inputs; its output is used unchanged."""
    seen = {}
    orig = lb.correct

    def keep(a, b, *k, **kw):
        seen["pre"] = (np.array(a, copy=True), np.array(b, copy=True))
        return orig(a, b, *k, **kw)

    lb.correct = keep
    try:
        for cid, X, Y, cos, diag in v3.representations(spec, S, T, seed):
            if cid == want:
                return X, Y, seen["pre"][0], seen["pre"][1], cos, diag
    finally:
        lb.correct = orig
    raise SystemExit(f"{want} not among the representations of its key")


def umap2(Z: np.ndarray, metric: str) -> np.ndarray:
    import umap
    return umap.UMAP(n_neighbors=15, min_dist=0.1, metric=metric, random_state=0).fit_transform(np.asarray(Z, np.float32))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--units", type=Path, required=True)
    ap.add_argument("--bundles", type=Path, required=True)
    ap.add_argument("--clades", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--level", default="L23")
    ap.add_argument("--unit-ids", nargs="*", default=None)
    a = ap.parse_args()

    units = pd.read_csv(a.units, sep="\t", dtype={"mouse": str})
    units = units[units.level == a.level]
    if a.unit_ids:
        units = units[units.unit_id.isin(a.unit_ids)]
    c = pd.read_csv(a.clades, sep="\t", usecols=["cell", "family", "clade"], dtype=str)
    ok = ~c.clade.fillna("").isin(S10.NO_CLADE)
    kp_map = dict(zip(c.cell[ok], c.family[ok] + "/" + c.clade[ok]))
    keys = {v3.key_name(s): s for s in v3.grid_keys()}
    inputs = W.Inputs()
    for _, u in units.iterrows():
        b = pickle.load(open(a.bundles / f"{u.unit_id}.pkl", "rb"))
        v = inputs.get(pd.Series({"unit_id": u.unit_id, "dataset": "kp", "units": str(a.units)}))
        S, T = v["S"], v["T"]
        sid, tid = np.asarray(S.obs_names.astype(str)), np.asarray(T.obs_names.astype(str))
        cs, ct = S10.clade_of(b, kp_map, sid, "source"), S10.clade_of(b, kp_map, tid, "target")
        for cname, (key, cfg) in S10.CONFIGS.items():
            d = a.out / u.unit_id / cname
            if (d / "umap.tsv.gz").exists():
                print(f"{u.unit_id} {cname}: exists, not overwritten", flush=True); continue
            t0 = time.perf_counter()
            X, Y, Xp, Yp, cos, diag = coordinates(keys[key.replace("__", "|")], S, T, v["seed"], cfg.replace("__", "|"))
            metric = "cosine" if cos else "euclidean"
            E, Ep = umap2(np.r_[X, Y], metric), umap2(np.r_[Xp, Yp], metric)
            site = np.r_[S.obs["site"].astype(str).to_numpy(), T.obs["site"].astype(str).to_numpy()]
            t = pd.DataFrame({"observation_id": np.r_[sid, tid], "side": ["primary"] * len(sid) + ["metastasis"] * len(tid),
                              "site": site, "clade": np.r_[cs, ct],
                              "umap_ot_1": E[:, 0], "umap_ot_2": E[:, 1], "umap_pre_1": Ep[:, 0], "umap_pre_2": Ep[:, 1]})
            d.mkdir(parents=True, exist_ok=True)
            t.to_csv(d / "umap.tsv.gz", sep="\t", index=False, compression="gzip")
            sizes = t[t.clade != ""].groupby(["clade", "side"]).size().unstack(fill_value=0)
            rec = {"unit": u.unit_id, "config": cname, "config_id": cfg, "metric": metric, "seed_pca": v["seed"],
                   "umap": {"n_neighbors": 15, "min_dist": 0.1, "random_state": 0}, "n_source": len(sid), "n_target": len(tid),
                   "source_ids_in_bundle": int(np.isin(sid, np.asarray(b["source_ids"]).astype(str)).sum()),
                   "target_ids_in_bundle": int(np.isin(tid, np.asarray(b["target_ids"]).astype(str)).sum()),
                   "no_clade": {"primary": int((cs == "").sum()), "metastasis": int((ct == "").sum())},
                   "clade_sizes": {k: {s: int(n) for s, n in r.items()} for k, r in sizes.iterrows()},
                   "correction": diag, "seconds": round(time.perf_counter() - t0, 1)}
            (d / "run.json").write_text(json.dumps(rec, indent=1, default=float))
            print(f"{u.unit_id} {cname}: {len(t)} cells, {len(sizes)} clades, {rec['seconds']} s", flush=True)


if __name__ == "__main__":
    main()

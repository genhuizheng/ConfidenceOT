"""ConfidenceOT on the 60 external-comparison units (PLAN.md "External OT methods", Scoring, last item: ConfidenceOT's
coupling metrics from its saved couplings). User request 2026-11-30: total transported mass, retained fraction, correct
matching mass on the retained x retained support, false asserted matching, rejection recall and false rejection, kept
apart; the uniform mass on rejected rows is never read as matching.

    python ot_depth_benchmark_20261117/score_confidenceot_ext.py --worklist splatter_ext/WORKLIST.tsv --out DIR [--procs 24]

Inputs per unit (no refit): the v3 grid row of the main configuration C1 = ranknm256-midrank|none|scale|cos|pca50 under
the UOT backbone (v3_grid_20261104) and the balanced backbone (v3_grid_bot_20261118): M4-E coupling_m4e.npz (float32,
rows / columns = source_ids / target_ids = the gate's cells) and cell_confidence.csv.gz (retained / rejected); truth
population_truth.tsv (group, should_reject); counts from source.h5ad / target.h5ad. Units = the distinct units of the
splatter_ext worklist.

Per unit x backbone (one row):
  total_transported_mass       sum of the coupling (float64 value saved with it); balanced backbone 1 by construction
  retained_fraction_{side}     share of the side's cells the gate retains
  rejection_recall_{side}      rejected share of should_reject cells (NaN when the side has none)
  false_rejection_{side}       rejected share of shared cells (NaN when the side has none)
  asserted_mass                coupling mass on retained x retained (run_local_benchmark.score)
  asserted_share               asserted_mass / total_transported_mass
  retained_correct_share       same-group mass / asserted_mass  (= 1 - false_asserted_share; NaN when nothing asserted)
  false_asserted_share         different-group mass / asserted_mass (run_local_benchmark.score)
  false_asserted_mass          different-group mass on retained x retained, unnormalised (run_local_benchmark.score;
                               the disjoint-case readout)
  retained_* depth metrics     otdb_common.group_metrics / depth_metrics on the retained x retained block
                               (depth_corr_count, depth_corr_count_within, depth_corr_feature, wrong_simdepth_mass, ...)
  full_correct_mass            correct-group share of the whole coupling, rejected rows included: kept only to show the
                               size of the uniform-mass effect, never as the matching readout
  mass_auroc_{side}            the external methods' threshold-free unmatched signal (run_external.coupling_metrics:
                               AUROC of low relative row / column mass for should_reject cells), on the whole coupling
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import otdb_common as oc  # noqa: E402

C1_DIR = "ranknm256-midrank__none/ranknm256-midrank__none__scale__cos__pca50"
GRIDS = {"uot": "/scratch/10119/ghzheng/OT_project/v3_grid_20261104/splatter/rows",
         "balanced": "/scratch/10119/ghzheng/OT_project/v3_grid_bot_20261118/splatter/rows"}


def auroc(score, label):
    from scipy.stats import rankdata
    label = np.asarray(label, bool)
    if label.all() or (~label).all():
        return np.nan
    r = rankdata(score); n1 = label.sum(); n0 = (~label).sum()
    return float((r[label].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def score_unit(task):
    u, backbone, out = task["unit"], task["backbone"], Path(task["out"])
    f = out / f"{u['unit']}__{backbone}.tsv"
    if f.exists():
        return str(f)
    try:
        run = Path(GRIDS[backbone]) / u["unit"] / C1_DIR
        z = np.load(run / "coupling_m4e.npz")
        P = z["coupling"].astype(np.float64)
        src, tgt = z["source_ids"].astype(str), z["target_ids"].astype(str)
        total = float(z["total_mass_float64"]) if "total_mass_float64" in z else float(P.sum())
        cc = pd.read_csv(run / "cell_confidence.csv.gz")
        cc = cc[cc.method == "M4-E"]
        tr = pd.read_csv(u["truth"], sep="\t")
        side_rows = {}
        for side, ids, h5 in (("source", src, u["source"]), ("target", tgt, u["target"])):
            g = cc[cc.side == side].set_index("observation_id").reindex(ids)
            t = tr[tr.side == side].set_index("observation_id").reindex(ids)
            if g.retained.isna().any() or t.group.isna().any():
                raise ValueError(f"{side}: ids of coupling, gates and truth do not match")
            import anndata as ad
            A = ad.read_h5ad(h5)
            X = A.X.tocsr()
            cnt = pd.DataFrame({"nc": np.asarray(X.sum(1)).ravel().astype(float), "nf": np.diff(X.indptr).astype(float)},
                               index=[str(x) for x in A.obs_names])
            key = ids if set(ids).issubset(cnt.index) else t.cell_id.astype(str).to_numpy()
            cnt = cnt.reindex(key)
            if cnt.nc.isna().any():
                raise ValueError(f"{side}: counts do not match the coupling ids")
            side_rows[side] = {"ret": g.retained.to_numpy(bool), "grp": t.group.astype(str).to_numpy(),
                               "rej_truth": t.should_reject.to_numpy(bool), "nc": cnt.nc.to_numpy(), "nf": cnt.nf.to_numpy()}
        s, t = side_rows["source"], side_rows["target"]
        row = {k: u[k] for k in ("level", "replicate", "pair_id", "case", "unit")} | {
            "method": "confidenceot_c1", "backbone": backbone, "n_source": len(src), "n_target": len(tgt),
            "total_transported_mass": total}
        for side, d in (("source", s), ("target", t)):
            rej, pos = ~d["ret"], d["rej_truth"]
            row[f"n_unmatched_{side}"] = int(pos.sum())
            row[f"retained_fraction_{side}"] = float(d["ret"].mean())
            row[f"rejection_recall_{side}"] = float(rej[pos].mean()) if pos.any() else np.nan
            row[f"false_rejection_{side}"] = float(rej[~pos].mean()) if (~pos).any() else np.nan
        keep = np.outer(s["ret"], t["ret"])
        A_ = P * keep
        same = s["grp"][:, None] == t["grp"][None, :]
        asserted = float(A_.sum()); wrong = float((A_ * ~same).sum())
        row |= {"asserted_mass": asserted, "asserted_share": asserted / total if total > 0 else np.nan,
                "retained_correct_share": (asserted - wrong) / asserted if asserted > 0 else np.nan,
                "false_asserted_share": wrong / asserted if asserted > 0 else np.nan, "false_asserted_mass": wrong}
        if asserted > 0:
            gm = oc.group_metrics(A_, s["grp"], t["grp"], s["nc"], t["nc"])
            dm = oc.depth_metrics(A_, s["nc"], t["nc"], s["nf"], t["nf"])
            row |= {f"retained_{k}": v for k, v in (gm | dm).items() if k != "transported_mass"}
        full = oc.group_metrics(P, s["grp"], t["grp"], s["nc"], t["nc"])
        row["full_correct_mass"] = full.get("correct_mass", np.nan)
        rs, cs = P.sum(1) / P.sum() * P.shape[0], P.sum(0) / P.sum() * P.shape[1]
        row["mass_auroc_source"] = auroc(-rs, s["rej_truth"]); row["mass_auroc_target"] = auroc(-cs, t["rej_truth"])
        out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([row]).to_csv(f.with_suffix(".tmp"), sep="\t", index=False)
        f.with_suffix(".tmp").rename(f)
        return str(f)
    except Exception:
        (out / f"{u['unit']}__{backbone}.error.txt").write_text(traceback.format_exc()[-3000:])
        return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--worklist", type=Path, required=True); p.add_argument("--out", type=Path, required=True)
    p.add_argument("--procs", type=int, default=8)
    a = p.parse_args()
    wl = pd.read_csv(a.worklist, sep="\t")
    units = {}
    for j in wl.job:
        j = json.loads(j)
        m = j["meta"]
        units[m["unit"]] = {**m, "source": j["source"], "target": j["target"], "truth": j["truth"]}
    tasks = [{"unit": u, "backbone": b, "out": str(a.out / "rows")} for u in units.values() for b in GRIDS]
    print(f"{len(units)} units x {len(GRIDS)} backbones = {len(tasks)} tasks", flush=True)
    from multiprocessing import Pool
    with Pool(a.procs) as pool:
        done = [r for r in pool.imap_unordered(score_unit, tasks) if r]
    print(f"{len(done)} of {len(tasks)} scored", flush=True)
    parts = [pd.read_csv(x, sep="\t") for x in sorted((a.out / "rows").glob("*.tsv"))]
    if parts:
        pd.concat(parts, ignore_index=True).to_csv(a.out / "CONFIDENCEOT_C1_EXT_METRICS.tsv", sep="\t", index=False)
    errs = sorted((a.out / "rows").glob("*.error.txt"))
    print(f"{len(errs)} errors", flush=True)


if __name__ == "__main__":
    main()

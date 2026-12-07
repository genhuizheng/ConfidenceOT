"""Joint UMAP per mouse (RNA; with --cnv also CNV and RNA + CNV): every primary and metastasis cell of the mouse in one
embedding, coloured by CRISPR clade
(user 2026-12-03: "混在一起每个小鼠做umap"; 2026-12-06: CNV and the RNA+CNV combined). Runs on TACC.

    python lineage_validation/clade_umap_20261203/01_clade_umap.py --units UNITS.tsv --bundles CRISPR_BUNDLES \
        --clades CELLS_TSV_GZ --out OUT [--mice M ...]

Cells: the union of the cells of every UNITS.tsv unit of the mouse (KP-Tracer: the L1 pairs and L23 family cases; Quinn:
the L23 LL -> all-tissue case), each loaded by the v3 worker's own Inputs (realdata_benchmark/v3_grid/worker.py), so
exactly the cells and raw counts the OT runs read; a cell that appears in several units is kept once (its counts are
checked identical). No cell is removed. Side: primary = a unit's source, metastasis = a unit's target. Site: the
tumour / tissue sample (L1: the unit's source / target sample; L23: obs site).

Representation, RNA only, no OT correction (there is no pair here): 10_score_arms.py's CONFIGS, built with the grid's own
pieces (factorial_common.encode_sides -> rb_common.pca_coordinates: the N_HVG = 2,000 top-variance encoded genes over all
the mouse's cells, gene scaling if the configuration has it, PCA with seed 20260831 -> unit rows for cos):
    l5best      ranknm256-midrank, scale, cos, 50 PCs
    logcpm_pca  logCPM, noscale, sqeuc, 30 PCs
With --cnv, a third representation (user 2026-12-06: "包括RNA，CNV的"):
    cnv         each cell's infercnvpy profile (the per-mouse / per-experiment runs the RNA+CNV OT arms read: KP
                kp_tracer_confidenceot/cnv_profiles/infercnvpy_mouse, Quinn quinn2021_confidenceot/cnv_profiles/
                infercnvpy_experiment), reduced by 02_run_pair.cnv_coordinates unchanged (value - 1, PCA 30, seed 20260831)
                on all the mouse's cells; a cell without a profile stops the mouse (reported, not dropped)
    l5best_cnv, logcpm_pca_cnv   RNA + CNV as the rna_cnv OT arms build it (02_run_pair.py, --representation-source
                rna_cnv, beta 1): the RNA block and the CNV block side by side, each divided by the square root of its
                median primary-metastasis squared distance (02_run_pair's median_pair_scale, rng seeded as 02_run_pair
                with index 0), so the squared distance is c_rna / median + c_cnv / median
UMAP (umap-learn defaults: n_neighbors 15, min_dist 0.1; random_state 0), metric cosine for cos and euclidean for sqeuc,
cnv and the RNA + CNV blocks.
Clades as 10_score_arms.clade_of: KP A2 family/clade (CELLS_TSV_GZ), Quinn LineageGroup (the mouse's bundles); minor /
unassigned = no clade. Nothing is fitted, gated or scored.

Writes OUT/<mouse>/<config>/umap.tsv.gz (observation_id, side, site, clade, umap_1, umap_2) and run.json (units used,
cell and gene counts, clade sizes). Refuses to overwrite a finished mouse x configuration.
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

SEED = 20260831
CNV_ROOT = {"KPTracer": Path("/scratch/10119/ghzheng/OT_project/kp_tracer_confidenceot/cnv_profiles/infercnvpy_mouse"),
            "Quinn2021": Path("/scratch/10119/ghzheng/OT_project/quinn2021_confidenceot/cnv_profiles/infercnvpy_experiment")}
CNV_PCS = 30


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


S10 = load_module("score_arms_10", REPO / "lineage_validation" / "rna_cnv_clade_20261123" / "10_score_arms.py")
W = load_module("v3_worker", REPO / "realdata_benchmark" / "v3_grid" / "worker.py")
RP = load_module("run_pair_02_umap", REPO / "cancer_metastasis" / "02_run_pair.py")
v3 = W.v3
fc = v3.fc


def mouse_cells(units: pd.DataFrame, units_path: Path):
    """(primary AnnData, metastasis AnnData, units used): every unit's cells once, counts checked identical."""
    import anndata as ad
    import scipy.sparse as sp
    inputs, store, used = W.Inputs(), {"source": None, "target": None}, []
    for _, u in units.iterrows():
        v = inputs.get(pd.Series({"unit_id": u.unit_id, "dataset": "kp", "units": str(units_path)}))
        used.append(u.unit_id)
        for side, A in (("source", v["S"]), ("target", v["T"])):
            A = ad.AnnData(X=sp.csr_matrix(A.X), obs=A.obs.copy(), var=pd.DataFrame(index=A.var_names.astype(str)))
            if "site" not in A.obs or u.level == "L1":
                A.obs["site"] = str(u.source if side == "source" else u.target)
            A.obs = A.obs[["site"]].astype(str)
            old = store[side]
            if old is None:
                store[side] = A; continue
            ov = A.obs_names.isin(old.obs_names)
            if ov.any():
                genes = A.var_names.intersection(old.var_names)
                a_, o_ = A[ov][:, genes].X, old[A.obs_names[ov]][:, genes].X
                if (sp.csr_matrix(a_) != sp.csr_matrix(o_)).nnz:
                    raise SystemExit(f"{u.unit_id} {side}: counts of a repeated cell differ between units")
            if (~ov).any():
                store[side] = ad.concat([old, A[~ov]], join="inner", index_unique=None)
    both = store["source"].obs_names.intersection(store["target"].obs_names)
    if len(both):
        raise SystemExit(f"{len(both)} cells are a source in one unit and a target in another")
    return store["source"], store["target"], used


def lineage_map(bundles: Path, unit_ids) -> dict:
    """Quinn LineageGroup per cell from the mouse's bundles (10_score_arms.clade_of's source of Quinn clades)."""
    lab = {}
    for uid in unit_ids:
        f = bundles / f"{uid}.pkl"
        if not f.exists():
            continue
        b = pickle.load(open(f, "rb"))
        for side in ("source", "target"):
            for i, l in zip(np.asarray(b[f"{side}_ids"]).astype(str), np.asarray(b[f"{side}_lineage"]).astype(str)):
                if lab.setdefault(i, l) != l:
                    raise SystemExit(f"{i}: lineage differs between bundles")
    return lab


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--units", type=Path, required=True)
    ap.add_argument("--bundles", type=Path, required=True)
    ap.add_argument("--clades", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--mice", nargs="*", default=None, help="dataset_mouse, e.g. KPTracer_3724 Quinn2021_10k")
    ap.add_argument("--cnv", action="store_true", help="also cnv, l5best_cnv and logcpm_pca_cnv")
    ap.add_argument("--only", nargs="*", default=None,
                    help="only these representations (l5best logcpm_pca cnv l5best_cnv logcpm_pca_cnv)")
    a = ap.parse_args()
    import scipy.sparse as sp
    import rb_common as rb
    from confidenceot.preprocessing import unit_rows

    units = pd.read_csv(a.units, sep="\t", dtype={"mouse": str})
    units["mouse_id"] = units.dataset + "_" + units.mouse
    c = pd.read_csv(a.clades, sep="\t", usecols=["cell", "family", "clade"], dtype=str)
    ok = ~c.clade.fillna("").isin(S10.NO_CLADE)
    kp_map = dict(zip(c.cell[ok], c.family[ok] + "/" + c.clade[ok]))
    keys = {v3.key_name(s): s for s in v3.grid_keys()}
    for mouse, mu in units.groupby("mouse_id", sort=True):
        if a.mice and mouse not in a.mice:
            continue
        names = list(S10.CONFIGS) + (["cnv"] + [f"{k}_cnv" for k in S10.CONFIGS] if a.cnv else [])
        todo = [k for k in names if (not a.only or k in a.only) and not (a.out / mouse / k / "umap.tsv.gz").exists()]
        if not todo:
            print(f"{mouse}: exists, not overwritten", flush=True); continue
        t0 = time.perf_counter()
        S, T, used = mouse_cells(mu, a.units)
        sid, tid = np.asarray(S.obs_names.astype(str)), np.asarray(T.obs_names.astype(str))
        if mu.dataset.iloc[0] == "KPTracer":
            clade = np.array([kp_map.get(i, "") for i in np.r_[sid, tid]], dtype=object)
        else:
            lab = lineage_map(a.bundles, mu.unit_id)
            clade = np.array([lab.get(i, "") for i in np.r_[sid, tid]], dtype=object)
            clade[np.isin(clade, list(S10.NO_CLADE))] = ""
        load_s = round(time.perf_counter() - t0, 1)
        cache = {}

        def rna(cname):
            if cname not in cache:
                key, cfg = S10.CONFIGS[cname]
                parts = cfg.split("__")                      # key, ds, scale, cost, pcaN
                scale, cost, n_pcs = parts[2] == "scale", parts[3], int(parts[4].removeprefix("pca"))
                se, te, _, _ = fc.encode_sides(keys[key.replace("__", "|")], S, T)
                joint = sp.vstack([sp.csr_matrix(se.X), sp.csr_matrix(te.X)], format="csr")
                P, sel = rb.pca_coordinates(joint, fc.N_HVG, n_pcs, scale, False, SEED)
                cache[cname] = (unit_rows(P) if cost == "cos" else P, cfg, cost, int(len(sel)), int(joint.shape[1]), int(P.shape[1]))
            return cache[cname]

        def cnv():
            if "cnv" not in cache:
                ds, m = mouse.split("_", 1)
                X, Y, crec = RP.cnv_coordinates(CNV_ROOT[ds], ds, m, sid, tid, n_pcs=CNV_PCS, seed=SEED)
                cache["cnv"] = (np.r_[X, Y], crec)
            return cache["cnv"]

        n = len(sid)
        for cname in todo:
            t1 = time.perf_counter()
            if cname == "cnv":
                C, crec = cnv()
                cfg, metric = f"infercnvpy|pca{CNV_PCS}|euclidean", "euclidean"
                n_hvg, n_genes, n_pcs_used = None, crec["genes"], crec["pcs"]
            elif cname.endswith("_cnv"):
                R, rcfg, _, n_hvg, n_genes, n_pcs_r = rna(cname.removesuffix("_cnv"))
                K, crec = cnv(); crec = dict(crec)
                rng = np.random.default_rng(SEED + 1)    # 02_run_pair: seed + index * 104729 + 1, index 0
                rs = RP.median_pair_scale(R[:n], R[n:], rng=rng); cs_ = RP.median_pair_scale(K[:n], K[n:], rng=rng)
                C = np.hstack([R / np.sqrt(rs), K / np.sqrt(cs_)]).astype(np.float32)
                crec.update(rna_block_scale=float(rs), cnv_block_scale=float(cs_), cnv_weight=1.0)
                cfg, metric, n_pcs_used = f"{rcfg} + infercnvpy|pca{CNV_PCS}", "euclidean", n_pcs_r + crec["pcs"]
            else:
                C, cfg, cost, n_hvg, n_genes, n_pcs_used = rna(cname); crec = None
                metric = "cosine" if cost == "cos" else "euclidean"
            import umap
            E = umap.UMAP(n_neighbors=15, min_dist=0.1, metric=metric, random_state=0).fit_transform(np.asarray(C, np.float32))
            t = pd.DataFrame({"observation_id": np.r_[sid, tid], "side": ["primary"] * len(sid) + ["metastasis"] * len(tid),
                              "site": np.r_[S.obs["site"].to_numpy(), T.obs["site"].to_numpy()], "clade": clade,
                              "umap_1": E[:, 0], "umap_2": E[:, 1]})
            d = a.out / mouse / cname; d.mkdir(parents=True, exist_ok=True)
            t.to_csv(d / "umap.tsv.gz", sep="\t", index=False, compression="gzip")
            sizes = t[t.clade != ""].groupby(["clade", "side"]).size().unstack(fill_value=0)
            rec = {"mouse": mouse, "config": cname, "config_id": cfg, "metric": metric, "seed_pca": SEED,
                   "n_hvg": n_hvg, "n_genes": n_genes, "n_pcs": n_pcs_used, "cnv": crec,
                   "umap": {"n_neighbors": 15, "min_dist": 0.1, "random_state": 0}, "units": used,
                   "n_primary": len(sid), "n_metastasis": len(tid),
                   "sites": t.groupby(["side", "site"]).size().rename("n").reset_index().to_dict("records"),
                   "no_clade": {"primary": int((clade[:len(sid)] == "").sum()), "metastasis": int((clade[len(sid):] == "").sum())},
                   "clade_sizes": {k: {s: int(n) for s, n in r.items()} for k, r in sizes.iterrows()},
                   "seconds_load": load_s, "seconds": round(time.perf_counter() - t1, 1)}
            (d / "run.json").write_text(json.dumps(rec, indent=1, default=float))
            print(f"{mouse} {cname}: {len(t)} cells ({len(used)} units), {len(sizes)} clades, {rec['seconds']} s", flush=True)


if __name__ == "__main__":
    main()

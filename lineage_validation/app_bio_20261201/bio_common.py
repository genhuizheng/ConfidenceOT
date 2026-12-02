"""Shared helpers for the biological re-analysis of the application OT results (user brief 2026-12-01: biology first).

Data: local copies of the TACC unit inputs, gates and ConfidenceOT-UOT couplings in results/app_bio_20261201/ (gitignored),
best preprocessing `ranknm256-midrank|none|scale|cos|pca50`, M4-E. Nothing here refits ConfidenceOT-UOT; alternative
solvers (BOT exact / entropic, gate-free UOT, ConfidenceOT-BOT) are fitted only on a few focused units, on the OT's own
rebuilt coordinates, through ot_depth_benchmark_20261117/otdb_common.py (fixed settings, no sweep).
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
# Paths are overridable so the same code runs on TACC (DATA = the TACC project root, whose layout the local copies mirror).
REPO = Path(os.environ.get("CONFIDENCEOT_REPO", HERE.parents[1]))
DATA = Path(os.environ.get("APP_BIO_DATA", REPO / "results/app_bio_20261201"))
OUT = Path(os.environ.get("APP_BIO_OUT", DATA / "analysis"))
FM_ROOT = Path(os.environ.get("APP_BIO_FM", DATA / "four_methods"))
TACC_ROOT = "/scratch/10119/ghzheng/OT_project/"
CFG_DIR = "ranknm256-midrank__none/ranknm256-midrank__none__scale__cos__pca50"
SEED_BASE = 20261112
_GMT = Path(os.environ.get("APP_BIO_GMT", REPO / "results/reference"))
GMT_HS = _GMT / "msigdb_human/h.all.v2025.1.Hs.symbols.gmt"
GMT_MM = _GMT / "msigdb_mouse/mh.all.2025.1.Mm.symbols.gmt"
for p in (REPO / "realdata_benchmark", REPO / "realdata_benchmark" / "splatter_local", REPO / "src", REPO / "cancer_metastasis",
          REPO / "ot_depth_benchmark_20261117", REPO):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))


def local(path: str) -> Path:
    return DATA / str(path).replace(TACC_ROOT, "")


def manifest(dataset: str) -> pd.DataFrame:
    base = DATA / ("larry_20261112" if dataset == "larry" else f"app_search_20261117/{dataset}")
    m = pd.read_csv(base / "manifest.csv")
    for s in ("source", "target"):
        m[f"{s}_h5ad"] = [str(local(x)) for x in m[f"{s}_h5ad"]]
    return m


def row_dir(dataset: str, unit: str) -> Path:
    base = "larry_20261112/v3" if dataset == "larry" else f"app_search_20261117/{dataset}/ot_20261123"
    return DATA / base / "rows" / unit / CFG_DIR


def load_unit(dataset: str, unit: str):
    import anndata as ad
    m = manifest(dataset); i = int(np.flatnonzero(m.pair_id.astype(str) == unit)[0]); r = m.iloc[i]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    S.obs_names = S.obs_names.astype(str); T.obs_names = T.obs_names.astype(str)
    return S, T, i


def gates(dataset: str, unit: str):
    cc = pd.read_csv(row_dir(dataset, unit) / "cell_confidence.csv.gz", usecols=["method", "side", "observation_id", "rejected"])
    cc = cc[cc.method == "M4-E"]; cc["observation_id"] = cc.observation_id.astype(str)
    return {s: cc[cc.side == s].set_index("observation_id").rejected.astype(bool) for s in ("source", "target")}


def coupling(dataset: str, unit: str, S, T):
    """ConfidenceOT-UOT M4-E coupling reordered to S / T obs order."""
    z = np.load(row_dir(dataset, unit) / "coupling_m4e.npz")
    P = z["coupling"].astype(np.float64)
    ps = pd.Index(z["source_ids"].astype(str)).get_indexer(S.obs_names); pt = pd.Index(z["target_ids"].astype(str)).get_indexer(T.obs_names)
    assert (ps >= 0).all() and (pt >= 0).all()
    return P[np.ix_(ps, pt)]


def coordinates(S, T, index: int):
    """The OT's own C1 coordinates (otdb_common.grid_coordinates = worker.py route 'larry'), then the cost 02_run_pair builds."""
    import otdb_common as oc
    X, Y, _ = oc.grid_coordinates(S, T, SEED_BASE + index, "C1")
    C, Xc, Yc, scale, rng = oc.cost_matrix(X, Y, True, index)
    return C, Xc, Yc, scale, rng


def run_json(dataset: str, unit: str) -> dict:
    return json.loads((row_dir(dataset, unit) / "run.json").read_text())


def lognorm(A, target=1e4):
    X = A.X.tocsr() if sp.issparse(A.X) else sp.csr_matrix(A.X)
    tot = np.asarray(X.sum(1)).ravel()
    Y = sp.diags(target / np.maximum(tot, 1)) @ X
    Y.data = np.log1p(Y.data)
    return Y.tocsr(), tot


def thin_to(A, depth: int, seed: int):
    """Binomial thinning of each cell to `depth` total counts (cells below it keep their counts and are flagged)."""
    X = A.X.tocsr().astype(np.int64) if sp.issparse(A.X) else sp.csr_matrix(A.X).astype(np.int64)
    tot = np.asarray(X.sum(1)).ravel(); rng = np.random.default_rng(seed)
    out = X.copy().astype(np.float64)
    for i in range(X.shape[0]):
        s, e = X.indptr[i], X.indptr[i + 1]
        if tot[i] > depth:
            out.data[s:e] = rng.binomial(X.data[s:e], depth / tot[i])
    out.eliminate_zeros()
    return out.tocsr(), tot >= depth


def read_gmt(path: Path) -> dict:
    out = {}
    for line in Path(path).read_text().splitlines():
        f = line.split("\t")
        out[f[0]] = [g for g in f[2:] if g]
    return out


def score(Xlog: sp.csr_matrix, var_names, genes) -> np.ndarray:
    idx = pd.Index(var_names).get_indexer([g for g in genes if g in set(var_names)]); idx = idx[idx >= 0]
    return np.asarray(Xlog[:, idx].mean(1)).ravel() if len(idx) else np.full(Xlog.shape[0], np.nan)


def wilcoxon_rank(Xlog, var_names, grp: np.ndarray, min_cells=10):
    """Per-gene rank-sum statistic (z) of group True vs False, genes detected in >= min_cells cells of the contrast."""
    import anndata as ad
    import scanpy as sc
    keep = np.flatnonzero(np.asarray((Xlog > 0).sum(0)).ravel() >= min_cells)
    names = pd.Index(np.asarray(var_names)[keep]).astype(str)
    A = ad.AnnData(Xlog[:, keep].tocsr(), obs=pd.DataFrame({"g": np.where(grp, "in", "out")}, index=[str(i) for i in range(len(grp))]),
                   var=pd.DataFrame(index=ad.utils.make_index_unique(names)))
    A.uns["log1p"] = {"base": None}
    sc.tl.rank_genes_groups(A, "g", groups=["in"], reference="out", method="wilcoxon", n_genes=A.n_vars, tie_correct=True)
    r = A.uns["rank_genes_groups"]
    t = pd.DataFrame({"gene": [x[0] for x in r["names"]], "z": [x[0] for x in r["scores"]], "log2fc": [x[0] for x in r["logfoldchanges"]]})
    t["gene"] = t.gene.str.replace(r"-\d+$", "", regex=True)
    return t.drop_duplicates("gene").set_index("gene")


def prerank(stat: pd.Series, gmt: Path, seed=20261201, permutations=1000):
    """Hallmark prerank; None when gseapy is not installed (TACC venv): the DE table is then ranked locally by 16_."""
    try:
        import gseapy
    except ImportError:
        return None
    rnk = stat.dropna().sort_values(ascending=False)
    rnk = rnk[~rnk.index.duplicated()]
    res = gseapy.prerank(rnk=rnk, gene_sets=str(gmt), permutation_num=permutations, seed=seed, min_size=15, max_size=500,
                         outdir=None, verbose=False, threads=4)
    t = res.res2d.copy()
    t["NES"] = t["NES"].astype(float); t["FDR q-val"] = t["FDR q-val"].astype(float)
    return t[["Term", "NES", "FDR q-val", "Lead_genes"]].rename(columns={"FDR q-val": "fdr"})


# ----------------------------------------------------------------------------------------------- four-method fits (10_)
METHODS = ["BOT", "UOT", "ConfidenceOT-BOT", "ConfidenceOT-UOT"]


def four_methods(job: str):
    """(S, T, fits, info): S / T restricted to the fitted cells (same order as the couplings); fits[method] = dict(P, sg, tg)
    with sg / tg = retained masks (all True for the gate-free methods). Rows / columns of rejected cells are zeroed."""
    import anndata as ad
    d = FM_ROOT / job
    info = json.loads((d / "fit.json").read_text())
    cells = pd.read_csv(d / "cells.tsv.gz", sep="\t", dtype={"cell": str})
    S, T, _ = load_unit(info["dataset"], info["unit"])
    S = S[cells[cells.side == "source"].cell.to_numpy()].copy(); T = T[cells[cells.side == "target"].cell.to_numpy()].copy()
    z = np.load(d / "couplings.npz")
    fits = {}
    for m in ["BOT_exact"] + METHODS:
        if f"{m}__coupling" not in z:
            continue
        P = z[f"{m}__coupling"].astype(np.float64)
        sg = z[f"{m}__source_gate"] if f"{m}__source_gate" in z else np.ones(P.shape[0], bool)
        tg = z[f"{m}__target_gate"] if f"{m}__target_gate" in z else np.ones(P.shape[1], bool)
        P[~sg, :] = 0; P[:, ~tg] = 0
        fits[m] = {"P": P, "sg": sg, "tg": tg}
    prod = cells.set_index(["side", "cell"]).production_rejected
    return S, T, fits, info, prod

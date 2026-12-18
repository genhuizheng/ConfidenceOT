"""Zebrafish main figure, UMAP-driven redesign (user 2026-12-17). Main figure only.

Two stages.
  embed (TACC, CPU env, full cells): ONE joint display embedding of every untreated cell (uninjured, 3, 7, 30 dpi;
      140,379 cells, no subsample, no cap). The l5best representation path of the production fits is applied to all
      four time points together: ranknm256-midrank encoding (factorial_common.encode_sides), 2,000 top-variance
      genes, gene scaling, PCA 50, unit rows (cosine); no cross-sample correction (display only; the production
      couplings and gates are read, never refitted). UMAP: cosine, 30 neighbours, min_dist 0.3, seed 20261217, on
      (i) all cells and (ii) the fibroblast-lineage cells (all 'Fibroblasts (*)' types + epicardium) and (iii) the
      Myelin cells, each on the same joint PCA coordinates.
      Per cell: time, Cell, heart, AV, Cell_type, the production gate as target of the previous pair (gate_prev) and
      as source of the next pair (gate_next), the three UMAPs, and log-normalised expression (1e4, log1p) of a marker
      panel.
  plot (local): main figure from that table + the existing full-cell tables of 32_ / 33_ (flows, retained vs rejected
      genes) + the hallmark GSEA of the retained-vs-rejected ranking (zebrafish genes mapped to human orthologs).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
UNITS = ("Zebrafish_untreated_Ctrl_to_3dpi", "Zebrafish_untreated_3dpi_to_7dpi", "Zebrafish_untreated_7dpi_to_30dpi")
TIMES = ("Ctrl", "3dpi", "7dpi", "30dpi")
EPI = ("Epicardium (Atrium)", "Epicardium (Ventricle)")
MARKERS = ("col11a1a", "col12a1a", "postnb", "fn1b", "mmp2", "dcn", "lum", "col6a1", "tnc", "tagln", "loxl2a", "tnfaip6",
           "nppc", "spock3", "tcf21", "aldh1a2", "col1a1a", "mbpa", "mbpb", "mpz", "plp1b", "pmp22b", "sox10", "s100a10b",
           "anxa2a", "junba")
SEED = 20261217
N_PCS = 50


def lognorm(X):
    import scipy.sparse as sp
    X = sp.csr_matrix(X, dtype=np.float32)
    tot = np.asarray(X.sum(1)).ravel()
    L = sp.diags(1e4 / np.maximum(tot, 1)) @ X
    L.data = np.log1p(L.data)
    return L.tocsr()


def gate_table(zf: Path, u: str, side: str, n: int, cells: pd.Series) -> np.ndarray:
    c = pd.read_csv(zf / "l5best" / u / "cells.tsv.gz", sep="\t", dtype={"Cell": str}, keep_default_na=False)
    s = c[c.side == side].reset_index(drop=True)
    assert len(s) == n and (s.order.to_numpy() == np.arange(n)).all(), (u, side)
    assert (s.Cell.astype(str).to_numpy() == cells.to_numpy()).all(), (u, side, "cell ids")
    return s.retained.astype(str).str.lower().eq("true").to_numpy()


def stage_embed(a) -> None:
    import anndata as ad
    import umap
    import scipy.sparse as sp
    for p in (a.repo / "realdata_benchmark", a.repo / "cancer_metastasis", a.repo / "src", a.repo):
        sys.path.insert(0, str(p))
    import factorial_common as fc
    import rb_common as rb
    from common import gene_keys
    man = pd.read_csv(a.root / "manifest.csv").set_index("pair_id")
    files = {"Ctrl": man.loc[UNITS[0], "source_h5ad"], "3dpi": man.loc[UNITS[0], "target_h5ad"],
             "7dpi": man.loc[UNITS[1], "target_h5ad"], "30dpi": man.loc[UNITS[2], "target_h5ad"]}
    A = {t: ad.read_h5ad(files[t]) for t in TIMES}
    # each pair has its own input files: the intermediate time point must hold the same cells, in the same order,
    # in the target file of the earlier pair and the source file of the later pair
    for t, u in (("3dpi", UNITS[1]), ("7dpi", UNITS[2])):
        other = ad.read_h5ad(man.loc[u, "source_h5ad"], backed="r")
        assert (other.obs["Cell"].astype(str).to_numpy() == A[t].obs["Cell"].astype(str).to_numpy()).all(), t
        assert list(other.var_names) == list(A[t].var_names), t
        other.file.close()
    k0 = list(gene_keys(A["Ctrl"]))
    for t in TIMES[1:]:
        assert list(gene_keys(A[t])) == k0, f"gene keys differ: {t}"
    a.out.mkdir(parents=True, exist_ok=True)
    meta = []
    for t in TIMES:
        o = A[t].obs
        m = pd.DataFrame({"time": t, "order": np.arange(A[t].n_obs), "Cell": o["Cell"].astype(str).to_numpy(),
                          "heart": o["orig.ident"].astype(str).to_numpy(), "AV": o["AV"].astype(str).to_numpy(),
                          "Cell_type": o["Cell_type"].astype(str).to_numpy()})
        n = A[t].n_obs
        m["gate_prev"] = gate_table(a.zf, UNITS[TIMES.index(t) - 1], "target", n, m.Cell) if t != "Ctrl" else np.nan
        m["gate_next"] = gate_table(a.zf, UNITS[TIMES.index(t)], "source", n, m.Cell) if t != "30dpi" else np.nan
        meta.append(m)
    tab = pd.concat(meta, ignore_index=True)
    rest = ad.concat([A[t] for t in TIMES[1:]], join="outer", merge="first", index_unique=None)
    assert list(gene_keys(rest)) == k0
    spec = next(s for s in fc.grid() if s["ds"] == "none" and s.get("encoding") == "ranknm" and s.get("K") == 256
                and s.get("tie") == "midrank" and bool(s["scale"]) and s["cost"] == "cos")
    se, te, _, info = fc.encode_sides(spec, A["Ctrl"], rest)
    joint = sp.vstack([sp.csr_matrix(se.X), sp.csr_matrix(te.X)], format="csr")
    P, sel = rb.pca_coordinates(joint, fc.N_HVG, N_PCS, True, True, SEED)
    print("joint PCA", P.shape, "encoded genes", info["encoded_genes"], flush=True)
    del joint, se, te

    def emb(mask):
        return umap.UMAP(n_neighbors=30, min_dist=0.3, metric="cosine", random_state=SEED).fit_transform(P[mask])

    ct = tab.Cell_type
    groups = {"": np.ones(len(tab), bool), "fib_": (ct.str.startswith("Fibroblasts (") | ct.isin(EPI)).to_numpy(),
              "my_": (ct == "Myelin cells").to_numpy()}
    for pre, m in groups.items():
        e = emb(m)
        tab[f"{pre}umap1"] = np.nan; tab[f"{pre}umap2"] = np.nan
        tab.loc[m, f"{pre}umap1"], tab.loc[m, f"{pre}umap2"] = e[:, 0], e[:, 1]
        print("umap", pre or "all", int(m.sum()), flush=True)
    # marker expression (log-normalised on all genes of each time point's own counts)
    var = pd.Index(A["Ctrl"].var_names.astype(str))
    gi = [g for g in MARKERS if g in var]
    E = np.vstack([lognorm(A[t].X)[:, [var.get_loc(g) for g in gi]].toarray() for t in TIMES])
    tab = pd.concat([tab, pd.DataFrame(E, columns=[f"expr_{g}" for g in gi])], axis=1)
    tab.to_csv(a.out / "zf_main_cells.tsv.gz", sep="\t", index=False)
    log = {"cells": int(len(tab)), "by_time": tab.time.value_counts().to_dict(), "encoded_genes": info["encoded_genes"],
           "n_pcs": N_PCS, "hvg": int(len(sel)), "markers_found": gi,
           "fibroblast_lineage_cells": int(groups["fib_"].sum()), "myelin_cells": int(groups["my_"].sum()),
           "gate_prev_retained": {t: int(tab[(tab.time == t)].gate_prev.eq(True).sum()) for t in TIMES[1:]},
           "gate_next_retained": {t: int(tab[(tab.time == t)].gate_next.eq(True).sum()) for t in TIMES[:-1]}}
    (a.out / "zf_main_embed_log.json").write_text(json.dumps(log, indent=1, default=str))
    print("all done", flush=True)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=("embed", "plot"))
    p.add_argument("--root", type=Path, help="full-cell zebrafish inputs (manifest.csv)")
    p.add_argument("--zf", type=Path, help="31_zebrafish_full_ot.py output (zf_full_20261216)")
    p.add_argument("--repo", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path, default=HERE / "fig_zf_main")
    a = p.parse_args()
    if a.stage == "embed":
        stage_embed(a)
    else:
        from zf_main_plot import stage_plot  # local plotting module, same directory
        stage_plot(a)


if __name__ == "__main__":
    main()

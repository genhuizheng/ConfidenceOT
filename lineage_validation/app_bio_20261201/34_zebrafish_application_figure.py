"""Zebrafish heart regeneration application figure (user 2026-12-17): fibroblast remodelling + Myelin / Schwann-like cells.

Two stages.
  embed (TACC, CPU env, full cells): per-cell panel data that no existing table holds.
      For the untreated 3 dpi -> 7 dpi and 7 dpi -> 30 dpi units of the primary configuration (l5best, job 1241553,
      zf_full_20261216), every fibroblast-lineage cell (all 'Fibroblasts (*)' types + Epicardium (Atrium / Ventricle)) on
      both sides is embedded with UMAP in the PRODUCTION coordinates of that unit (coords.npz X / Y: the l5best
      ranknm256-midrank|scale|cos|pca50 space the OT cost was computed in; metric cosine, n_neighbors 30, min_dist 0.3,
      random_state 20261217). Selection is by author cell type only (every cell of those types, no subsample, no cap).
      Written per cell: side, order, Cell, heart, Cell_type, retained (production gate), UMAP 1/2, and log-normalised
      expression (1e4 scaling, log1p; the convention of 33_) of a small marker panel.
  plot (local): reads that per-cell table plus the existing full-cell tables of 32_ (zf_bio_20261217/tables) and 33_
      (zf_two_stories_20261217/tables), writes every number it plots to fig_zf_application/panel_data/, and draws
      Figure_Zebrafish_Overview, Figure_Zebrafish_Biology and Figure_Zebrafish_S_Rejection (.pdf/.svg/.png).
      No coupling is rebuilt and no ConfidenceOT fit is run in either stage.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EMBED_UNITS = ("Zebrafish_untreated_3dpi_to_7dpi", "Zebrafish_untreated_7dpi_to_30dpi")
EPI = ("Epicardium (Atrium)", "Epicardium (Ventricle)")
MARKERS = ("col11a1a", "col12a1a", "postnb", "fn1b", "mmp2", "dcn", "lum", "tnc", "tagln", "nppc", "tcf21", "aldh1a2",
           "col1a1a", "col5a1", "rbp4", "selenop", "spock3", "sox7")
SEED = 20261217


def fibro_lineage(ct: pd.Series) -> np.ndarray:
    return (ct.str.startswith("Fibroblasts (") | ct.isin(EPI)).to_numpy()


def lognorm(X):
    import scipy.sparse as sp
    X = sp.csr_matrix(X, dtype=np.float32)
    tot = np.asarray(X.sum(1)).ravel()
    L = sp.diags(1e4 / np.maximum(tot, 1)) @ X
    L.data = np.log1p(L.data)
    return L.tocsr()


def stage_embed(a) -> None:
    import anndata as ad
    import umap
    man = pd.read_csv(a.root / "manifest.csv").set_index("pair_id")
    a.out.mkdir(parents=True, exist_ok=True)
    log = {}
    for u in EMBED_UNITS:
        d = a.zf / "l5best" / u
        c = pd.read_csv(d / "cells.tsv.gz", sep="\t", dtype={"orig.ident": str, "Cell_type": str, "Cell": str},
                        keep_default_na=False)
        c["retained"] = c.retained.astype(str).str.lower().eq("true")
        z = np.load(d / "coords.npz", allow_pickle=False)
        parts, coords = [], []
        for side, key in (("source", "X"), ("target", "Y")):
            s = c[c.side == side].reset_index(drop=True)
            assert (s.order.to_numpy() == np.arange(len(s))).all() and len(s) == z[key].shape[0], (u, side)
            A = ad.read_h5ad(man.loc[u, f"{side}_h5ad"])
            assert (A.obs.Cell_type.astype(str).to_numpy() == s.Cell_type.to_numpy()).all(), (u, side)
            m = fibro_lineage(s.Cell_type)
            var = pd.Index(A.var_names.astype(str))
            L = lognorm(A.X[np.flatnonzero(m)])
            gi = [g for g in MARKERS if g in var]
            E = L[:, [var.get_loc(g) for g in gi]].toarray()
            t = s.loc[m, ["side", "order", "Cell", "orig.ident", "time", "Cell_type", "retained"]].reset_index(drop=True)
            t = t.rename(columns={"orig.ident": "heart"})
            t = pd.concat([t, pd.DataFrame(E, columns=[f"expr_{g}" for g in gi])], axis=1)
            parts.append(t); coords.append(np.asarray(z[key][m], dtype=np.float64))
        tab = pd.concat(parts, ignore_index=True)
        C = np.vstack(coords)
        emb = umap.UMAP(n_neighbors=30, min_dist=0.3, metric="cosine", random_state=SEED).fit_transform(C)
        tab["umap1"], tab["umap2"] = emb[:, 0], emb[:, 1]
        tab.to_csv(a.out / f"embed_{u}.tsv.gz", sep="\t", index=False)
        log[u] = {"cells": int(len(tab)), "source_cells": int((tab.side == "source").sum()),
                  "target_cells": int((tab.side == "target").sum()),
                  "by_type_side_retained": {f"{k[0]}|{k[1]}|{k[2]}": int(v) for k, v in
                                            tab.groupby(["side", "Cell_type", "retained"]).size().items()},
                  "markers_found": [g for g in MARKERS if f"expr_{g}" in tab.columns]}
        print("embed", u, len(tab), flush=True)
    (a.out / "embed_log.json").write_text(json.dumps(log, indent=1))
    print("all done", flush=True)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=("embed", "plot"))
    p.add_argument("--root", type=Path, help="full-cell zebrafish inputs (manifest.csv)")
    p.add_argument("--zf", type=Path, help="31_zebrafish_full_ot.py output (zf_full_20261216)")
    p.add_argument("--out", type=Path, default=HERE / "fig_zf_application")
    a = p.parse_args()
    if a.stage == "embed":
        stage_embed(a)
    else:
        from zf_figure_plot import stage_plot  # local plotting module, same directory
        stage_plot(a)


if __name__ == "__main__":
    main()

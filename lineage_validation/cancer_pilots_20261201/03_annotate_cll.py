"""CLL pilot (GSE111014, Rendeiro et al. 2020): call CLL cells per patient without the authors' processed space.

  1. Broad type per cell = highest mean log1p CP10k marker score: B (CD79A, CD79B, MS4A1, CD19), T (CD3D, CD3E, CD2),
     NK (NKG7, GNLY, KLRD1), monocyte (LYZ, CD14, S100A8, FCGR3A), other (none expressed).
  2. CLL cells are monoclonal: per patient, the dominant immunoglobulin light chain among B cells (kappa = IGKC; lambda =
     IGLC2 + IGLC3) is the malignant clone's. cll_cell = B and light-chain counts of the dominant class > the other class.
     B cells with the other light chain are kept as 'B (other light chain)' (normal B cells), not as CLL.
Writes obs columns broad_type, light_chain, cll_cell; prints counts per sample.

    python -I 03_annotate_cll.py <in.h5ad> <out.h5ad>
"""
from __future__ import annotations

import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

MARK = {"B": ["CD79A", "CD79B", "MS4A1", "CD19"], "T": ["CD3D", "CD3E", "CD2"], "NK": ["NKG7", "GNLY", "KLRD1"],
        "monocyte": ["LYZ", "CD14", "S100A8", "FCGR3A"]}


def main(inp, outp):
    import anndata as ad
    A = ad.read_h5ad(inp)
    X = A.X.tocsr().astype(np.float64); tot = np.asarray(X.sum(1)).ravel()
    L = sp.diags(1e4 / np.maximum(tot, 1)) @ X; L.data = np.log1p(L.data)
    vn = pd.Index(A.var_names)
    sc = pd.DataFrame({k: np.asarray(L[:, vn.get_indexer([g for g in v if g in vn])].mean(1)).ravel() for k, v in MARK.items()}, index=A.obs_names)
    broad = sc.idxmax(1).where(sc.max(1) > 0, "other")
    kap = np.asarray(X[:, vn.get_indexer(["IGKC"])].sum(1)).ravel()
    lam = np.asarray(X[:, vn.get_indexer([g for g in ("IGLC2", "IGLC3") if g in vn])].sum(1)).ravel()
    lc = np.where(kap > lam, "kappa", np.where(lam > kap, "lambda", "none"))
    A.obs["broad_type"] = broad.to_numpy(); A.obs["light_chain"] = lc
    cll = np.zeros(A.n_obs, bool)
    for p in A.obs.patient.unique():
        m = (A.obs.patient == p).to_numpy() & (broad.to_numpy() == "B")
        k, l = (lc[m] == "kappa").sum(), (lc[m] == "lambda").sum()
        dom = "kappa" if k >= l else "lambda"
        cll |= m & (lc == dom)
        print(p, "B cells", int(m.sum()), "kappa", int(k), "lambda", int(l), "dominant", dom, f"{max(k, l) / max(k + l, 1):.2f}")
    A.obs["cll_cell"] = cll
    A.obs["cell_state"] = np.where(cll, "CLL", np.where(broad.to_numpy() == "B", "B (other light chain)", broad.to_numpy()))
    print(pd.crosstab(A.obs["sample"], A.obs["cell_state"]).to_string())
    A.write_h5ad(outp, compression="gzip")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

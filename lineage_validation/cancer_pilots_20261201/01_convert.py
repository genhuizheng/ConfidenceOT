"""Convert the three pilot GEO deposits to AnnData (integer counts, cells x genes, no filtering beyond the authors' own).

  GSE150949  Oren et al. 2021 Nature (Watermelon), PC9 + osimertinib 300 nM: days 0 / 3 / 7 / 14; day 14 sorted into
             mCherry high / med / low gates; expressed lineage barcodes.        -> watermelon_pc9.h5ad
  GSE247688  França et al. 2024 Nature, Kuramochi + olaparib: C (naive), T10.P / T320.P (acute 9 days at 10 / 320 uM),
             T10.A / T320.A (adapted by dose escalation), two replicate pools R1 / R2.  -> kuramochi_acute_adapted.h5ad
  GSE111014  Rendeiro et al. 2020 Nat Commun, CLL patients on ibrutinib: CLL1 d0/120, CLL5 d0/30/150, CLL6 d0/30/120/280,
             CLL8 d0/30/120 (PBMC).                                              -> cll_ibrutinib.h5ad
Downloaded files are data: this script lives outside the download directory and is run with python -I.

    python -I 01_convert.py <raw_dir> <out_dir>
"""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp


def read_dense_csv(path, chunks=2000):
    """genes x cells CSV (first column gene) -> (cells x genes csr int32, genes, cells)."""
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split(",")
    # R write.csv puts an empty first field before the cell names; some deposits omit it (then every field is a cell)
    cells = [h.strip('"') for h in (header[1:] if header[0] in ("", '""') else header)]
    blocks, genes = [], []
    for df in pd.read_csv(path, index_col=0, chunksize=chunks):
        genes += [str(g) for g in df.index]
        v = df.to_numpy()
        assert np.allclose(v, np.round(v)), "non-integer counts"
        blocks.append(sp.csr_matrix(v.astype(np.int32)))
    X = sp.vstack(blocks).T.tocsr()
    assert len(cells) == X.shape[0], (len(cells), X.shape)
    return X, genes, cells


def main(raw: Path, out: Path):
    import anndata as ad
    out.mkdir(parents=True, exist_ok=True)
    # Watermelon
    X, genes, cells = read_dense_csv(raw / "GSE150949/GSE150949_pc9_count_matrix.csv.gz")
    meta = pd.read_csv(raw / "GSE150949/GSE150949_metaData_with_lineage.txt.gz", sep="\t", index_col=0)
    A = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index(cells, name="cell")), var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    A.var_names_make_unique()
    print("watermelon matrix", A.shape, "meta", meta.shape, "overlap", len(A.obs_names.intersection(meta.index)))
    A = A[A.obs_names.intersection(meta.index)].copy()
    A.obs = meta.loc[A.obs_names].copy()
    for c in ("sample_name", "sample_type", "time_point", "lineage_barcode"):
        A.obs[c] = A.obs[c].astype(str)
    A.write_h5ad(out / "watermelon_pc9.h5ad", compression="gzip")
    # Kuramochi
    X, genes, cells = read_dense_csv(raw / "GSE247688/GSE247688_kuramochi_counts_all_C_P10_P320_T10_T320.csv.gz")
    A = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index(cells, name="cell")), var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    A.var_names_make_unique()
    A.obs["sample"] = [c.split("_", 1)[1] for c in A.obs_names]
    A.obs["condition"] = A.obs["sample"].str.rsplit(".", n=1).str[0]
    A.obs["replicate"] = A.obs["sample"].str.rsplit(".", n=1).str[1]
    g1 = pd.read_csv(raw / "GSE247688/GSE247688_kuramochi_C_P10_P320_T10_T320_metadata_g1.tsv.gz", sep="\t", index_col=0)
    A.obs["in_author_g1_subset"] = A.obs_names.isin(g1.index)
    print("kuramochi", A.shape, A.obs["sample"].value_counts().to_dict())
    A.write_h5ad(out / "kuramochi_acute_adapted.h5ad", compression="gzip")
    # CLL
    M = scipy.io.mmread(gzip.open(raw / "GSE111014/GSE111014_matrix.mtx.gz")).tocsc()
    genes = pd.read_csv(raw / "GSE111014/GSE111014_genes.tsv.gz", sep="\t", header=None)
    bcs = pd.read_csv(raw / "GSE111014/GSE111014_barcodes.tsv.gz", sep="\t", header=None)[0].astype(str)
    X = M.T.tocsr()
    assert np.allclose(X.data, np.round(X.data)), "non-integer counts"
    A = ad.AnnData(X.astype(np.int32), obs=pd.DataFrame(index=pd.Index(bcs, name="cell")),
                   var=pd.DataFrame({"gene_id": genes[0].to_numpy()}, index=pd.Index(genes[1].astype(str), name="gene")))
    A.var_names_make_unique()
    s = A.obs_names.str.split("-", n=1).str[1].str.replace("scRNA-seq_", "", regex=False)
    A.obs["sample"] = s; A.obs["patient"] = s.str.split("_").str[0]; A.obs["day"] = s.str.split("_d").str[1].astype(int)
    print("cll", A.shape, A.obs["sample"].value_counts().to_dict())
    A.write_h5ad(out / "cll_ibrutinib.h5ad", compression="gzip")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))

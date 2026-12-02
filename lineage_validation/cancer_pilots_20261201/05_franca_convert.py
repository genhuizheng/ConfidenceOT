"""França et al. 2024 Nature (resistance continuum), escalation series -> AnnData (integer counts, authors' filtered cells).

  GSE206125  Kuramochi (BRCA2-mutant HGSOC) + olaparib, inDrop: C (bc_ctrlI), 1, 2.5, 5, 10, 20, 40, 80, 160, 320 uM.
             G1 cells carry the authors' continuum state S1-S5 (metadata_g1 'State').
  GSE247684  A375 (BRAF V600E melanoma) + dabrafenib: C, 30, 60, 125, 250, 500 nM, 1, 2, 4 uM (labels T003 ... T4);
             PC9 (EGFR-mutant LUAD) + osimertinib: C, 8, 16, 32, 75, 150, 300, 600 nM, 1.2 uM (T0008 ... T1.2), and P1.2
             (acute 9 days at 1.2 uM from naive). G1 cells carry the authors' Seurat cluster (A375 res 0.4, PC9 res 0.2).
Each escalation stage is a population grown to confluence at one dose and used to seed the next (serial ancestry).
Cumulative culture days per stage (Fig. 1a / Extended Data Fig. 1e,g, as reported by the literature check; read from the
figure, not from a table) are stored in obs['cum_day'].

    python -I 05_franca_convert.py <raw_dir> <out_dir>
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module  # noqa: E402

conv = import_module("01_convert")
KU = {"bc_ctrlI": ("C", 0.0, 6), "bc_1uM": ("T1", 1, 16), "bc_2.5uM": ("T2.5", 2.5, 39), "bc_5uM": ("T5", 5, 69), "bc_10uM": ("T10", 10, 119),
      "bc_20uM": ("T20", 20, 139), "bc_40uM": ("T40", 40, 179), "bc_80uM": ("T80", 80, 224), "bc_160uM": ("T160", 160, 271),
      "bc_320uM": ("T320", 320, 311)}
A375 = {"C": (0.0, 5), "T003": (0.03, 15), "T006": (0.06, 22), "T0125": (0.125, 28), "T0250": (0.25, 34), "T05": (0.5, 41),
        "T1": (1, 48), "T2": (2, 53), "T4": (4, 58)}
PC9 = {"C": (0.0, 5), "T0008": (0.008, 12), "T0016": (0.016, 21), "T0032": (0.032, 30), "T0075": (0.075, 37), "T0150": (0.15, 45),
       "T0300": (0.3, 51), "T0600": (0.6, 58), "T1.2": (1.2, 68), "P1.2": (1.2, np.nan)}


def main(raw: Path, out: Path):
    import anndata as ad
    out.mkdir(parents=True, exist_ok=True)
    X, genes, cells = conv.read_dense_csv(raw / "GSE206125/GSE206125_kuramochi_all_C_to_T320.csv.gz")
    A = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index(cells, name="cell")), var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    A.var_names_make_unique()
    pre = A.obs_names.str.replace(r"_[0-9]+\.[0-9]+$", "", regex=True)
    A.obs["stage"] = [KU[p][0] for p in pre]; A.obs["dose_uM"] = [KU[p][1] for p in pre]; A.obs["cum_day"] = [KU[p][2] for p in pre]
    g1 = pd.read_csv(raw / "GSE206125/GSE206125_kuramochi_C_to_T320_metadata_g1.tsv.gz", sep="\t", index_col=0)
    A.obs["author_state_g1"] = g1["State"].reindex(A.obs_names).fillna("not G1").astype(str).to_numpy()
    print("kuramochi escalation", A.shape, A.obs.stage.value_counts().to_dict(), "G1 matched", int((A.obs.author_state_g1 != "not G1").sum()))
    A.write_h5ad(out / "franca_kuramochi_escalation.h5ad", compression="gzip")
    for name, fn, meta, table, ccol in (("a375", "GSE247684_a375_all_C_to_T4.csv.gz", "GSE247684_a375_metadata_g1.tsv.gz", A375, "cluster_id_res0.4"),
                                        ("pc9", "GSE247684_pc9_all_C_to_T1.2_P1.2.csv.gz", "GSE247684_pc9_metadata_g1.tsv.gz", PC9, "cluster_id_res0.2")):
        X, genes, cells = conv.read_dense_csv(raw / "GSE247684" / fn)
        A = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index(cells, name="cell")), var=pd.DataFrame(index=pd.Index(genes, name="gene")))
        A.var_names_make_unique()
        st = A.obs_names.str.replace(r"^[ACGT]+-1_", "", regex=True)
        A.obs["stage"] = st; A.obs["dose_uM"] = [table[s][0] for s in st]; A.obs["cum_day"] = [table[s][1] for s in st]
        g1 = pd.read_csv(raw / "GSE247684" / meta, sep="\t", index_col=0)
        A.obs["author_cluster_g1"] = g1[ccol].reindex(A.obs_names).astype("Int64").astype(str).replace("<NA>", "not G1").to_numpy()
        print(name, A.shape, A.obs.stage.value_counts().to_dict(), "G1 matched", int((A.obs.author_cluster_g1 != "not G1").sum()))
        A.write_h5ad(out / f"franca_{name}.h5ad", compression="gzip")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))

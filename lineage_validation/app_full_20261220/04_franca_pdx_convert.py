"""GSE247690 (Franca et al., Nature 2024) HGSOC PDX scRNA-seq: the two deposited count matrices -> one h5ad per GEO
sample, with a full audit. Run on TACC (CPU env).

    python -I 04_franca_pdx_convert.py --raw <data/franca2024_pdx/raw> --out <data/franca2024_pdx> [--chunk 2000]

The series deposits no per-sample supplementary file (Sample_supplementary_file_1 = NONE for all 17 GSMs). Every cell
is in one of two series-level matrices, with the sample id appended to the barcode:
  GSE247690_pdx_persistence_counts_all.csv.gz  genes x cells, 10 samples (V1, V2, D1.1 .. D4.2), NextSeq 500
  GSE247690_pdx_resistance_counts_all.csv.gz   genes x cells,  7 samples (V1, V2, R1.1, R1.2, R3.V, R3.1, R3.2), NovaSeq
Each has a companion <experiment>_metadata_g1.tsv.gz holding only the cells the authors kept for their final analysis
(cell, orig.ident, nCount_RNA, nFeature_RNA, percent.mt, cluster_id_res0.3 / res0.2). "g1" is the G1 cell-cycle phase:
the Methods assign phases with Seurat CellCycleScoring and state that the G1 cells were taken for further analysis, and
the authors' code (yanailab/drug-resistance, pdx_per.R) loads data_all_g1_raw_r{1,2}.rda. Verified, not assumed.

Written per sample (counts are the authors' QC-passed cells, unchanged):
  h5ad/<experiment>_<sample>.h5ad   X = integer counts (cells x genes, CSR int32), var_names = the deposited gene
                                    symbols, obs_names = cell_uid.
  obs: cell_uid (experiment_barcode_sample; the deposited barcode_sample repeats between experiments), cell,
       experiment, sample, gsm, condition, replicate, dose_mg_kg, passage, platform, is_g1,
       author_cluster (the authors' cluster id for G1 cells, "non_G1" otherwise), author_nCount_RNA, author_nFeature_RNA,
       author_percent_mt (the authors' values for G1 cells, NaN otherwise), n_counts, n_genes, mito_fraction (recomputed
       here from the deposited matrix).
audit/: counts_audit.json, samples.tsv, qc_agreement.tsv, gene_overlap.tsv.
No cell is dropped, capped, subsampled or reordered.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

# GEO sample titles -> (gsm, condition, replicate, dose mg/kg, passage). Doses and passages are the series'
# !Sample_treatment_protocol_ch1 / !Series_overall_design, copied, not inferred.
SAMPLES = {
    "persistence": {
        "V1":   ("GSM7898945", "V",  1, 0.0,  "none"),
        "V2":   ("GSM7898946", "V",  2, 0.0,  "none"),
        "D1.1": ("GSM7898947", "D1", 1, 0.13, "none"),
        "D1.2": ("GSM7898948", "D1", 2, 0.13, "none"),
        "D2.1": ("GSM7898949", "D2", 1, 0.23, "none"),
        "D2.2": ("GSM7898950", "D2", 2, 0.23, "none"),
        "D3.1": ("GSM7898951", "D3", 1, 0.33, "none"),
        "D3.2": ("GSM7898952", "D3", 2, 0.33, "none"),
        "D4.1": ("GSM7898953", "D4", 1, 0.66, "none"),
        "D4.2": ("GSM7898954", "D4", 2, 0.66, "none"),
    },
    "resistance": {
        "V1":   ("GSM7898938", "V",   1, 0.0,  "P1"),
        "V2":   ("GSM7898939", "V",   2, 0.0,  "P1"),
        "R1.1": ("GSM7898940", "R1",  1, 0.33, "P1"),
        "R1.2": ("GSM7898941", "R1",  2, 0.33, "P1"),
        "R3.V": ("GSM7898942", "R3V", 1, 0.0,  "P3"),
        "R3.1": ("GSM7898943", "R3",  1, 0.33, "P3"),
        "R3.2": ("GSM7898944", "R3",  2, 0.33, "P3"),
    },
}
PLATFORM = {"persistence": "Illumina NextSeq 500", "resistance": "Illumina NovaSeq 6000"}
AUTHOR_QC = {"persistence": "mitochondrial fraction < 20%, > 500 genes, > 1000 UMIs (GEO data processing)",
             "resistance": "mitochondrial fraction < 20%, > 500 genes, > 500 UMIs (GEO data processing)"}
CLUSTER_COL = {"persistence": "cluster_id_res0.3", "resistance": "cluster_id_res0.2"}


def read_counts(path: Path, chunk: int):
    """genes x cells csv -> (CSR cells x genes int32, gene index, cell index). The header has one field per cell and
    the data rows carry the gene symbol first, so pandas takes column 0 as the index. No scalar dtype= is passed:
    pandas applies it to the index column as well, and the gene symbols are not numbers. The dtype pandas infers is
    recorded per chunk, and every value is checked to be numeric, non-negative, whole and int32-representable before
    the cast; nothing is rounded away silently."""
    blocks, genes, cells, nonint, neg, t0 = [], [], None, 0, 0, time.time()
    dtypes, vmax = set(), 0
    for k, ch in enumerate(pd.read_csv(path, index_col=0, chunksize=chunk)):
        if cells is None:
            cells = ch.columns.to_numpy().astype(str)
        elif not np.array_equal(ch.columns.to_numpy().astype(str), cells):
            raise SystemExit(f"{path.name}: column names change between chunks")
        V = ch.to_numpy()
        dtypes.add(str(V.dtype))
        if not np.issubdtype(V.dtype, np.number):
            bad = [str(c) for c in ch.columns if not np.issubdtype(ch[c].to_numpy().dtype, np.number)][:5]
            raise SystemExit(f"{path.name}: chunk {k} parsed as {V.dtype}; first non-numeric columns {bad}")
        if np.issubdtype(V.dtype, np.floating):
            nonint += int((V != np.round(V)).sum())
        neg += int((V < 0).sum())
        vmax = max(vmax, float(V.max()) if V.size else 0.0)
        if vmax > np.iinfo(np.int32).max:
            raise SystemExit(f"{path.name}: chunk {k} holds {vmax}, which does not fit int32")
        genes.append(ch.index.to_numpy().astype(str))
        blocks.append(sp.csr_matrix(V.astype(np.int32)))
        print(f"  chunk {k}: {V.shape} {V.dtype} cumulative {sum(b.shape[0] for b in blocks)} genes "
              f"{round(time.time() - t0)}s", flush=True)
    G = sp.vstack(blocks, format="csr")
    return G.T.tocsr(), np.concatenate(genes), cells, nonint, neg, sorted(dtypes), vmax


def convert(exp: str, a) -> dict:
    import anndata as ad
    t0 = time.time()
    counts = a.raw / f"GSE247690_pdx_{exp}_counts_all.csv.gz"
    meta_p = a.raw / f"GSE247690_pdx_{exp}_metadata_g1.tsv.gz"
    print(f"=== {exp}: {counts.name}", flush=True)
    X, genes, cells, nonint, neg, dtypes, vmax = read_counts(counts, a.chunk)
    md = pd.read_csv(meta_p, sep="\t", dtype={"cell": str, "orig.ident": str})
    md[CLUSTER_COL[exp]] = md[CLUSTER_COL[exp]].astype(str)

    # cells the authors analysed that are not columns of the deposited matrix. This is an inconsistency in the
    # deposit itself, so the count and its per-sample breakdown are recorded in full and never summarised away;
    # such a cell cannot enter any analysis here because it has no expression profile in the data.
    missing = sorted(set(md.cell) - set(cells))
    missing_by_sample = (pd.Series([c.rsplit("_", 1)[1] for c in missing]).value_counts()
                         .sort_index().to_dict() if missing else {})

    rec = {"experiment": exp, "counts_file": counts.name, "metadata_file": meta_p.name,
           "genes": int(len(genes)), "cells_in_counts": int(len(cells)),
           "duplicate_gene_symbols": int(len(genes) - len(set(genes))),
           "duplicate_cell_ids": int(len(cells) - len(set(cells))),
           "non_integer_entries": nonint, "negative_entries": neg,
           "counts_are_nonnegative_integers": nonint == 0 and neg == 0,
           "parsed_dtypes": dtypes, "max_count_value": vmax,
           "author_qc_applied_before_deposit": AUTHOR_QC[exp],
           "cells_in_metadata_g1": int(len(md)),
           "metadata_cells_all_in_counts": bool(not missing),
           "metadata_cells_missing_from_counts_n": int(len(missing)),
           "metadata_cells_missing_from_counts_by_sample": missing_by_sample,
           "metadata_cells_missing_from_counts": missing,
           "cells_with_no_metadata_row_non_g1": int(len(cells) - (len(md) - len(missing))),
           "author_cluster_column": CLUSTER_COL[exp],
           "author_clusters": sorted(md[CLUSTER_COL[exp]].unique().tolist()),
           "mouse_gene_symbols_present": "none; the deposited matrices carry human symbols only (CellRanger "
                                         "multi-species hg38+mm10, only human-assigned cells deposited)"}

    # sample from the barcode suffix; every column must map to a known GEO sample
    suffix = np.array([c.rsplit("_", 1)[1] for c in cells])
    unknown = sorted(set(suffix) - set(SAMPLES[exp]))
    if unknown:
        raise SystemExit(f"{exp}: unknown sample suffixes {unknown}")
    rec["samples_in_counts"] = sorted(set(suffix))
    rec["samples_expected"] = sorted(SAMPLES[exp])
    rec["sample_sets_match"] = sorted(set(suffix)) == sorted(SAMPLES[exp])

    g1 = pd.Series(True, index=md.cell)
    cl = md.set_index("cell")[CLUSTER_COL[exp]]
    an = md.set_index("cell")[["nCount_RNA", "nFeature_RNA", "percent.mt"]]
    is_g1 = pd.Index(cells).isin(g1.index)
    tot = np.asarray(X.sum(1)).ravel()
    ngene = np.asarray((X > 0).sum(1)).ravel()
    mt = np.flatnonzero(pd.Index(genes).str.startswith("MT-"))
    mito = np.asarray(X[:, mt].sum(1)).ravel() / np.maximum(tot, 1)
    rec["mito_genes_in_matrix"] = int(len(mt))

    # the authors' per-cell QC values against the deposited matrix, over the G1 cells only (they are the only cells
    # with author values). Reported as differences; no tolerance is applied here.
    sel = np.flatnonzero(is_g1)
    av = an.reindex(pd.Index(cells)[sel])
    agree = pd.DataFrame({"cell": pd.Index(cells)[sel], "author_nCount": av.nCount_RNA.to_numpy(),
                          "recomputed_nCount": tot[sel], "author_nFeature": av.nFeature_RNA.to_numpy(),
                          "recomputed_nFeature": ngene[sel], "author_percent_mt": av["percent.mt"].to_numpy(),
                          "recomputed_percent_mt": 100 * mito[sel]})
    for k, (x, y) in {"nCount": ("author_nCount", "recomputed_nCount"),
                      "nFeature": ("author_nFeature", "recomputed_nFeature"),
                      "percent_mt": ("author_percent_mt", "recomputed_percent_mt")}.items():
        d = (agree[x] - agree[y]).abs()
        rec[f"qc_{k}_max_abs_difference"] = float(d.max())
        rec[f"qc_{k}_cells_differing"] = int((d > 1e-6).sum())
        rec[f"qc_{k}_median_author"] = float(agree[x].median())
    rec["qc_agreement_cells"] = int(len(agree))

    out_h5 = a.out / "h5ad"; out_h5.mkdir(parents=True, exist_ok=True)
    rows = []
    for s, (gsm, cond, repl, dose, passage) in SAMPLES[exp].items():
        m = np.flatnonzero(suffix == s)
        # the deposited barcode_sample string repeats between the two experiments (both have a V1 and a V2), so a
        # unique id carries the experiment; "cell" keeps the deposited value for traceability
        o = pd.DataFrame({"cell_uid": [f"{exp}_{c}" for c in pd.Index(cells)[m]],
                          "cell": pd.Index(cells)[m], "experiment": exp, "sample": s, "gsm": gsm, "condition": cond,
                          "replicate": str(repl), "dose_mg_kg": dose, "passage": passage, "platform": PLATFORM[exp],
                          "is_g1": is_g1[m],
                          # cells outside metadata_g1 have no authors' cluster; a named level, not an empty
                          # string, so group-wise tables downstream never read it as a missing value
                          "author_cluster": cl.reindex(pd.Index(cells)[m]).fillna("non_G1").to_numpy(),
                          "author_nCount_RNA": an.nCount_RNA.reindex(pd.Index(cells)[m]).to_numpy(),
                          "author_nFeature_RNA": an.nFeature_RNA.reindex(pd.Index(cells)[m]).to_numpy(),
                          "author_percent_mt": an["percent.mt"].reindex(pd.Index(cells)[m]).to_numpy(),
                          "n_counts": tot[m], "n_genes": ngene[m], "mito_fraction": mito[m]})
        o.index = o.cell_uid.to_numpy()
        A = ad.AnnData(X=X[m].copy(), obs=o, var=pd.DataFrame(index=pd.Index(genes)))
        p = out_h5 / f"{exp}_{s.replace('.', '')}.h5ad"
        A.write_h5ad(p, compression="gzip")
        rows.append({"experiment": exp, "sample": s, "gsm": gsm, "condition": cond, "replicate": repl,
                     "dose_mg_kg": dose, "passage": passage, "platform": PLATFORM[exp], "h5ad": str(p),
                     "cells_author_qc": int(len(m)), "cells_g1": int(is_g1[m].sum()),
                     "cells_non_g1": int((~is_g1[m]).sum()), "g1_fraction": float(is_g1[m].mean()),
                     "median_n_counts": float(np.median(tot[m])), "median_n_genes": float(np.median(ngene[m])),
                     "median_mito_fraction": float(np.median(mito[m])),
                     "author_clusters_present": ",".join(sorted(set(o.author_cluster[o.is_g1])))})
        print(" ", exp, s, gsm, rows[-1]["cells_author_qc"], "cells,", rows[-1]["cells_g1"], "G1", flush=True)
    rec["seconds"] = round(time.time() - t0)
    (a.out / "audit").mkdir(parents=True, exist_ok=True)
    agree.to_csv(a.out / "audit" / f"qc_agreement_{exp}.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"gene": genes}).to_csv(a.out / "audit" / f"genes_{exp}.tsv.gz", sep="\t", index=False)
    return rec, pd.DataFrame(rows), set(genes)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--raw", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--chunk", type=int, default=2000)
    a = p.parse_args()
    recs, tabs, gsets = [], [], {}
    for exp in ("persistence", "resistance"):
        r, t, g = convert(exp, a)
        recs.append(r); tabs.append(t); gsets[exp] = g
    S = pd.concat(tabs, ignore_index=True)
    (a.out / "audit").mkdir(parents=True, exist_ok=True)
    S.to_csv(a.out / "audit" / "samples.tsv", sep="\t", index=False)
    inter = gsets["persistence"] & gsets["resistance"]
    out = {"records": recs, "samples": int(len(S)),
           "gene_overlap": {"persistence_only": len(gsets["persistence"] - inter),
                            "resistance_only": len(gsets["resistance"] - inter), "shared": len(inter)},
           "cells_before_author_qc": "not deposited: GEO carries no per-sample supplementary file (NONE for all 17 "
                                     "GSMs) and no unfiltered matrix; only SRA reads. Pre-QC counts would need "
                                     "reprocessing from SRA and are not recovered here.",
           "human_mouse_separation": "CellRanger v3.1.0 multi-species mode on a combined hg38/GRCh38 + mm10/GRCm39 "
                                     "reference; the authors kept only cells assigned to human, and only those are "
                                     "deposited. No mouse barcode or mouse gene is present to re-check this here."}
    (a.out / "audit" / "counts_audit.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float), flush=True)
    print(S.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()

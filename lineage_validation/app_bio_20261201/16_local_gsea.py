"""Local completion of the TACC figure statistics (gseapy and PyDESeq2 are not in the TACC venv):
  sciPlex2  hallmark prerank (human) on every de_<drug>_<dose>_<side>_<expression>.tsv.gz       -> figA_sciplex2/gsea_hallmark.tsv
  Kang      PyDESeq2 ~ donor + group on pseudobulk_counts_<side>_<type>.tsv.gz, prerank on the Wald stat
                                                                                              -> figC_kang/pseudobulk_de_*, pseudobulk_gsea_hallmark.tsv
  LARRY     prerank (mouse hallmark) on truth_programme_<unit>.tsv.gz                         -> figD_larry/gsea_truth_hallmark.tsv
  pilots    prerank (human) on cancer_pilots analysis de_<job>_<side>.tsv.gz                  -> cancer pilots analysis/gsea_hallmark.tsv
Same settings as bio_common.prerank (1,000 permutations, seed 20261201, set size 15-500).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402


def deseq(counts, meta):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    meta = meta.set_index("sample").loc[counts.index]
    dds = DeseqDataSet(counts=counts, metadata=meta[["donor", "group"]].astype(str), design="~donor + group", refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["group", "rejected", "retained"], quiet=True); st.summary()
    return st.results_df


def main():
    a = bc.OUT / "figA_sciplex2"
    rows = []
    for f in sorted(a.glob("de_*_*_*_*.tsv.gz")):
        m = re.match(r"de_(\w+?)_([\d.]+)_(source|target)_(original|thinned)\.tsv\.gz", f.name)
        if not m:
            continue
        de = pd.read_csv(f, sep="\t", index_col=0)
        rows.append(bc.prerank(de["z"], bc.GMT_HS).assign(drug=m[1], dose=float(m[2]), side=m[3], expression=m[4]))
    if rows:
        pd.concat(rows).to_csv(a / "gsea_hallmark.tsv", sep="\t", index=False); print("sciplex2", len(rows))
    k = bc.OUT / "figC_kang"
    rows = []
    for f in sorted(k.glob("pseudobulk_counts_*.tsv.gz")):
        side, tag = f.name.replace("pseudobulk_counts_", "").replace(".tsv.gz", "").split("_", 1)
        counts = pd.read_csv(f, sep="\t", index_col=0)
        meta = pd.read_csv(k / f"pseudobulk_meta_{side}_{tag}.tsv", sep="\t", dtype={"donor": str})
        de = deseq(counts, meta); de.to_csv(k / f"pseudobulk_de_{side}_{tag}.tsv.gz", sep="\t")
        rows.append(bc.prerank(de["stat"].dropna(), bc.GMT_HS).assign(side=side, cell_type=meta.cell_type.iloc[0], donors=meta.donor.nunique()))
        print("kang", side, tag, meta.donor.nunique())
    if rows:
        pd.concat(rows).to_csv(k / "pseudobulk_gsea_hallmark.tsv", sep="\t", index=False)
    l = bc.OUT / "figD_larry"
    rows = [bc.prerank(pd.read_csv(f, sep="\t", index_col=0)["z"], bc.GMT_MM).assign(unit=f.name[len("truth_programme_"):-len(".tsv.gz")])
            for f in sorted(l.glob("truth_programme_*.tsv.gz"))]
    if rows:
        pd.concat(rows).to_csv(l / "gsea_truth_hallmark.tsv", sep="\t", index=False); print("larry", len(rows))
    p = bc.REPO / "results/cancer_pilots_20261201/analysis"
    rows = []
    for f in sorted(p.glob("de_*.tsv.gz")):
        job, side = f.name[3:-7].rsplit("_", 1)
        rows.append(bc.prerank(pd.read_csv(f, sep="\t", index_col=0)["z"], bc.GMT_HS).assign(job=job, side=side))
    if rows:
        pd.concat(rows).to_csv(p / "gsea_hallmark.tsv", sep="\t", index=False); print("pilots", len(rows))


if __name__ == "__main__":
    main()

"""Hallmark GSEA of the zebrafish retained-vs-rejected gene rankings (user 2026-12-17: hallmark + ortholog mapping).

Input
  zf_two_stories_20261217/tables/retained_vs_rejected_genes.tsv.gz (33_, TACC job 1245809; full cells, l5best production
  gates): per gene, Mann-Whitney rejected vs retained within one author cell type on one side of one pair, genes detected
  in >= 10% of either group.
  ZFIN human orthologs (results/reference/zfin_human_orthos_20261217/human_orthos.txt, downloaded 2026-12-17 from
  https://zfin.org/downloads/human_orthos.txt).
  MSigDB hallmark, human symbols (bio_common.GMT_HS).

Ranking statistic: signed normal score of the two-sided Mann-Whitney P, z = sign(mean rejected - mean retained) *
  Phi^-1(1 - P / 2). Positive = higher in rejected cells.
Ortholog mapping: every ZFIN zebrafish-human pair (one-to-many pairs give the zebrafish value to each human gene). When
  several zebrafish genes map to one human gene (a / b paralogues), the one with the largest |z| is kept.
GSEA: gseapy prerank, 1,000 permutations, seed 20261217, set size 15-500 after mapping.
Output: fig_zf_main/gsea/ hallmark_gsea.tsv (NES, nominal P, FDR q, lead genes per contrast) and mapping_summary.tsv.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DEG = HERE / "zf_two_stories_20261217/tables/retained_vs_rejected_genes.tsv.gz"
ORTH = REPO / "results/reference/zfin_human_orthos_20261217/human_orthos.txt"
GMT = REPO / "results/reference/msigdb_human/h.all.v2025.1.Hs.symbols.gmt"
OUT = HERE / "fig_zf_main/gsea"
CONTRASTS = [  # (label, unit, side, cell type)
    ("col11a1a fib., 3 dpi (vs 7 dpi)", "Zebrafish_untreated_3dpi_to_7dpi", "source", "Fibroblasts (col11a1a)"),
    ("col12a1a fib., 7 dpi (vs 30 dpi)", "Zebrafish_untreated_7dpi_to_30dpi", "source", "Fibroblasts (col12a1a)"),
    ("nppc fib., 7 dpi (vs 30 dpi)", "Zebrafish_untreated_7dpi_to_30dpi", "source", "Fibroblasts (nppc)"),
    ("Myelin, 7 dpi (vs 3 dpi)", "Zebrafish_untreated_3dpi_to_7dpi", "target", "Myelin cells"),
    ("Myelin, 7 dpi (vs 30 dpi)", "Zebrafish_untreated_7dpi_to_30dpi", "source", "Myelin cells"),
]
SEED = 20261217


def orthologs() -> pd.DataFrame:
    o = pd.read_csv(ORTH, sep="\t", header=None, usecols=[1, 3], names=["zf", "hs"], dtype=str).dropna()
    return o.drop_duplicates()


def ranking(d: pd.DataFrame, orth: pd.DataFrame) -> tuple[pd.Series, dict]:
    p = d.p.clip(lower=1e-300).to_numpy()
    z = np.sign(d.diff_rejected_minus_retained.to_numpy()) * norm.isf(p / 2)
    zf = pd.DataFrame({"zf": d.gene.to_numpy(), "z": z})
    m = zf.merge(orth, on="zf", how="inner")
    m = m.loc[m.z.abs().groupby(m.hs).idxmax()]
    info = {"zebrafish_genes_ranked": int(len(zf)), "zebrafish_genes_with_human_ortholog": int(zf.zf.isin(orth.zf).sum()),
            "human_genes_in_ranking": int(m.hs.nunique())}
    return m.set_index("hs").z.sort_values(ascending=False), info


def main() -> None:
    import gseapy
    OUT.mkdir(parents=True, exist_ok=True)
    deg = pd.read_csv(DEG, sep="\t")
    deg = deg[deg.config == "l5best"]
    orth = orthologs()
    rows, summ = [], []
    for lab, u, side, ct in CONTRASTS:
        d = deg[(deg.unit == u) & (deg.side == side) & (deg.cell_type == ct)]
        assert len(d), (u, side, ct)
        rnk, info = ranking(d, orth)
        res = gseapy.prerank(rnk=rnk, gene_sets=str(GMT), permutation_num=1000, seed=SEED, min_size=15, max_size=500,
                             outdir=None, verbose=False, threads=4).res2d.copy()
        for c in ("NES", "NOM p-val", "FDR q-val"):
            res[c] = res[c].astype(float)
        res = res.rename(columns={"NOM p-val": "nom_p", "FDR q-val": "fdr"})
        res.insert(0, "contrast", lab); res.insert(1, "unit", u); res.insert(2, "side", side); res.insert(3, "cell_type", ct)
        res["rejected_cells"] = int(d.rejected_cells.iloc[0]); res["retained_cells"] = int(d.retained_cells.iloc[0])
        rows.append(res[["contrast", "unit", "side", "cell_type", "Term", "NES", "nom_p", "fdr", "Tag %", "Lead_genes",
                         "rejected_cells", "retained_cells"]])
        summ.append({"contrast": lab, **info, "hallmark_sets_tested": int(len(res)),
                     "rejected_cells": int(d.rejected_cells.iloc[0]), "retained_cells": int(d.retained_cells.iloc[0])})
        print(lab, info, "sets", len(res), "FDR<0.05:", int((res.fdr < 0.05).sum()), flush=True)
    pd.concat(rows).to_csv(OUT / "hallmark_gsea.tsv", sep="\t", index=False)
    pd.DataFrame(summ).to_csv(OUT / "mapping_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()

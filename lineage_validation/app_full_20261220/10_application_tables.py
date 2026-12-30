"""Per-cell tables for the UMAP-centred application figures (user 2026-12-23): zebrafish untreated (Figure 3) and the
LTL331 prostate cancer PDX. Both read only the full-cell rerun (app_full_20261220; ranknm512-expected|none|scale|cos|
pca50, W_full + min gate, ConfidenceOT-UOT M4-E, eps 0.1, lambda 1). No OT is fitted here: the gates, masses, scores
and potentials of the fitted pairs are read as they are.

Datasets (DATASETS below):
  zebrafish  untreated cryoinjury Ctrl -> 3 -> 7 -> 30 dpi (3 fitted pairs, 140,379 cells). Morphine / IWR-1 not read.
  ltl331     GSE297328, the LTL331 PDX before castration, 2-16 weeks after castration, relapsed LTL331R at 20 and 22 weeks
             (7 fitted adjacent pairs, the authors' 51,726 QC cells). One sample per time point.
  franca_per Franca et al. 2024 HGSOC PDX persistence / dose response (GSE247690): vehicle and talazoparib 0.13, 0.23,
             0.33, 0.66 mg/kg, 2 tumours each, 8,757 cells. 7 fitted pairs: vehicle -> each dose, and between adjacent
             doses. The dose axis is a correspondence between dose arms, not a time course.
  franca_res Franca et al. 2024 HGSOC PDX resistance (GSE247690): passage-1 vehicle, passage-1 resistant R1,
             passage-3 resistant R3 and the passage-3 vehicle arm R3V, 26,005 cells. 4 fitted pairs.
             Both Franca entries keep every authors' QC-passed cell; is_g1 marks the subset the authors analysed.

  kang       Kang et al. 2018 IFN-beta PBMC (GSE96583 batch 2), ctrl -> stim; every authors' singlet (24,679 cells).
             Two sets of gates on the same cells: the pooled fit (pair 'pooled') and the eight per-donor fits (group
             'donor'; each cell takes the gate of its own donor's fit). The donor is the biological replicate.
  larry_in   LARRY in vitro (Weinreb et al. 2020), day 2 -> day 4 and day 2 -> day 6 per starting population (LSK, LK),
             130,887 cells. Day-2 cells of one population are the source of both of its pairs. Replicate = culture well
             (day 2 is one well, so day-2 pseudobulk is not possible and is recorded). Stage 'clones' adds the lineage
             barcode table.
  sciplex2   sci-Plex2 A549 (Srivatsan et al. 2020), vehicle -> each of 7 doses for dexamethasone, nutlin-3a, SAHA and
             BMS-345541 (28 fitted pairs); the vehicle cells of a drug are the source of its 7 pairs. Replicate = culture
             well (hash well). One label value ('all'): A549 has no author cell types.
  schiebinger Schiebinger et al. 2019 reprogramming, the pertpy 68,339-cell subset of GSE122662 (never the full data):
             dox D0 -> D8, then 2i and serum branches from the same D8 cells to iPSC (14 fitted pairs). Replicate = GSM
             (a time point deposited as more than one GSM). Label 'all'; programs = the WOT tutorial gene_sets.gmx.
  celegans   C. elegans embryo (Packer et al. 2019), 11 adjacent embryo-time bins. Replicate = author batch. Labels:
             author cell_type and lineage (blank = 'unannotated'). No human ortholog map here: gsea is not run.

Cell IDs: zebrafish, ltl331 and Franca carry an author cell ID column. The other datasets were written with obs index
<unit>_<side>_<i>, i being the row of the cell in the dataset's prepared matrix (the same cell has the same i in every unit
that holds it, checked by load_cells); their cell ID is '<time>:<i>'.

Stages (TACC, CPU; every stage uses every cell of the dataset's fitted pairs, no subsample):
  cells  One joint display embedding of all time points, the visualisation recipe of
         app_bio_20261201/20_framework_export.py: CP10k, log1p, 2,000 HVG (scanpy 'seurat'), PCA 50 (seed 0),
         umap-learn (15 neighbours, min_dist 0.3, seed 0). Display only. Per cell: author cell ID, time, sample / library,
         replicate, author labels, UMAP, QC (total counts, detected genes, mitochondrial fraction), and for every pair and
         side the cell belongs to, kept SEPARATE (an inner time point is target of one pair and source of the next): gate,
         ConfidenceOT score, relative rejection margin, transported mass (retained x retained and all). A marker panel
         (log1p CP10k) and scanpy score_genes scores of MSigDB hallmark sets (zebrafish: mapped through ZFIN orthologs)
         and, for LTL331, of the authors' marker programs (Sar et al. 2026 Table S2; the authors scored them with UCell,
         so these scores are not the authors' scores).
  deg    Rejected vs retained within ONE time point, ONE OT pair and side, ONE author label value, for every such group
         and every label column of the dataset:
         (i) cells as units: scanpy Wilcoxon (tie-corrected) on log1p CP10k, genes detected in >= 10% of either group
             (as 33_); exploratory, cells are not independent replicates;
         (ii) biological replicates as units (zebrafish: hearts): pseudobulk counts per replicate and gate (replicates with
             >= 10 cells in both groups, the muscat default minimum), pydeseq2 design ~ replicate + status (paired within
             replicate), when >= 2 replicates qualify. LTL331 has one sample per time point: not possible, recorded.
  gsea   gseapy prerank on MSigDB hallmark (human), 1,000 permutations, seed 0, set size 15-500. Zebrafish genes mapped
         through ZFIN orthologs (36_ rule: largest |statistic| per human gene). Ranking: Wilcoxon z (cells) and, where it
         exists, the DESeq2 Wald statistic (replicates). Positive NES = higher in rejected cells.
  links  The coupling of each pair rebuilt from potentials.npz (torch CPU, float64, block by block), restricted to
         retained x retained bins (the support on which ConfidenceOT asserts a correspondence), checked against the
         saved per-cell masses. Exported: the 20 largest entries per source author label (first label column), the 500
         largest overall, and every retained source cell's largest partner. Group fits (Kang per donor) are rebuilt unit by unit.
  clones (larry_in only) Per day-2 cell of every pair: its clone barcode (-1 = none), whether that clone has a cell in
         the pair's target, the cell-type counts of those target sisters, gate and masses. Plus, per pair, the counts of
         source cells by gate x has-sister x cell type. Counts only; no score is derived.
"""
from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

ZF_MARKERS = (
    "col11a1a", "col12a1a", "nppc", "postnb", "fn1b", "tnc", "col1a1a", "col1a2", "col5a1", "dcn", "lum", "tcf21", "tbx18",
    "wt1b", "aldh1a2", "spock3", "cxcl12a", "cfd", "mmp2", "sparc", "lox", "loxl2a", "ccn2a", "thbs1b", "tnfaip6", "ptx3a",
    "cthrc1a", "acta2", "tagln", "mki67", "pcna",
    "mbpa", "mbpb", "mpz", "plp1b", "pmp22a", "pmp22b", "sox10", "s100b", "ngfra", "ngfrb", "egr2b", "mag", "prx", "cdh19",
    "foxd3", "gfap", "jun", "gap43", "elavl3", "snap25a",
    "myl7", "vmhc", "myh6", "ttn.2", "nppa", "nppb", "kdrl", "fli1a", "cdh5", "plvapb", "lyve1b", "mpeg1.1", "marco", "lyz",
    "mpx", "lck", "cd79a", "hbaa1", "spi1b", "frzb")
PCA_MARKERS = (
    "AR", "KLK3", "KLK2", "NKX3-1", "TMPRSS2", "FKBP5", "HOXB13", "FOLH1", "STEAP2", "KRT8", "KRT18", "CDH1", "EPCAM",
    "KRT5", "KRT14", "KRT15", "TP63", "KRT13", "KRT4",
    "CHGA", "CHGB", "SYP", "INSM1", "ASCL1", "NEUROD1", "ENO2", "NCAM1", "SOX2", "POU2F3", "ONECUT2", "FOXA2", "PEG10",
    "SRRM4", "REST", "EZH2", "MYCN",
    "MKI67", "TOP2A", "CENPF", "PCNA",
    "VIM", "ZEB1", "SNAI2", "TWIST1", "CDH2", "FN1", "COL1A1", "SPARC",
    "FOXJ1", "DNAH5", "YAP1", "JUN", "FOS", "HSPA1A", "MT-CO1")

KANG_MARKERS = (
    "CD14", "LYZ", "S100A8", "S100A9", "FCGR3A", "MS4A7", "CST3", "FCER1A", "CLEC10A", "CD3D", "CD3E", "CD4", "CD8A",
    "IL7R", "CCR7", "SELL", "NKG7", "GNLY", "GZMB", "MS4A1", "CD79A", "PPBP", "PF4", "HBB",
    "ISG15", "IFI6", "IFI27", "IFIT1", "IFIT2", "IFIT3", "IFITM3", "MX1", "MX2", "OAS1", "OAS2", "OASL", "RSAD2", "LY6E",
    "CXCL10", "CCL2", "CCL8", "IRF7", "STAT1", "ISG20", "TNFSF10", "MKI67")
LARRY_MARKERS = (
    "Kit", "Cd34", "Flt3", "Procr", "Hlf", "Mecom", "Ly6a", "Elane", "Mpo", "Prtn3", "Ctsg", "Ltf", "Camp", "Ngp", "S100a8",
    "Ly6c2", "Csf1r", "Cx3cr1", "Irf8", "Ccr2", "Fcgr3", "Gata1", "Klf1", "Car2", "Hba-a1", "Hbb-bs", "Pf4", "Itga2b",
    "Gp9", "Prss34", "Mcpt8", "Cpa3", "Fcer1a", "Gata2", "Cma1", "Siglech", "Ccr7", "Cd74", "H2-Aa", "Dntt", "Il7r",
    "Mki67", "Top2a")
SCIPLEX_MARKERS = (
    "CDKN1A", "MDM2", "TP53I3", "FAS", "GDF15", "SESN1", "BAX", "FKBP5", "TSC22D3", "PER1", "ZBTB16", "KLF9", "DUSP1",
    "NFKBIA", "TNFAIP3", "RELB", "CCL2", "H1-0", "HIST1H1C", "TUBA1A", "MKI67", "TOP2A", "CCNB1", "PCNA", "E2F1", "SFTPB",
    "NQO1", "TXNRD1", "AKR1C1", "VIM", "CDH1")
SCHIEBINGER_MARKERS = (
    "Nanog", "Pou5f1", "Sox2", "Zfp42", "Dppa5a", "Esrrb", "Obox6", "Klf4", "Myc", "Col1a1", "Col1a2", "Thy1", "Acta2",
    "Tagln", "Fn1", "Postn", "Cdh1", "Epcam", "Krt8", "Krt18", "Shisa8", "Fgf5", "Tfap2c", "Gata3", "Krt7", "Cdx2", "Prl3d1",
    "Tpbpa", "Sox10", "Pmp22", "Stmn2", "Tubb3", "Ngfr", "Mki67", "Top2a", "Cdkn2a", "Il6", "Cxcl5", "Ccl2")
# The Packer matrix carries the twelve mitochondrial protein-coding genes under their CGC names, not under
# the MTCE.* sequence names of the WormBase mitochondrial contig. A "MTCE." prefix matches nothing, which is
# why mito_fraction was 0.0 for all 86,024 cells of the first celegans tables (cells.json mito_genes: 0).
CELEGANS_MITO = ("nduo-1", "nduo-2", "nduo-3", "nduo-4", "nduo-5", "nduo-6", "ndfl-4", "atp-6", "ctb-1",
                 "ctc-1", "ctc-2", "ctc-3")

CELEGANS_MARKERS = (
    "hlh-1", "myo-3", "unc-54", "pat-10", "elt-7", "elt-2", "ges-1", "end-1", "end-3", "pha-4", "myo-2", "ceh-22",
    "lin-26", "dpy-7", "col-12", "elt-3", "nhr-25", "egl-18", "unc-86", "ttx-3", "che-2", "osm-6", "unc-119", "rab-3",
    "sox-2", "lin-32", "hlh-2", "pes-10", "cey-1", "pgl-1", "glh-1", "mex-5", "cnd-1", "nmy-2")

PANCREAS_MARKERS = (
    # GSE132188, Bastidas-Ponce et al., Development 2019: the lineage markers that define the clusters of their
    # Fig. 6 annotation, which is the label column used here (clusters_fig6_broad_final).
    # multipotent / tip / trunk epithelium
    "Pdx1", "Sox9", "Nkx6-1", "Ptf1a", "Hnf1b", "Spp1", "Krt19", "Cpa1", "Cela1", "Cela2a", "Prss2",
    # endocrine progenitors and the Fev+ transition
    "Neurog3", "Btbd17", "Fev", "Neurod1", "Pax4", "Isl1", "Chga", "Chgb",
    # endocrine fates
    "Ins1", "Ins2", "Gcg", "Arx", "Irx2", "Sst", "Hhex", "Ghrl", "Ppy", "Pyy",
    # proliferation
    "Mki67", "Top2a", "Ccnb1", "Pcna")

FRANCA_MARKERS = (
    # Fig. 4f of the paper (pdx_per.R genes_to_show, line 528)
    "SOX17", "PAX8", "WT1", "KRT8", "CDKN2A", "IFI6", "IFI27", "IFITM3", "VIM", "CD44", "SMAD3", "DDIT4", "CITED2",
    "SGK1", "PGK1", "PFKP", "ACLY", "SCD", "MBOAT7", "SREBF1", "CTPS1", "TYMS", "GPX4", "STEAP3", "FTL", "SOD2",
    "GGH", "GSTM3", "PRDX1", "CYP1B1", "TXNRD1", "NQO1", "SQSTM1", "NFE2L2",
    # Extended Data Fig. 9f, the dose-dependent genes (pdx_per.R genes_to_show, line 459)
    "LDHB", "ENO1", "GAPDH", "PARP1", "PEG10", "PCNA", "CRABP2", "LDHA", "CYC1", "HMGCR", "CDK4", "XPO1", "XRCC6",
    "STAT2", "MX1", "JAK1", "PARP14", "NFKBIA", "SOX2", "NPC2", "QSOX1", "KLF4", "PHLDA2", "PLK2", "FTH1", "DCXR",
    # the authors' PDX FeaturePlot genes (pdx_per.R 34 / 60, pdx_adapt.R 72)
    "NOV", "NDRG1", "RPL37", "UXT", "B2M", "STAT1", "CRABP1", "MYC",
    # proliferation, so the authors' G1 restriction can be seen rather than assumed
    "MKI67", "TOP2A", "CCNB1", "CDK1", "AURKB")


def heart_of(library: str) -> str:
    """H8a / H8v, Hr2a / Hr2b, Hr6a / Hr6v, Hr7a / Hr7v are one heart each (CELL_AUDIT section 5)."""
    return re.sub(r"(?<=\d)[abv]$", "", library)


# The authors' 18 clusters grouped into the eight states panels b-g use. This is a verbatim copy of
# STATE_MAP in 22_ltl331_annotation_check.py, which quotes the sentence of Sar et al., bioRxiv
# 2025.04.25.650369v2 that defines each group; `check_state_map` below refuses to run if the two drift
# apart. Nothing here decides the grouping - it is read from that file's authority.
LTL331_STATE_MAP = {
    11: "AR-high PRAD", 15: "AR-high PRAD",
    0: "AR-low PRAD", 2: "AR-low PRAD", 5: "AR-low PRAD", 8: "AR-low PRAD",
    12: "AR-low PRAD", 16: "AR-low PRAD",
    4: "pre / early EMT", 6: "pre / early EMT",
    17: "intermediate EMT / stem",
    10: "NEPC ASCL1+", 13: "early NEPC ASCL1-", 7: "terminal NEPC ASCL1-",
    1: "other NEPC ASCL1-", 3: "other NEPC ASCL1-", 9: "other NEPC ASCL1-", 14: "other NEPC ASCL1-",
}


def check_state_map() -> None:
    """Fail loudly if the copy above has drifted from 22_'s, which is the one checked against the paper."""
    import importlib.util
    src = Path(__file__).resolve().parent / "22_ltl331_annotation_check.py"
    if not src.exists():
        print("22_ltl331_annotation_check.py not beside this file; state map not cross-checked", flush=True)
        return
    spec = importlib.util.spec_from_file_location("_a22", src)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    assert m.STATE_MAP == LTL331_STATE_MAP, "LTL331_STATE_MAP differs from 22_ltl331_annotation_check.STATE_MAP"
    print(f"state map cross-checked against 22_: {len(LTL331_STATE_MAP)} clusters, "
          f"{len(set(LTL331_STATE_MAP.values()))} states", flush=True)


DATASETS = {
    "zebrafish": dict(
        ot="zebrafish", manifest="zebrafish",
        pairs=(("Ctrl-3", "Zebrafish_untreated_Ctrl_to_3dpi", "Ctrl", "3dpi"),
               ("3-7", "Zebrafish_untreated_3dpi_to_7dpi", "3dpi", "7dpi"),
               ("7-30", "Zebrafish_untreated_7dpi_to_30dpi", "7dpi", "30dpi")),
        id_col="Cell", labels=("Cell_type",), keep=("orig.ident", "AV", "tree_leaf"),
        replicate=lambda o: o["orig.ident"].astype(str).map(heart_of), replicate_name="heart",
        mito_prefix="mt-", markers=ZF_MARKERS, orthologs=True),
    "ltl331": dict(
        ot="ltl331", manifest="ltl331",
        pairs=(("w0-2", "LTL331__w00_preCX_1__w02_2wkCX_2", "w00", "w02"),
               ("w2-4", "LTL331__w02_2wkCX_2__w04_4wkCX_1", "w02", "w04"),
               ("w4-8", "LTL331__w04_4wkCX_1__w08_8wkCX_1", "w04", "w08"),
               ("w8-12", "LTL331__w08_8wkCX_1__w12_12wkCX_2", "w08", "w12"),
               ("w12-16", "LTL331__w12_12wkCX_2__w16_16wkCX_1", "w12", "w16"),
               ("w16-20R", "LTL331__w16_16wkCX_1__w20_20wkCX_1_R", "w16", "w20R"),
               ("w20R-22R", "LTL331__w20_20wkCX_1_R__w22_22wkCX_2_R", "w20R", "w22R")),
        # seurat_clusters first: the authors' 18 states (Sar et al.: AR-high PRAD 11/15, AR-low PRAD 0/2/4/5/6/8/12/16,
        # EMT / stem-like 17, NEPC 1/3/7/9/10/13/14); coarse_celltype's 'Basal' / 'Other' have no written definition
        id_col="cellid", labels=("seurat_clusters", "coarse_celltype"),
        # "state" is the eight-state grouping of those clusters; it is not produced by default, it is
        # asked for with --labels state so the cluster-level tables stay exactly as they were fitted
        derived={"state": ("seurat_clusters", LTL331_STATE_MAP)},
        keep=("orig.ident", "timepoint", "phase_castration", "is_regrowth", "phase", "S_score", "G2M_score", "latent_time",
              "percent.mt", "nCount_RNA", "nFeature_RNA"),
        replicate=None, replicate_name="sample", mito_prefix="MT-", markers=PCA_MARKERS, orthologs=False),
    "franca_per": dict(
        ot="franca_pdx", manifest="franca_pdx",
        pairs=(("V-D1", "FrancaPDX_per_V_to_D1", "per_V", "per_D1"),
               ("V-D2", "FrancaPDX_per_V_to_D2", "per_V", "per_D2"),
               ("V-D3", "FrancaPDX_per_V_to_D3", "per_V", "per_D3"),
               ("V-D4", "FrancaPDX_per_V_to_D4", "per_V", "per_D4"),
               ("D1-D2", "FrancaPDX_per_D1_to_D2", "per_D1", "per_D2"),
               ("D2-D3", "FrancaPDX_per_D2_to_D3", "per_D2", "per_D3"),
               ("D3-D4", "FrancaPDX_per_D3_to_D4", "per_D3", "per_D4")),
        # author_cluster first: the authors' persistence clusters 0-4, defined for their G1 cells only
        # ("non_G1" elsewhere)
        id_col="cell_uid", labels=("author_cluster", "condition"),
        keep=("cell", "sample", "gsm", "replicate", "dose_mg_kg", "passage", "platform", "is_g1", "experiment",
              "author_nCount_RNA", "author_nFeature_RNA", "author_percent_mt", "n_counts", "n_genes", "mito_fraction"),
        replicate=lambda o: o["sample"].astype(str), replicate_name="tumour",
        mito_prefix="MT-", markers=FRANCA_MARKERS, orthologs=False, programs_format="franca"),
    "franca_res": dict(
        ot="franca_pdx", manifest="franca_pdx",
        pairs=(("V-R1", "FrancaPDX_res_V_to_R1", "res_V", "res_R1"),
               ("V-R3", "FrancaPDX_res_V_to_R3", "res_V", "res_R3"),
               ("R1-R3", "FrancaPDX_res_R1_to_R3", "res_R1", "res_R3"),
               ("R3V-R3", "FrancaPDX_res_R3V_to_R3", "res_R3V", "res_R3")),
        # author_cluster first: the authors' resistance clusters 5-9, defined for their G1 cells only
        # ("non_G1" elsewhere)
        id_col="cell_uid", labels=("author_cluster", "condition"),
        keep=("cell", "sample", "gsm", "replicate", "dose_mg_kg", "passage", "platform", "is_g1", "experiment",
              "author_nCount_RNA", "author_nFeature_RNA", "author_percent_mt", "n_counts", "n_genes", "mito_fraction"),
        replicate=lambda o: o["sample"].astype(str), replicate_name="tumour",
        mito_prefix="MT-", markers=FRANCA_MARKERS, orthologs=False, programs_format="franca"),
    "kang": dict(
        ot="kang", manifest="kang",
        pairs=(("pooled", "Kang_ctrl_to_stim_pooled", "ctrl", "stim"),),
        groups=(("donor", tuple(f"Kang_ctrl_to_stim_donor{d}" for d in
                                ("101", "1015", "1016", "1039", "107", "1244", "1256", "1488")), "ctrl", "stim"),),
        id_col=None, labels=("cell_type",), keep=("donor", "condition"),
        replicate=lambda o: o["donor"].astype(str), replicate_name="donor",
        mito_prefix="MT-", markers=KANG_MARKERS, orthologs=False),
    "larry_in": dict(
        ot="larry_invitro", manifest="larry_invitro",
        pairs=tuple((f"{p}_d2-d{d}", f"LARRY_{p}_d2_to_d{d}", f"{p}_d2", f"{p}_d{d}") for p in ("LSK", "LK") for d in (4, 6)),
        id_col=None, labels=("cell_type",), keep=("population", "well", "clone", "library"),
        replicate=lambda o: o["well"].astype(str), replicate_name="culture well",
        mito_prefix="mt-", markers=LARRY_MARKERS, orthologs=False),
    "sciplex2": dict(
        ot="sciplex2", manifest="sciplex2",
        pairs=tuple((f"{dr}_0-{ds}", f"sciPlex2_{dr}_0_to_{ds}uM", f"{dr}_0", f"{dr}_{ds}")
                    for dr in ("Dex", "Nutlin", "SAHA", "BMS") for ds in ("0.1", "0.5", "1", "5", "10", "50", "100")),
        id_col=None, labels=("all",), keep=("drug", "dose", "well"),
        replicate=lambda o: o["well"].astype(str), replicate_name="culture well",
        mito_prefix="MT-", markers=SCIPLEX_MARKERS, orthologs=False),
    "schiebinger": dict(
        ot="schiebinger", manifest="schiebinger",
        pairs=(("dox_D0-2", "Schiebinger_dox_D0_to_D2", "D0", "D2"), ("dox_D2-4", "Schiebinger_dox_D2_to_D4", "D2", "D4"),
               ("dox_D4-6", "Schiebinger_dox_D4_to_D6", "D4", "D6"), ("dox_D6-8", "Schiebinger_dox_D6_to_D8", "D6", "D8"),
               ("2i_D8-9", "Schiebinger_2i_D8_to_D9", "D8", "2i_D9"), ("2i_D9-10", "Schiebinger_2i_D9_to_D10", "2i_D9", "2i_D10"),
               ("2i_D10-11", "Schiebinger_2i_D10_to_D11", "2i_D10", "2i_D11"),
               ("2i_D11-12", "Schiebinger_2i_D11_to_D12", "2i_D11", "2i_D12"),
               ("2i_D12-16", "Schiebinger_2i_D12_to_D16", "2i_D12", "2i_D16"),
               ("2i_D16-iPSC", "Schiebinger_2i_D16_to_iPSC", "2i_D16", "2i_iPSC"),
               ("serum_D8-10", "Schiebinger_serum_D8_to_D10", "D8", "serum_D10"),
               ("serum_D10-12", "Schiebinger_serum_D10_to_D12", "serum_D10", "serum_D12"),
               ("serum_D12-16", "Schiebinger_serum_D12_to_D16", "serum_D12", "serum_D16"),
               ("serum_D16-iPSC", "Schiebinger_serum_D16_to_iPSC", "serum_D16", "serum_iPSC")),
        id_col=None, labels=("all",), keep=("GSM", "stage", "condition"),
        replicate=lambda o: o["GSM"].astype(str), replicate_name="GSM",
        mito_prefix="mt-", markers=SCHIEBINGER_MARKERS, orthologs=False, programs_format="gmx"),
    "pancreas": dict(
        # GSE132188 (Bastidas-Ponce et al., Development 2019): four embryonic stages of pancreatic epithelium from
        # Ngn3-Venus fusion mice, with NVF+ endocrine progenitors enriched by FACS - so the composition is that of
        # a sorted population, not of the embryonic pancreas. One sample per stage, hence no replicate.
        ot="pancreas", manifest="pancreas",
        pairs=tuple((f"E{a}-E{b}", f"Pancreas_E{a}_to_E{b}", f"E{a}", f"E{b}")
                    for a, b in (("12.5", "13.5"), ("13.5", "14.5"), ("14.5", "15.5"))),
        id_col=None, labels=("cell_type", "cell_type_fine"), keep=("day", "proliferation"),
        replicate=None, replicate_name="sample", mito_prefix="mt-", markers=PANCREAS_MARKERS,
        orthologs=False),
    "franca_pc9": dict(
        ot="franca_pc9", manifest="franca_pc9",
        # Franca et al. 2024 PC9 dose escalation (human NSCLC line, so the default human hallmark GMT applies):
        # eight consecutive escalation steps, plus the untreated control against the acute (P1.2) and the
        # adapted (T1.2) endpoint. The OT of app_full_20261220 fitted these on all cells, without the 4,000
        # subsample of cancer_pilots_20261201.
        pairs=(("C-T0008", "franca_pc9__fp_C_T0008", "C", "T0008"),
               ("T0008-T0016", "franca_pc9__fp_T0008_T0016", "T0008", "T0016"),
               ("T0016-T0032", "franca_pc9__fp_T0016_T0032", "T0016", "T0032"),
               ("T0032-T0075", "franca_pc9__fp_T0032_T0075", "T0032", "T0075"),
               ("T0075-T0150", "franca_pc9__fp_T0075_T0150", "T0075", "T0150"),
               ("T0150-T0300", "franca_pc9__fp_T0150_T0300", "T0150", "T0300"),
               ("T0300-T0600", "franca_pc9__fp_T0300_T0600", "T0300", "T0600"),
               ("T0600-T1.2", "franca_pc9__fp_T0600_T1.2", "T0600", "T1.2"),
               ("C-P1.2", "franca_pc9__fp_C_P1.2", "C", "P1.2"),
               ("C-T1.2", "franca_pc9__fp_C_T1.2", "C", "T1.2")),
        # author_cluster_g1 as in the two PDX entries: the authors' clusters exist for their G1 cells only and
        # every other cell carries the literal 'not G1', which is kept as its own group, never dropped. Coverage
        # read from the inputs on 2026-12-29: 7,912 of 23,008 cells (34.4%), and NOT even across sides - 13% on
        # the untreated control, 31-40% on the treated stages, 82% on the P1.2 target. Any statement made inside
        # this label is a statement about that minority, and the minority differs between the sides compared.
        # The proliferation genes at the end of FRANCA_MARKERS are what makes the 'not G1' group readable.
        id_col=None, labels=("author_cluster_g1",), keep=("stage", "dose_uM", "cum_day"),
        replicate=None, replicate_name="sample",
        mito_prefix="MT-", markers=FRANCA_MARKERS, orthologs=False, programs_format="franca"),
    "celegans": dict(
        ot="celegans", manifest="celegans",
        pairs=tuple((f"{a}-{b}", f"Celegans_{a}_to_{b}", a, b) for a, b in zip(
            ("lt100", "100-130", "130-170", "170-210", "210-270", "270-330", "330-390", "390-450", "450-510", "510-580", "580-650"),
            ("100-130", "130-170", "170-210", "210-270", "270-330", "330-390", "390-450", "450-510", "510-580", "580-650", "gt650"))),
        id_col=None, labels=("cell_type", "lineage"), keep=("embryo_time", "cell_subtype", "batch"),
        replicate=lambda o: o["batch"].astype(str), replicate_name="batch",
        mito_prefix=CELEGANS_MITO, markers=CELEGANS_MARKERS, orthologs=False),
}
SEED = 0
MIN_DETECT = 0.10
BLANK = ("", "nan", "None", "NaN")


def norm_label(x) -> np.ndarray:
    """Author label as text; a blank / missing label is 'unannotated' (never dropped)."""
    v = pd.Series(x).astype(str).to_numpy()
    return np.where(np.isin(v, BLANK), "unannotated", v)


def name_ids(names, t: str) -> np.ndarray:
    """'<time>:<i>' from an obs index <unit>_<side>_<i> (06_prepare_tacc.Writer / 01_prepare.write_side)."""
    return (t + ":" + pd.Series(np.asarray(names, dtype=str)).str.rsplit("_", n=1).str[1]).to_numpy()


def unit_side(cfg, ot: Path, u: str, side: str, t: str) -> pd.DataFrame:
    """One side of a fitted unit's cells.tsv, indexed by cell ID ('_cid'), labels normalised."""
    c = unit_cells(ot, u)
    s = c[c.side == side].copy()
    s["_cid"] = name_ids(s.obs_name, t) if cfg["id_col"] is None else s[cfg["id_col"]].astype(str).to_numpy()
    for lab in cfg["labels"]:
        s[lab] = "all" if lab == "all" else norm_label(s[lab])
    assert s._cid.is_unique, (u, side)
    return s.set_index("_cid", drop=False)


def gate_sides(cfg, a):
    """(key, unit description, side, time, side table) for every pair and every group of fits. A group's side table
    concatenates its member fits (disjoint cells, each with the gate of its own fit)."""
    for key, u, ts, tt in cfg["pairs"]:
        for side, t in (("source", ts), ("target", tt)):
            yield key, u, side, t, unit_side(cfg, a.ot, u, side, t)
    for key, units, ts, tt in cfg.get("groups", ()):
        for side, t in (("source", ts), ("target", tt)):
            s = pd.concat([unit_side(cfg, a.ot, u, side, t) for u in units])
            assert s.index.is_unique, (key, side, "member fits overlap")
            yield key, f"{len(units)} fits: " + ",".join(units), side, t, s
MIN_PB_CELLS = 10


def mito_index(names, pat) -> np.ndarray:
    """Positions of the mitochondrial genes. A str is a name prefix (every dataset but C. elegans); a tuple is
    an explicit list of gene names, which C. elegans needs because its mitochondrial genes carry CGC names in
    this matrix rather than the MTCE.* sequence names."""
    idx = pd.Index(names)
    return np.flatnonzero(idx.str.startswith(pat) if isinstance(pat, str) else idx.isin(pat))


def times_of(cfg) -> list[str]:
    out = []
    for _, _, ts, tt in cfg["pairs"]:
        for t in (ts, tt):
            if t not in out:
                out.append(t)
    return out


def lognorm(U):
    import scanpy as sc
    U.layers["counts"] = U.X.copy()
    sc.pp.normalize_total(U, target_sum=1e4)
    sc.pp.log1p(U)


def load_cells(cfg, manifest: Path):
    """Every time point, from the unit sides that hold it; a time point held by two units must be the same cells with
    the same counts in both."""
    import anndata as ad
    import scipy.sparse as sp
    m = pd.read_csv(manifest).set_index("pair_id")
    holders: dict[str, list] = {}
    for _, u, ts, tt in cfg["pairs"]:
        holders.setdefault(ts, []).append((u, "source")); holders.setdefault(tt, []).append((u, "target"))
    parts, checks = [], []
    for t in times_of(cfg):
        loaded = []
        for u, side in holders[t]:
            A = ad.read_h5ad(m.loc[u, f"{side}_h5ad"])
            A.obs_names = name_ids(A.obs_names, t) if cfg["id_col"] is None else A.obs[cfg["id_col"]].astype(str).to_numpy()
            assert A.obs_names.is_unique, (u, side)
            loaded.append((u, side, A))
        A = loaded[0][2]
        for u, side, B in loaded[1:]:
            assert set(A.obs_names) == set(B.obs_names), (t, "cell sets differ")
            assert (A.var_names == B.var_names).all(), (t, "genes differ")
            diff = (sp.csr_matrix(A.X) != sp.csr_matrix(B[A.obs_names].X)).nnz
            checks.append({"time": t, "cells": int(A.n_obs), "holders": [f"{x}:{y}" for x, y, _ in loaded],
                           "count_entries_differing_between_holders": int(diff)})
            assert diff == 0, (t, diff)
        A.obs["time"] = t
        parts.append(A)
    U = ad.concat(parts, join="inner", merge="same")
    assert U.obs_names.is_unique
    v = U.X.data if sp.issparse(U.X) else np.asarray(U.X).ravel()
    assert np.allclose(v[:5_000_000], np.round(v[:5_000_000])), "counts not integer"
    U.X = sp.csr_matrix(U.X, dtype=np.float32)
    U.obs["replicate"] = cfg["replicate"](U.obs) if cfg["replicate"] else U.obs["time"].astype(str)
    for lab, (src, mapping) in cfg.get("derived", {}).items():
        v = pd.to_numeric(U.obs[src], errors="coerce").astype("Int64")
        U.obs[lab] = v.map(mapping).astype(str)
        miss = sorted(set(v[U.obs[lab].eq("<NA>") | U.obs[lab].eq("nan")].dropna().unique()))
        assert not miss, f"{lab}: no mapping for {src} {miss}"
    for lab in cfg["labels"]:
        U.obs[lab] = "all" if lab == "all" else norm_label(U.obs[lab])
    return U, checks


def unit_cells(ot: Path, u: str) -> pd.DataFrame:
    return pd.read_csv(ot / u / "cells.tsv.gz", sep="\t", dtype=str, keep_default_na=False, low_memory=False)


def gene_sets(cfg, a, genes: pd.Index) -> dict[str, list[str]]:
    """MSigDB hallmark (zebrafish: through ZFIN orthologs) plus, if given, the authors' programs (Table S2 rows of
    source canonical_annotation / Fig2D_program_panel with >= 3 genes)."""
    out = {}
    o = None
    if cfg["orthologs"]:
        o = pd.read_csv(a.orth, sep="\t", header=None, usecols=[1, 3], names=["zf", "hs"], dtype=str).dropna().drop_duplicates()
    for line in a.gmt.read_text().splitlines():
        f = line.split("\t")
        hs = set(f[2:])
        zf = set(o.zf[o.hs.isin(hs)]) if o is not None else hs
        out[f[0]] = sorted(zf & set(genes))
    if a.programs:
        if cfg.get("programs_format") == "gmx":
            # WOT tutorial gene_sets.gmx: one set per column, row 1 name, row 2 description, genes below
            g = pd.read_csv(a.programs, sep="\t", header=None, dtype=str)
            for j in range(g.shape[1]):
                gs = [x for x in g.iloc[2:, j].dropna().tolist() if x]
                if len(set(gs)) >= 3:
                    out[f"WOT_{g.iloc[0, j]}"] = sorted(set(gs) & set(genes))
        elif cfg.get("programs_format") == "franca":
            # 05_franca_pdx_reference.py writes a plain set/gene table (Supplementary Tables 1, 7 and 8 and the
            # published panel gene lists); every set is kept, named as deposited
            t = pd.read_csv(a.programs, sep="\t", dtype=str).dropna()
            for name, d in t.groupby("set"):
                gs = sorted(set(d.gene.str.strip()) & set(genes))
                if d.gene.nunique() >= 3:
                    out[str(name)] = gs
        else:
            t = pd.read_csv(a.programs, sep="\t", skiprows=4, dtype=str).dropna()
            t = t[t.source.isin(["canonical_annotation", "Fig2D_program_panel"])]
            for (s, g), d in t.groupby(["source", "group"]):
                gs = sorted(set(d.gene.str.strip()) & set(genes))
                if d.gene.nunique() >= 3:
                    out[f"AUTHORS_{s}_{g}".replace(" ", "_")] = gs
    return out


# ------------------------------------------------------------------------------------------------------------- cells
def stage_cells(cfg, a) -> None:
    import scanpy as sc
    import umap
    t0 = time.time()
    U, checks = load_cells(cfg, a.manifest)
    T_ORDER = times_of(cfg)
    print("cells", U.n_obs, "genes", U.n_vars, {t: int((U.obs.time == t).sum()) for t in T_ORDER}, flush=True)
    C = U.X
    tot = np.asarray(C.sum(1)).ravel(); ngenes = np.asarray((C > 0).sum(1)).ravel()
    mt = mito_index(U.var_names, cfg["mito_prefix"])
    mito = np.asarray(C[:, mt].sum(1)).ravel() / np.maximum(tot, 1)
    lognorm(U)
    sc.pp.highly_variable_genes(U, flavor="seurat", n_top_genes=2000)
    sc.pp.pca(U, n_comps=50, mask_var="highly_variable", random_state=SEED)
    Y = umap.UMAP(n_neighbors=15, min_dist=0.3, random_state=SEED).fit_transform(U.obsm["X_pca"])
    print("umap done", round(time.time() - t0), "s", flush=True)
    T = pd.DataFrame({"cell_id": U.obs_names, "time": U.obs.time.to_numpy(), "replicate": U.obs.replicate.astype(str).to_numpy()})
    for c in cfg["labels"] + cfg["keep"]:
        T[c] = U.obs[c].astype(str).to_numpy() if c in U.obs else ""
    T["umap1"] = Y[:, 0]; T["umap2"] = Y[:, 1]
    T["total_counts"] = tot; T["detected_genes"] = ngenes; T["mito_fraction"] = mito
    gate_rec = []
    for key, u, side, t, s in gate_sides(cfg, a):
        if True:
            here = (T.time == t).to_numpy()
            ids = T.cell_id[here]
            assert here.sum() == len(s) and set(ids) == set(s.index), (u, side)
            for lab in cfg["labels"]:
                assert (s.loc[ids, lab].to_numpy() == T.loc[here, lab].to_numpy()).all(), (u, side, lab)
            ret = s.loc[ids, "retained"].str.lower().eq("true").to_numpy()
            T[f"retained__{key}__{side}"] = pd.Series([None] * len(T), dtype=object)
            T.loc[here, f"retained__{key}__{side}"] = ret
            for col, out in (("score", "score"), ("relative_rejection_margin", "rel_margin"), ("mass_active", "mass_active"),
                             ("mass_all", "mass_all")):
                T[f"{out}__{key}__{side}"] = np.nan
                T.loc[here, f"{out}__{key}__{side}"] = pd.to_numeric(s.loc[ids, col]).to_numpy()
            gate_rec.append({"pair": key, "unit": u, "side": side, "time": t, "cells": int(len(s)), "rejected": int((~ret).sum())})
    present = [g for g in cfg["markers"] if g in U.var_names]
    M = U.X[:, U.var_names.get_indexer(present)].toarray()
    for k, g in enumerate(present):
        T[f"expr__{g}"] = M[:, k]
    sets_rec = []
    for name, genes in gene_sets(cfg, a, U.var_names).items():
        sets_rec.append({"set": name, "genes_in_data": len(genes), "genes": ",".join(genes)})
        if len(genes) < 3:
            continue
        sc.tl.score_genes(U, genes, score_name="_s", random_state=SEED, use_raw=False)
        T[f"score__{name}"] = U.obs["_s"].to_numpy()
    a.out.mkdir(parents=True, exist_ok=True)
    T.to_csv(a.out / "cells.tsv.gz", sep="\t", index=False)
    pd.DataFrame(gate_rec).to_csv(a.out / "gates_per_side.tsv", sep="\t", index=False)
    pd.DataFrame(sets_rec).to_csv(a.out / "gene_sets_scored.tsv", sep="\t", index=False)
    rec = {"dataset": a.dataset, "cells": int(U.n_obs), "genes": int(U.n_vars), "per_time": {t: int((T.time == t).sum()) for t in T_ORDER},
           "shared_time_point_checks": checks, "markers_present": present,
           "markers_missing": [g for g in cfg["markers"] if g not in U.var_names],
           "mito_genes": int(len(mt)),
           "embedding": {"normalisation": "scanpy normalize_total 1e4", "transform": "log1p", "hvg": "seurat, 2000",
                         "pca": "50, random_state 0", "umap": "umap-learn 15 neighbours, min_dist 0.3, euclidean, random_state 0",
                         "scanpy": sc.__version__, "umap_learn": umap.__version__, "subsample": "none"},
           "program_score": "scanpy tl.score_genes on log1p CP10k, ctrl_size 50, n_bins 25, random_state 0",
           "seconds": round(time.time() - t0)}
    (a.out / "cells.json").write_text(json.dumps(rec, indent=1))
    print(json.dumps({k: rec[k] for k in ("cells", "per_time", "shared_time_point_checks", "markers_missing")}), flush=True)


# --------------------------------------------------------------------------------------------------------------- deg
def wilcoxon(L, grp: np.ndarray, genes: np.ndarray, var_names) -> pd.DataFrame:
    import anndata as ad
    import scanpy as sc
    S = ad.AnnData(L[:, genes], obs=pd.DataFrame({"g": pd.Categorical(np.where(grp, "rejected", "retained"))}),
                   var=pd.DataFrame(index=np.asarray(var_names)[genes]))
    S.uns["log1p"] = {"base": None}
    sc.tl.rank_genes_groups(S, "g", groups=["rejected"], reference="retained", method="wilcoxon", tie_correct=True, pts=True)
    r = sc.get.rank_genes_groups_df(S, group="rejected")
    pts = S.uns["rank_genes_groups"]["pts"]
    r["pct_rejected"] = pts.loc[r.names, "rejected"].to_numpy(); r["pct_retained"] = pts.loc[r.names, "retained"].to_numpy()
    r = r.drop(columns=[c for c in ("pct_nz_group", "pct_nz_reference") if c in r])
    return r.rename(columns={"names": "gene", "scores": "z", "logfoldchanges": "log2fc", "pvals": "p", "pvals_adj": "p_bh"})


def pseudobulk(C, grp: np.ndarray, rep: np.ndarray, genes: np.ndarray, var_names, n_cpus: int):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats
    rows, meta, used = [], [], []
    for h in sorted(set(rep)):
        r, k = (rep == h) & grp, (rep == h) & ~grp
        if r.sum() >= MIN_PB_CELLS and k.sum() >= MIN_PB_CELLS:
            used.append({"replicate": h, "rejected_cells": int(r.sum()), "retained_cells": int(k.sum())})
            for st, idx in (("rejected", r), ("retained", k)):
                rows.append(np.asarray(C[idx][:, genes].sum(0)).ravel()); meta.append({"replicate": h, "status": st})
    if len(used) < 2:
        return None, used
    names = [f"{m['replicate']}_{m['status']}" for m in meta]
    counts = pd.DataFrame(np.vstack(rows).round().astype(np.int64), index=names, columns=np.asarray(var_names)[genes])
    counts = counts.loc[:, counts.sum(0) > 0]
    md = pd.DataFrame(meta, index=names)
    md["status"] = pd.Categorical(md.status, categories=["retained", "rejected"])
    inf = DefaultInference(n_cpus=n_cpus)
    dds = DeseqDataSet(counts=counts, metadata=md, design="~replicate + status", quiet=True, inference=inf)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["status", "rejected", "retained"], quiet=True, inference=inf)
    st.summary()
    r = st.results_df.reset_index()
    r = r.rename(columns={r.columns[0]: "gene", "log2FoldChange": "log2fc", "pvalue": "p", "padj": "p_bh"})
    return r, used


def stage_deg(cfg, a) -> None:
    t0 = time.time()
    U, _ = load_cells(cfg, a.manifest)
    lognorm(U)
    C = U.layers["counts"].tocsr(); L = U.X.tocsr()
    det = (C > 0).tocsr()
    rep_all = U.obs["replicate"].astype(str).to_numpy()
    idx, cell_rows, pb_rows = [], [], []
    for key, u, side, t, s in gate_sides(cfg, a):
        if True:
            here = np.flatnonzero((U.obs.time == t).to_numpy())
            ret_all = s.loc[U.obs_names[here], "retained"].str.lower().eq("true").to_numpy()
            for lab in cfg["labels"]:
                lv = U.obs[lab].astype(str).to_numpy()[here]
                for k in sorted(set(lv)):
                    m_ = lv == k
                    sel = here[m_]; rej = ~ret_all[m_]; rp = rep_all[sel]
                    rec = {"pair": key, "unit": u, "side": side, "time": t, "label": lab, "value": k, "cells": int(len(sel)),
                           "rejected_cells": int(rej.sum()), "retained_cells": int((~rej).sum())}
                    if rej.sum() < 2 or (~rej).sum() < 2:
                        idx.append({**rec, "wilcoxon": "not run: < 2 cells in a group", "pseudobulk": "not run"}); continue
                    D = det[sel]
                    fr = np.asarray(D[rej].mean(0)).ravel(); fk = np.asarray(D[~rej].mean(0)).ravel()
                    genes = np.flatnonzero((fr >= MIN_DETECT) | (fk >= MIN_DETECT))
                    w = wilcoxon(L[sel], rej, genes, U.var_names)
                    for kk, vv in rec.items():
                        w[kk] = vv
                    cell_rows.append(w)
                    if cfg["replicate"] is None:
                        pb, used, why = None, [], "not possible: one sample per time point (no biological replicate)"
                    else:
                        pb, used = pseudobulk(C[sel], rej, rp, genes, U.var_names, a.threads)
                        why = (f"run ({len(used)} {cfg['replicate_name']}s)" if pb is not None else
                               f"not run: {len(used)} {cfg['replicate_name']}(s) with >= {MIN_PB_CELLS} cells in both groups")
                    if pb is not None:
                        for kk, vv in rec.items():
                            pb[kk] = vv
                        pb["replicates_used"] = len(used)
                        pb_rows.append(pb)
                    idx.append({**rec, "genes_tested": int(len(genes)), "wilcoxon": "run", "pseudobulk": why,
                                "replicates_qualifying": json.dumps(used)})
                    print(key, side, lab, k, rec["rejected_cells"], rec["retained_cells"], why, round(time.time() - t0), "s", flush=True)
    a.out.mkdir(parents=True, exist_ok=True)
    pd.concat(cell_rows).to_csv(a.out / "deg_cells.tsv.gz", sep="\t", index=False)
    (pd.concat(pb_rows) if pb_rows else pd.DataFrame()).to_csv(a.out / "deg_pseudobulk.tsv.gz", sep="\t", index=False)
    pd.DataFrame(idx).to_csv(a.out / "deg_index.tsv", sep="\t", index=False)
    print("deg done", round(time.time() - t0), "s", flush=True)


# -------------------------------------------------------------------------------------------------------------- gsea
def stage_gsea(cfg, a) -> None:
    import gseapy
    o = None
    if cfg["orthologs"]:
        o = pd.read_csv(a.orth, sep="\t", header=None, usecols=[1, 3], names=["zf", "hs"], dtype=str).dropna().drop_duplicates()
    keys = ["pair", "side", "time", "label", "value"]
    out, summ = [], []
    for level, f, stat in (("cells", "deg_cells.tsv.gz", "z"), ("replicates", "deg_pseudobulk.tsv.gz", "stat")):
        p = a.out / f
        if not p.exists() or p.stat().st_size < 10:
            continue
        try:  # an empty table is written gzipped (46 bytes, no header) when no pseudobulk was possible (ltl331, job 1264091)
            D = pd.read_csv(p, sep="\t", dtype={"value": str})
        except pd.errors.EmptyDataError:
            continue
        if D.empty:
            continue
        for g, d in D.groupby(keys):
            d = d.dropna(subset=[stat])
            if o is not None:
                m = d[["gene", stat]].rename(columns={"gene": "zf"}).merge(o, on="zf")
                if m.empty:
                    continue
                m = m.loc[m[stat].abs().groupby(m.hs).idxmax()]
                rnk = m.set_index("hs")[stat].sort_values(ascending=False)
            else:
                rnk = d.drop_duplicates("gene").set_index("gene")[stat].sort_values(ascending=False)
            rec = dict(zip(keys, g)) | {"level": level, "statistic": stat, "genes_ranked": int(len(d)),
                                         "human_genes": int(len(rnk)),
                                         "rejected_cells": int(d.rejected_cells.iloc[0]), "retained_cells": int(d.retained_cells.iloc[0])}
            try:
                r = gseapy.prerank(rnk=rnk, gene_sets=str(a.gmt), permutation_num=1000, seed=SEED, min_size=15, max_size=500,
                                   outdir=None, verbose=False, threads=a.threads).res2d.copy()
            except Exception as e:  # recorded, not hidden
                summ.append(rec | {"status": f"failed: {type(e).__name__}: {e}"[:200]}); continue
            for c in ("NES", "NOM p-val", "FDR q-val"):
                r[c] = r[c].astype(float)
            r = r.rename(columns={"NOM p-val": "nom_p", "FDR q-val": "fdr", "Tag %": "tag", "Lead_genes": "lead_genes"})
            for kk, vv in rec.items():
                r[kk] = vv
            out.append(r[list(rec) + ["Term", "NES", "nom_p", "fdr", "tag", "lead_genes"]])
            summ.append(rec | {"status": "run", "sets": int(len(r)), "sets_fdr_lt_0.05": int((r.fdr < 0.05).sum())})
            print(level, g, len(rnk), int((r.fdr < 0.05).sum()), flush=True)
    pd.concat(out).to_csv(a.out / "gsea_hallmark.tsv.gz", sep="\t", index=False)
    pd.DataFrame(summ).to_csv(a.out / "gsea_index.tsv", sep="\t", index=False)


# ------------------------------------------------------------------------------------------------------------- links
def stage_links(cfg, a) -> None:
    import torch
    from confidenceot.blockwise import CoordinateCost, _full_precision_matmul, _rebuild
    torch.set_num_threads(a.threads)
    a.out.mkdir(parents=True, exist_ok=True)
    lab = cfg["labels"][0]; idc = "_cid"
    checks = []
    fits = list(cfg["pairs"]) + [(f"{g}_{u.rsplit('_', 1)[1]}", u, ts, tt) for g, units, ts, tt in cfg.get("groups", ()) for u in units]
    for key, u, ts, tt in fits:
        t0 = time.time()
        z = np.load(a.ot / u / "potentials.npz")
        src = unit_side(cfg, a.ot, u, "source", ts).reset_index(drop=True)
        tgt = unit_side(cfg, a.ot, u, "target", tt).reset_index(drop=True)
        assert (src.order.astype(int).to_numpy() == np.arange(len(src))).all() and (tgt.order.astype(int).to_numpy() == np.arange(len(tgt))).all()
        sg = src.retained.str.lower().eq("true").to_numpy(); tg = tgt.retained.str.lower().eq("true").to_numpy()
        assert (z["primary_source_gate"] == sg).all() and (z["primary_target_gate"] == tg).all(), (u, "gates")
        same_gates = bool((z["source_gate"] == sg).all() and (z["target_gate"] == tg).all())
        res = SimpleNamespace(device="cpu", dtype=str(z["dtype"]), source_weights=z["source_weights"], target_weights=z["target_weights"],
                              block_rows=int(z["block_rows"]), source_gate=z["source_gate"], target_gate=z["target_gate"],
                              rejection_cost=float(z["rejection_cost"]), epsilon=float(z["epsilon"]), log_u=z["log_u"],
                              log_v=z["log_v"], inner_converged=True)
        cost = CoordinateCost(np.asarray(z["X"], np.float64), np.asarray(z["Y"], np.float64), float(z["scale"]))
        torch_, _, blocks, pot = _rebuild(cost, res, None)[:4]
        n, m = cost.shape
        sct = src[lab].to_numpy(); types = sorted(set(sct))
        row_all = np.zeros(n); row_act = np.zeros(n); col_all = np.zeros(m); col_act = np.zeros(m)
        best_j = np.full(n, -1); best_v = np.zeros(n)
        per_type = {k: [] for k in types}; top = []
        tmask = torch_.as_tensor(tg, dtype=torch_.float64)
        with _full_precision_matmul(torch_):
            for start, stop in blocks.ranges:
                _, cb = blocks.coupling_block(start, stop, pot.log_u, pot.log_v)
                cb = cb.detach().double()
                row_all[start:stop] = cb.sum(1).numpy(); col_all += cb.sum(0).numpy()
                act = cb * tmask[None, :] * torch_.as_tensor(sg[start:stop], dtype=torch_.float64)[:, None]
                row_act[start:stop] = act.sum(1).numpy(); col_act += act.sum(0).numpy()
                v, j = act.max(1)
                best_v[start:stop] = v.numpy(); best_j[start:stop] = j.numpy()
                A = act.numpy()
                flat = A.ravel(); kk = min(500, flat.size)
                sel = np.argpartition(flat, -kk)[-kk:]
                top += [(start + s // m, s % m, flat[s]) for s in sel if flat[s] > 0]
                bt = sct[start:stop]
                for k in set(bt):
                    rows = np.flatnonzero(bt == k)
                    sub = A[rows].ravel(); kk = min(20, sub.size)
                    sel = np.argpartition(sub, -kk)[-kk:]
                    per_type[k] += [(start + rows[s // m], s % m, sub[s]) for s in sel if sub[s] > 0]
        f = lambda x: pd.to_numeric(x).to_numpy()
        chk = {"pair": key, "unit": u, "source_cells": n, "target_cells": m, "blockwise_gates_equal_primary": same_gates,
               "row_mass_all_max_abs_diff_vs_cells_tsv": float(np.abs(row_all - f(src.mass_all)).max()),
               "row_mass_active_max_abs_diff_vs_cells_tsv": float(np.abs(row_act - f(src.mass_active)).max()),
               "col_mass_all_max_abs_diff_vs_cells_tsv": float(np.abs(col_all - f(tgt.mass_all)).max()),
               "col_mass_active_max_abs_diff_vs_cells_tsv": float(np.abs(col_act - f(tgt.mass_active)).max()),
               "active_mass": float(row_act.sum()), "total_mass": float(row_all.sum()), "seconds": round(time.time() - t0)}
        checks.append(chk); print(json.dumps(chk), flush=True)

        def frame(entries, rule):
            e = pd.DataFrame(entries, columns=["i", "j", "mass"])
            e["source_id"] = src[idc].to_numpy()[e.i]; e["target_id"] = tgt[idc].to_numpy()[e.j]
            e["source_label"] = src[lab].to_numpy()[e.i]; e["target_label"] = tgt[lab].to_numpy()[e.j]
            e["share_of_active_mass"] = e.mass / row_act.sum(); e["rule"] = rule; e["pair"] = key
            return e.drop(columns=["i", "j"])
        top = sorted(top, key=lambda x: -x[2])[:500]
        pt = [e for k in types for e in sorted(per_type[k], key=lambda x: -x[2])[:20]]
        pd.concat([frame(top, "500 largest retained-to-retained entries"),
                   frame(pt, f"20 largest retained-to-retained entries per source {lab}")]).to_csv(
            a.out / f"links_{key}.tsv.gz", sep="\t", index=False)
        ok = sg & (best_v > 0)
        pd.DataFrame({"source_id": src[idc], "source_label": src[lab], "retained": sg, "row_active_mass": row_act,
                      "best_target_id": np.where(ok, tgt[idc].to_numpy()[np.maximum(best_j, 0)], ""),
                      "best_target_label": np.where(ok, tgt[lab].to_numpy()[np.maximum(best_j, 0)], ""),
                      "best_mass": best_v}).to_csv(a.out / f"argmax_{key}.tsv.gz", sep="\t", index=False)
    pd.DataFrame(checks).to_csv(a.out / "links_rebuild_check.tsv", sep="\t", index=False)


# ------------------------------------------------------------------------------------------------------------ clones
def stage_clones(cfg, a) -> None:
    """LARRY lineage barcodes against the gates (counts only). Barcodes were never used in fitting."""
    assert "clone" in cfg["keep"], "clones: dataset has no clone barcode"
    a.out.mkdir(parents=True, exist_ok=True)
    per_cell, tab = [], []
    for key, u, ts, tt in cfg["pairs"]:
        src = unit_side(cfg, a.ot, u, "source", ts); tgt = unit_side(cfg, a.ot, u, "target", tt)
        tcl = tgt.clone.astype(int).to_numpy(); tct = tgt.cell_type.to_numpy()
        types = sorted(set(tct))
        cnt = pd.crosstab(tcl[tcl >= 0], tct[tcl >= 0]).reindex(columns=types, fill_value=0)
        scl = src.clone.astype(int).to_numpy()
        sis = np.isin(scl, cnt.index) & (scl >= 0)
        d = pd.DataFrame({"pair": key, "unit": u, "cell_id": src._cid.to_numpy(), "cell_type": src.cell_type.to_numpy(),
                          "well": src.well.to_numpy(), "library": src.library.to_numpy(), "clone": scl,
                          "barcoded": scl >= 0, "has_target_sister": sis,
                          "retained": src.retained.str.lower().eq("true").to_numpy(),
                          "mass_active": pd.to_numeric(src.mass_active).to_numpy(), "mass_all": pd.to_numeric(src.mass_all).to_numpy()})
        S = cnt.reindex(np.where(sis, scl, -9)).fillna(0).astype(int).to_numpy()
        for k, ty in enumerate(types):
            d[f"target_sisters__{ty}"] = S[:, k]
        d["target_sisters_total"] = S.sum(1)
        per_cell.append(d)
        g = d.groupby(["retained", "barcoded", "has_target_sister", "cell_type"]).size().rename("source_cells").reset_index()
        g.insert(0, "pair", key)
        tab.append(g)
        print(key, len(d), int(d.barcoded.sum()), int(sis.sum()), flush=True)
    pd.concat(per_cell).to_csv(a.out / "clones_source_cells.tsv.gz", sep="\t", index=False)
    pd.concat(tab).to_csv(a.out / "clones_counts.tsv", sep="\t", index=False)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("dataset", choices=sorted(DATASETS))
    p.add_argument("stage", choices=("cells", "deg", "gsea", "links", "clones"))
    p.add_argument("--manifest", type=Path, required=True, help="inputs/<dataset>/manifest.csv of the rerun")
    p.add_argument("--ot", type=Path, required=True, help="ot/<dataset> of the rerun")
    p.add_argument("--gmt", type=Path, required=True, help="MSigDB hallmark, human symbols")
    p.add_argument("--orth", type=Path, help="ZFIN human_orthos.txt (zebrafish)")
    p.add_argument("--programs", type=Path, help="marker programs (LTL331: Sar et al. 2026 Table S2 tsv; Franca: "
                   "05_franca_pdx_reference.py table; Schiebinger: WOT tutorial gene_sets.gmx)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--labels", help="comma-separated label columns to use instead of the dataset's own, "
                   "e.g. --labels state. A derived label is built from the dataset's `derived` entry. "
                   "Write to a separate --out: this changes which groupings deg and gsea produce, "
                   "nothing else.")
    a = p.parse_args()
    cfg = dict(DATASETS[a.dataset])
    if a.labels:
        want = tuple(x.strip() for x in a.labels.split(",") if x.strip())
        known = set(cfg["labels"]) | set(cfg.get("derived", {})) | {"all"}
        bad = [w for w in want if w not in known]
        assert not bad, f"unknown label(s) {bad}; this dataset has {sorted(known)}"
        cfg["labels"] = want
        print(f"labels overridden: {want}", flush=True)
    if a.dataset == "ltl331" and "state" in cfg["labels"]:
        check_state_map()
    {"cells": stage_cells, "deg": stage_deg, "gsea": stage_gsea, "links": stage_links, "clones": stage_clones}[a.stage](cfg, a)


if __name__ == "__main__":
    main()

"""Captions and biological interpretation for the ConfidenceOT-UOT framework figures (numbers from the saved source tables)."""

COMMON = """
**Common panels (CoT-UOT = ConfidenceOT-UOT; the only method shown)**

- **a** Design (schematic) with the actual conditions, times, cell numbers and the definition of an OT unit.
- **b** One fixed joint UMAP of all cells of the application's units. It is used for every view and is never recomputed:
  - built from log1p CP10k, 2,000 HVG, PCA 50 and umap-learn (15 neighbours, seed 0);
  - for display only — the OT cost uses the production coordinates `ranknm256-midrank|none|scale|cos|pca50`;
  - views: state, condition, and the CoT-UOT gate of the shown unit.
- **c** The 150 largest CoT-UOT coupling entries of the shown unit (grey lines) and the 8 largest state-to-state flows (arrows, width ~ mass).
  - The same rule is used in every figure.
  - These are inferred correspondences, not ancestry.
- **d** State composition per condition (all cells of the units).
- **e** Retained (green) and rejected (red) cells per state, source and target separately.
  - Per state: % rejected within the state, and E = P(reject | state) / P(reject).
  - Title: overall rejected share.
- **f** State transition matrix T_ab = Σ_{i∈a, j∈b} P_ij / Σ_{i∈a, j} P_ij.
  - P is the saved CoT-UOT coupling with rejected cells removed (retained to retained), so T_ab is a share of the source state's outgoing mass.
  - Row labels give retained / all cells.
- **g** Marker genes per state and side (dot size: detected fraction; colour: mean log1p CP10k), and feature UMAPs on the panel-b coordinates.
- **h** Cell-level DEG, rejected vs retained (scanpy Wilcoxon, BH-adjusted).
  - Exploratory where one sample per condition exists.
  - Full tables in source_data and the framework export.
- **i** Hallmark GSEA (gseapy prerank of the Wilcoxon statistic, 1,000 permutations). NES colour, FDR size, ring = FDR < 0.05. All 50 sets in source_data.
- **j** OT-weighted programme change Δ_i = Σ_j P_ij s_j / Σ_j P_ij − s_i, for retained source cells with outgoing mass > 0.
  - Median, IQR and 10-90% range per source state.
  - This is an inferred correspondence, not a within-cell change.
- **k, l** Application-specific validation and coverage.
- Supplementary QC (supplementary_qc.*): depth, detected genes, mitochondrial and ribosomal fraction of retained vs rejected cells.
"""

CAP = {
    "sciplex2": "",
    "zebrafish": """
**Zebrafish heart cryoinjury (Hu et al. 2022), ConfidenceOT-UOT.**
- Units: uninjured → 3 dpi and 3 → 7 dpi. 4,000 cells per side, seeded, every injury fibroblast kept. Shown: 3 → 7 dpi.
- **i** Zebrafish has no hallmark collection. Instead: AUROC of marker-programme scores, rejected vs retained, per state.
- **k** CoT-UOT source of nppc and col12a1a fibroblasts (share of incoming mass by source group; 2 subsamples averaged), next to the published lineage evidence:
  - nppc: scar lineage trees and fli1:CreER tracing (Hu 2022, Fig. 5d,e);
  - col12a1a: tcf21:CreER (Fig. 4e).
- **l** Rejected share within depth quartiles. Production gate, all 10,000 cells per side.
""" + COMMON,
    "iwr1": """
**Supporting: Wnt inhibition (IWR-1) at 7 dpi, ConfidenceOT-UOT.**
- Source: morphine-treated hearts; target: morphine + IWR-1 hearts. 3 hearts each.
- **i** Programme-score AUROC (no zebrafish hallmark).
- **k** Rejected share per source heart (production gate).
- **l** Depletion (log2 target / source share) vs source rejected share over cell types.
""" + COMMON,
    "kang": """
**Kang PBMC, IFN-β 6 h (8 donors), ConfidenceOT-UOT.**
- Shown: donor 1488.
- **k** AUROC of the hallmark IFN-α score, rejected vs retained stimulated cells, per type and donor. Original counts and within depth quartiles.
- **l** Donor-paired pseudobulk (PyDESeq2 ~ donor + group, rejected vs retained) hallmark GSEA.
""" + COMMON,
    "larry": """
**LARRY in vitro haematopoiesis (Weinreb et al. 2020), ConfidenceOT-UOT.**
- Shown: LK day 2 → day 4.
- **k** Clonal validation:
  - fate AUROC (Neu- vs Mono-majority barcode sisters) against coverage of eligible day-2 cells, 4 units;
  - median mass on own sisters / chance.
- **l** Early fate genes in the barcode-defined truth programme (Wilcoxon z, Neu- vs Mono-fated day-2 cells; no OT), and rejected share of Neu- vs Mono-fated day-2 cells.
""" + COMMON,
    "franca_escalation": """
**França et al. 2024, Kuramochi + olaparib dose escalation (GSE206125), ConfidenceOT-UOT.**
- States: the authors' continuum states S1-S5 (G1 cells only; others 'not G1').
- Shown: 80 → 160 µM.
- **k** Target cells retained for every adjacent stage pair of the three escalation series (Kuramochi, A375, PC9), and for naive → distant stages (diamonds).
- **l** Mean programme score per stage (z across stages). The x axis is stage order, not elapsed time.
""" + COMMON,
    "franca_acute": """
**França et al. 2024, Kuramochi naive → acute persisters (P, 9 days) vs adapted lines (A) at 10 / 320 µM (GSE247688), ConfidenceOT-UOT.**
- Embedding: pool R1. Shown: C → P320, R1.
- **k** Retained target and naive cells, pool R1 vs R2, per condition.
- **l** Wilcoxon z (rejected vs retained) of cycling, interferon, EMT and stress genes, both pools.
""" + COMMON,
    "watermelon": """
**Watermelon PC9 + osimertinib 300 nM (Oren et al. 2021, GSE150949), ConfidenceOT-UOT.**
- Shown: day 7 → day 14, replicate 1. The day-14 library is the three FACS mCherry gates pooled as sequenced.
- **k** Retained share of day-14 cells per mCherry gate (division history; never used in fitting), both replicates; median mass on own barcode sisters / chance.
- **l** Mean programme score per sample (z across samples).
""" + COMMON,
}

INT = {
    "zebrafish": """
**Question.** Which fibroblast states arise after injury, and which earlier states do they correspond to in RNA?

- **Cell states.** col11a1a, proliferating and mpeg1.1 fibroblasts appear at 3 dpi; nppc and col12a1a fibroblasts expand by 7 dpi (panel d).
- **Retained / rejected.** At 3 dpi the new injury states are almost entirely rejected: col11a1a 0.997, proliferating 0.94, regardless of depth. Cardiomyocytes are not rejected.
- **Correspondence (3 → 7 dpi).**
  - nppc fibroblasts receive 0.80-0.82 of their CoT-UOT mass from endocardium, with 49% of nppc cells matched.
  - col12a1a fibroblasts receive most mass from injury fibroblasts (immediate preceding state).

**Validation.** Published scar lineage trees and fli1:CreER tracing support an endocardial origin of nppc fibroblasts; tcf21:CreER supports an epicardial origin of col12a1a. The RNA correspondence agrees for nppc but recovers the preceding state, not the ancestry, for col12a1a.

**Limitations.**
- Endocardial source-side rejection is a depth effect (panel l).
- 4,000-cell subsamples.
- RNA correspondence is not lineage.
""",
    "iwr1": """
**Question.** Does rejection follow the published loss of Wnt-dependent fibroblast states?

- Across cell types, rejection tracks depletion (ρ ≈ −0.75).
- **But** rejection is concentrated in individual source hearts (panel k). With 3 vs 3 hearts, a heart or batch effect cannot be separated from the treatment.
- nppc cells are almost absent in both arms.

**Status.** Supporting / limitation.
""",
    "kang": """
**Question.** Which IFN-β-induced states have no control counterpart, and is this reproducible across donors?

- **Cell states.** IFN-β induces ISGs (ISG15, IFI6, MX1) in all types and a chemokine arm (CXCL10, CCL8, CCL2) in monocytes.
- **Retained / rejected.** Rejected stimulated CD4 T cells are the strongest ISG responders in 8 / 8 donors, robust within depth quartiles. Monocytes show no consistent shift.
- **Correspondence.** Most mass stays within cell type (panel f). Coverage per donor is high.
- **ConfidenceOT contribution.** It flags the extreme responders without changing the cell-type correspondence. No cell-level origin truth exists.

**Limitations.**
- Few rejected cells per donor.
- Ribosomal / ambient axis in control monocytes.
- Cell-level DEG is exploratory; the donor-paired pseudobulk (panel l) is the replicate-aware test.
""",
    "larry": """
**Question.** How much later neutrophil vs monocyte fate is written in the day-2 transcriptome, and does an RNA correspondence follow clonal ancestry?

- **Fate programme.** Barcode-defined: Elane, Mpo, Ctsg, Gfi1 vs Irf8, Ccr2, Csf1r, Mef2c.
- **Correspondence.** Recovers fate at the population level (AUROC ~0.79 at day 4 on the covered cells) but not exact relatives: median sister enrichment below 1.
- **Coverage.** Drops to 68% (day 4) and 11-29% (day 6).
- **The gate does not select a fate**, and rejection is not evidence of no descendants.

**Status.** Informative negative result.
""",
    "franca_escalation": """
**Question.** How does the transcriptional state change along an experimentally ordered olaparib escalation, and where does correspondence break?

- **Continuum.** Adjacent stages keep most of their counterparts; naive → late stages lose most (panel k).
- **Discontinuities.** The two low-retention Kuramochi steps (5 → 10 and 80 → 160 µM) coincide with the authors' state transitions (S2 → S3/S4, S3/S4 → S5).
- **Programmes.** EMT and other programmes shift along the stages (panel l).

**Validation.** Published dose-response curves and the authors' state annotation (RNA-derived; not independent).

**Limitations.**
- One RNA sample per stage.
- Stage order is not elapsed time.
- Population-level result; not genetic resistance.
""",
    "franca_acute": """
**Question.** At matched dose, do acutely treated persisters and adapted lines differ in how they relate to naive cells?

- **Persisters (P).** Keep naive counterparts (most persister cells retained). The matched naive cells are non-cycling and interferon-high; the unmatched naive cells are cycling (E2F / G2M up).
- **Adapted lines (A).** Lack naive counterparts, and their unmatched cells are EMT-high (VIM, FN1, TGFBI).
- Reproduced in both replicate pools (panel k).

**Limitations.**
- Population-level transcriptional result.
- A different platform from the escalation series; not combined with it.
""",
    "watermelon": """
**Question.** Which osimertinib persister states at day 14 lack a day-7 counterpart, and does division history (measured independently) support it?

- **Retained / rejected.** Non-cycling (mCherry-high) day-14 cells are nearly all retained. About half of the cycling persisters (mCherry-low) are rejected, in both replicates, and the rejected day-14 cells are E2F / MYC / G2M-high.
- **Barcodes.** No sister recovery.

**Limitations.**
- The day-14 library is gate-sorted, so it does not reflect population frequencies.
- Day 0 → 3 rejects nearly all naive cells (a large drug shift, not death).
- Day 3 → 7 differs between replicates.
""",
}

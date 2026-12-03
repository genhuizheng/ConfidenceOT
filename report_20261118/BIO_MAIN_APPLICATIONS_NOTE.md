# Main-deck applications: sciPlex2 Nutlin-3a and zebrafish heart cryoinjury

Note for `out/ConfidenceOT_bio_20261202_main.pptx` (2026-12-02). The other six applications are in
`out/ConfidenceOT_bio_20261202_more_applications.pptx`. Every number below is read from
`report_20261201_bio/framework/<app>/source_data/*.tsv`, the tables behind the plotted panels. These are the same
numbers as on the slides.

## 1. Why these two

The two applications ask the two questions ConfidenceOT-UOT is built for. Each also has evidence the OT never sees.

| | sciPlex2 Nutlin-3a | Zebrafish cryoinjury |
|---|---|---|
| Setting | Perturbation (drug vs vehicle, dose series) | Time course (uninjured -> 3 dpi -> 7 dpi) |
| What the gate should find | States removed by the drug (cycling cells) and states created by it (p53-arrested cells) | Injury states with no earlier counterpart |
| What the coupling should find | Retained vehicle cells matched to more p53-high, less cycling treated cells | Which earlier state each new fibroblast state corresponds to |
| Independent evidence | Replicate wells, dose response, known mechanism (MDM2 -> p53 -> p21), Dex control | Published scar lineage trees, fli1:CreER and tcf21:CreER tracing (Hu et al. 2022) |
| What it shows about the method | Rejection follows the drug's effect, and is not a proliferation detector | RNA correspondence can agree with lineage (nppc) or disagree with it (col12a1a) |

sciPlex2 has a well-understood mechanism and controls, so the gate can be checked against what should happen. The
zebrafish data have lineage tracing, which tests the boundary between RNA correspondence and ancestry. That boundary
is the most common over-reading of OT results.

## 2. Technical details common to both

**Method shown.** ConfidenceOT-UOT only. The gate is M4-E at acceptance 0.99. The couplings are the saved fits; no
fit was rerun for the figures. Per-cell confidence scores were not saved by those fits (only the gates), so no
confidence score is plotted.

**OT cost space.** `ranknm256-midrank|none|scale|cos|pca50`, the production preprocessing, computed from raw counts.

**Display embedding (panel b).** log1p CP10k, 2,000 HVG (scanpy seurat flavour), PCA 50, umap-learn (15 neighbours,
min_dist 0.3, seed 0).
- One fixed embedding per application is reused in every view.
- It is for display only. Distances on the UMAP are not the OT cost.

**What "rejected" means.** The gate found no counterpart for the cell in the other sample, in the OT cost space. It
does not mean death, and a retained match does not mean ancestry.

**Panel definitions** (same in both figures):

| Panel | Quantity |
|---|---|
| c | The 150 largest coupling entries, plus the 8 largest state-to-state flows (arrow width ~ mass) |
| d | State share per condition, all cells of the application's units |
| e | Rejected share per state and side, and enrichment E = P(reject \| state) / P(reject) |
| f | T_ab = Σ_{i∈a, j∈b} P_ij / Σ_{i∈a, j} P_ij on retained-to-retained mass. This is a share of state a's outgoing mass; row labels give retained / all cells |
| g | Marker dot plot (size: detected fraction; colour: mean log1p CP10k) and feature UMAPs |
| h | Cell-level DEG, rejected vs retained (scanpy Wilcoxon, BH). Exploratory: not a pseudobulk test |
| i | sciPlex2: hallmark GSEA (gseapy prerank of the Wilcoxon statistic, 1,000 permutations; all 50 sets in source_data). Zebrafish: AUROC of marker-programme scores, rejected vs retained, because zebrafish has no hallmark collection |
| j | Δ_i = Σ_j P_ij s_j / Σ_j P_ij − s_i for retained source cells with outgoing mass > 0. This is the programme score of the matched target cells minus the cell's own score. It is an inferred correspondence, not a within-cell change |
| k, l | Application-specific validation and coverage |
| QC | Depth, detected genes, mitochondrial and ribosomal fractions of retained vs rejected cells |

## 3. sciPlex2 Nutlin-3a (Srivatsan et al. 2020)

**Data and unit.**
- A549 cells, 24 h, vehicle vs Nutlin-3a, 6 hashed wells per condition.
- There is one OT unit per dose: vehicle -> 5, 10 and 50 µM.
- Shown unit: vehicle -> 10 µM, with 1,002 source and 1,096 target cells.
- Phase (G1 / S / G2M) is inferred from RNA.

**Biology being tested.** Nutlin-3a blocks the MDM2–p53 interaction. p53 is stabilised, induces CDKN1A (p21) and
MDM2, and cells arrest in G1. Treatment should therefore remove cycling states and create a p53-high G1 state with no
vehicle counterpart.

**Results.**
- **Composition (d).**
  - G1 share: 0.38 in vehicle, then 0.79 / 0.81 / 0.53 at 5 / 10 / 50 µM.
  - G2M share: 0.45 in vehicle, then 0.15 / 0.14 / 0.32.
- **Gate (e), 10 µM.**
  - Vehicle side: 61% of vehicle cells are rejected. Rejection is highest in G2M (316 / 448, E = 1.15) and S (0.61), against 0.51 in G1.
  - Treated side: 44% of treated cells are rejected, mostly G1 (443 / 883, E = 1.14) against G2M 0.16.
  - The cells with no counterpart are the cycling vehicle cells and the arrested treated cells.
- **Who the rejected treated cells are (h, i).**
  - DEG, up in rejected: MDM2, TP53I3, AKR1B10, CDKN1A. Down: MKI67, TPX2, CENPF, POLQ.
  - Hallmark GSEA, treated side, all doses: p53 up (NES +2.5 to +3.4); E2F and G2M down (−1.9 to −2.4).
  - The new state is p53-high and non-cycling.
- **Markers (g).** Mean log1p, vehicle -> treated:
  - CDKN1A 0.17 -> 2.10 in G1;
  - MDM2 0.96 -> 3.57 in G1;
  - MKI67 1.82 -> 0.88 in G2M.
- **Retained correspondences (f, j).**
  - G1 -> G1 is 0.73.
  - Retained G2M and S vehicle cells send 0.58 and 0.64 of their mass to treated G1.
  - The matched treated cells have higher p53 in every phase (median Δ +0.086 G1, +0.095 S, +0.101 G2M) and lower E2F in S (−0.12) and G2M (−0.10), but not in G1 (+0.01).
- **Validation (k).**
  - Rejected share of vehicle wells rises with dose: median 0 at 0.1–0.5 µM, 0.17 at 5 µM, 0.62 at 10 µM, 0.49 at 50 µM.
  - Dex lowers the cycling share from 0.54 to 0.29 with a rejected share of 0.04 or less.
- **Cross-phase mass (l).**
  - Cycling vehicle mass sent to non-cycling treated cells is 0.33 at 0.1 µM (all cycling cells retained), 0.74 at 5 µM (76% retained) and 0.60 at 10 µM (32% retained).

**Biological meaning.**
- The gate recovers the expected Nutlin-3a phenotype without phase labels: proliferating cells are depleted, and a p53-arrested state appears that has no vehicle counterpart.
- The retained couplings point in the direction of the mechanism: more p53 and less E2F in the matched treated cells.
- **The Dex control is what makes this more than a proliferation readout.** Dex shifts the cycling proportion strongly but leaves both states present on both sides. The gate transports those cells instead of rejecting them. Rejection therefore marks a missing counterpart, not a change in proportions.

**Limits.**
- Phase is inferred from RNA, and a lower cycling share is not cell death.
- About half of the non-cycling vehicle cells are also rejected at 10 µM. The treated G1 cells are p53-shifted, so many vehicle G1 cells lack a close match. The rejection is not confined to cycling cells.
- At 10 µM the cross-phase share (0.60) is about the non-cycling share of treated cells. At this coverage it does not show a cell-specific arrest trajectory. The 0.1 µM value (0.33, with no drug effect) is the baseline.
- There is no cell-level origin truth, and the 50 µM unit has few cells.

## 4. Zebrafish heart cryoinjury (Hu et al. 2022)

**Data and units.**
- Hearts at three time points: uninjured, 3 dpi and 7 dpi.
- Two OT units: uninjured -> 3 dpi and 3 -> 7 dpi.
- Each side is a seeded subsample of 4,000 cells, keeping every injury fibroblast; 2 subsamples.
- Shown unit: 3 -> 7 dpi.
- The depth analysis (l) uses all 10,000 cells per side with the production gate.

**Biology being tested.** After cryoinjury the zebrafish heart forms transient injury fibroblast states and then
regenerates. Hu et al. traced two of these states:
- **nppc fibroblasts** come from endocardium (scar lineage trees, fli1:CreER);
- **col12a1a fibroblasts** come from epicardium (tcf21:CreER).

The question is whether RNA correspondence at successive time points recovers these origins.

**Results.**
- **Composition (d), uninjured -> 3 dpi -> 7 dpi.**
  - col11a1a fibroblasts 0 -> 0.056 -> 0.004;
  - macrophages 0.046 -> 0.132 -> 0.033;
  - nppc fibroblasts 0.002 -> 0.001 -> 0.054;
  - col12a1a fibroblasts 0.001 -> 0.013 -> 0.075.
- **New injury states are rejected, and this is not depth.**
  - In uninjured -> 3 dpi, col11a1a fibroblasts are 0.997 rejected and proliferating fibroblasts 0.94.
  - col11a1a fibroblasts are 0.93–1.00 rejected in every depth quartile (l).
  - The uninjured heart has no counterpart for these states.
- **Gate (e), 3 -> 7 dpi.**
  - 3 dpi side: 37% rejected, highest in macrophages (0.82, E = 2.19) and col11a1a fibroblasts (0.75).
  - 7 dpi side: 18% rejected, highest in nppc fibroblasts (0.52, E = 2.95).
  - Cardiomyocytes are about 0.
- **Flows (c, f).**
  - The largest flows stay within type: endocardium (atrium 0.043, ventricle 0.027), epicardium (0.023), cardiomyocytes (0.021).
  - Retained col11a1a (81 / 319) and proliferating (25 / 41) fibroblasts send 0.62 and 0.48 of their mass to col12a1a fibroblasts.
- **Origin of nppc fibroblasts (k).**
  - nppc fibroblasts receive 0.82 of their incoming mass from endocardium (0.815 and 0.825 in the two subsamples); 49% of nppc cells are matched.
  - They still express endocardial genes: cdh5 1.74 and vwf 1.86 (mean log1p), next to nppc 3.39 (g).
- **Origin of col12a1a fibroblasts (k).** 0.66 of their mass comes from injury fibroblasts and 0.16 from epicardium.
- **Rejected 7-dpi cells (h, i).**
  - DEG, up in rejected: phlda2, hspb1, sparc, serpine1, serpinh1b (matrix and stress genes). Down: aqp8a.1, podxl, rplp2, cox7a1.
  - Rejected nppc cells score higher on the injury-fibroblast programme (AUROC 0.75).
- **OT-weighted change (j).**
  - The injury-fibroblast score falls in the matched 7-dpi cells for retained col11a1a (median −0.64), proliferating (−0.54) and col12a1a (−0.54) fibroblasts. This is consistent with the injury programme resolving from 3 to 7 dpi.
  - It is about 0 for endocardium.

**Biological meaning.**
- **nppc fibroblasts agree with lineage.** RNA correspondence assigns them to endocardium, as the published tracing does. Here RNA can follow lineage because the derived fibroblasts keep part of the endocardial programme (cdh5, vwf).
- **col12a1a fibroblasts disagree with lineage.** RNA correspondence assigns them to the injury fibroblasts that precede them at 3 dpi (0.66), not to their traced epicardial origin (0.16). OT on RNA recovers the nearest preceding state, which is not necessarily the ancestor.
- This is the clearest example in the project of why a coupling is reported as "correspondence", never as "ancestry".
- **The injury states with no uninjured counterpart are biological novelty, not a technical artefact.** Their rejection does not change across depth quartiles.

**Limits.**
- **Source-side endocardium rejection is a depth effect.** In uninjured -> 3 dpi, rejected share falls from Q1 to Q4: ventricle 0.75 -> 0.16, atrium 0.93 -> 0.30. These rejections should not be read biologically.
- The nppc rejection also falls with depth (0.54 -> 0.26 from Q2 to Q4), so part of it is depth.
- The results come from 4,000-cell subsamples, and only 2 subsamples were run.
- There is one sample per time point, so the DEG is cell-level and exploratory.
- There is no zebrafish hallmark collection, so panel i uses marker programmes instead of GSEA.

## 5. What the two applications support together

| Claim | Supported? |
|---|---|
| The gate rejects states that exist on one side only (drug-created, drug-removed, injury-created) | Yes, in both, with controls (Dex; depth quartiles for col11a1a) |
| Rejection is not just a change in proportions | Yes: Dex shifts cycling share 0.54 -> 0.29 with ≤ 0.04 rejected |
| Retained couplings move in the biologically expected direction | Yes: p53 up / E2F down (sciPlex2); injury programme resolving (zebrafish) |
| A coupling identifies ancestry | **No**: nppc agrees with tracing, col12a1a does not |
| Every rejection is biological | **No**: endocardium (and part of nppc) rejection follows sequencing depth |
| Rejection means death | Not tested, and not claimed |

## 6. Files

| What | Where |
|---|---|
| Decks | `out/ConfidenceOT_bio_20261202_main.pptx` / `.pdf`, `out/ConfidenceOT_bio_20261202_more_applications.pptx` / `.pdf` |
| Split script | `split_bio_deck.py`, run on the hand-edited `out/ConfidenceOT_bio_applications_20261202.pptx` |
| Figures and tables | `report_20261201_bio/framework/{sciplex2,zebrafish}/`: `main_figure.*`, `panels/`, `source_data/`, `captions.md`, `analysis_manifest.json` |
| Units | `sciplex2_Nutlin_{5,10,50}` (shown: `sciplex2_Nutlin_10`); `zf_ctrl3_s1`, `zf_d3d7_s1` (shown: `zf_d3d7_s1`) |

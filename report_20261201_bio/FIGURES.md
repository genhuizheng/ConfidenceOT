# Biological application figures, 2026-12-01

Four independent application figures (A-D), one supporting panel set (B-supp, IWR-1) and two cancer figures (E França 2024,
F Watermelon). Each figure is a separate candidate; nothing is merged.

## Fixed setting for all figures

**Data and preprocessing**
- Preprocessing (production): `ranknm256-midrank|none|scale|cos|pca50`.
- Cost: 2 − 2 cos on PCA-50 coordinates, divided by the median pair cost.

**Methods (only these four)**
- BOT: entropic, ε 0.1.
- UOT: KL, ε 0.1, λ 1, every cell open.
- ConfidenceOT-BOT and ConfidenceOT-UOT: M4-E gate, within-side-split calibration, acceptance 0.99.
- All four are fitted on identical cells per unit (`lineage_validation/app_bio_20261201/10_four_methods.py`, TACC job 1187457; pilots `cancer_pilots_20261201/02_four_methods.py`, job 1187503).
- Exact BOT is kept in the source tables where n × m ≤ 1.2e7.
- UOT mass loss is never read as rejection: only the two ConfidenceOT gates define rejected cells.

**Provenance check**
- The refitted ConfidenceOT-UOT gates agree with the production TACC gates on 0.98-1.00 of cells for sciPlex2 and Kang.
- The exception is Nutlin 100 µM: 0.87 agreement, on 86 cells.

**Cells, coverage and denominators**
- Full units for sciPlex2 and Kang.
- Seeded 4,000-cell subsamples per side for zebrafish (2 seeds, every injury fibroblast kept), LARRY (every barcoded day-2 cell kept) and the pilots.
- Coverage is always shown: retained cells, and transported mass where relevant.
- Every mass share states its denominator.

**Expression and DE**
- log1p CP10k.
- Wilcoxon z for single-cell DE; PyDESeq2 `~ donor + group` for Kang pseudobulk.
- Hallmark GSEA: gseapy prerank, all 50 sets shown, a dot marks FDR < 0.05.
- Depth control: counts thinned to the 25th depth percentile, and rejected share within depth quartiles.

**Code and outputs**
- Plotting code: `report_20261201_bio/fig*.py`.
- Outputs per figure: `out/<Figure>/` (PNG, PDF, SVG, one file per panel, `source_data/*.tsv`; gitignored).

---

## Figure A | sciPlex2 Nutlin-3a: proliferating and p53-arrested states

### Caption
- **a** A549 cells, 24 h, vehicle vs Nutlin-3a 0.1-100 µM.
  - 1,002 vehicle cells in 6 hashed wells.
  - 86-1,096 treated cells in 6 wells per dose.
  - Dex (GR agonist) is the control drug.
  - One OT unit per dose (schematic).
- **b** Cycling (S or G2M, Tirosh lists) share per well.
  - Vehicle wells: 0.48-0.72.
  - Nutlin 5 µM: 0.16-0.24; 10 µM: 0.14-0.22 (all 6 wells).
  - The share rises again at 50-100 µM, where few cells remain (86 at 100 µM).
  - Dex: 0.26-0.34.
- **c** Rejected share of vehicle cells by phase (ConfidenceOT-UOT).
  - Cycling 0.24 vs non-cycling 0.06 at 5 µM.
  - Cycling 0.68 vs non-cycling 0.51 at 10 µM.
  - Dex ≤ 0.01.
- **d** p53 targets and cycling genes in retained vs rejected cells on each side.
  - Dot size: detected fraction; colour: mean log1p CP10k.
- **e** Hallmark GSEA, rejected vs retained, vehicle (source) and treated (target) sides, original and depth-thinned counts.
  - Source: E2F and G2M NES 3.9 / 3.7 at 5 µM (3.0 / 2.9 thinned).
  - Target: P53_PATHWAY NES 2.7 / 3.5 / 2.5 at 5 / 10 / 50 µM; E2F and G2M −1.5 to −2.6.
- **f** Mass leaving cycling vehicle cells (denominator = their transported mass).
  - Bars: share going to non-cycling treated cells, per method; dashed line = non-cycling share of the treated population.
  - Right column: retained cycling vehicle cells.
  - 10 µM: BOT 0.79, UOT 0.77, ConfidenceOT-BOT 0.60, ConfidenceOT-UOT 0.60 (with 28-32% of cycling vehicle cells retained).
- **g** p53-high treated cells (top quartile): share of their incoming mass from cycling vehicle cells.
  - BOT 0.68, ConfidenceOT 0.58-0.59 at 10 µM; 47% of these cells are retained by ConfidenceOT.
- **h** Depth controls.
  - NES on original vs thinned counts (r = 0.68 over all sets; E2F, G2M and p53 sit on the diagonal).
  - Depth AUROC of rejection at doses with ≥ 90 rejected cells: 0.39-0.61; 0.82 at 100 µM (138 rejected vehicle cells).

### Source data
`analysis/figA_sciplex2/`:
- design.tsv, wells.tsv
- markers.tsv
- gsea_hallmark.tsv, de_*.tsv.gz
- transport.tsv (all methods, including exact BOT)
- depth.tsv

### Interpretation
- Nutlin-3a inhibits MDM2, stabilises p53 and induces p21 (CDKN1A) and G1 arrest. The treated population loses most cycling cells (b).
- The vehicle cells without a treated counterpart are the proliferating ones (c, e). The treated cells without a vehicle counterpart are the strongest p53 responders (e).
- BOT and UOT must place every cycling vehicle cell somewhere and send ~77-79% of its mass onto arrested cells. ConfidenceOT leaves most of those cells unmatched and lowers that cross-state mass (f).

### Validation
- Dose structure.
- Replicate wells (b).
- Drug mechanism.
- The paper's Fig. 2E shows p53 targets rising with Nutlin dose (verified in the PMC text).
- Dex control.

### Limitations
- The cycling label comes from the same RNA. A lower RNA cycling fraction is not cell death, and the pilot paper itself reports no proliferation loss (only its 188-compound screen does).
- The gate is not a proliferation detector. Dex lowers the cycling share 0.55 → 0.28 but rejects ≤ 0.01.
- Many non-cycling vehicle cells are also rejected at 10 µM (0.51).
- 50-100 µM: survivors are few and enriched for cycling cells, so they are not interpreted.

---

## Figure B | Zebrafish heart cryoinjury: injury fibroblast states and their RNA source vs lineage evidence

### Caption
- **a** Uninjured → 3 dpi → 7 dpi, 10,000 cells per side (production units). Lineage = published evidence.
- **b** Injury fibroblast states per heart (% of cells), absent before injury.
- **c** Marker genes:
  - col11a1a / col12a1a / postnb;
  - nppc / spock3 / vwf / cdh5;
  - mki67 / top2a;
  - tcf21; col1a2; myl7.
- **d** Rejected share of target-side cells per type (production ConfidenceOT-UOT, all cells).
  - At 3 dpi: col11a1a 0.997, proliferating 0.94, mpeg1.1 0.83, col12a1a 0.75.
  - Ventricular cardiomyocytes ≤ 0.005.
- **e** Rejected share within depth quartiles.
  - col11a1a and proliferating fibroblasts: rejected in every quartile.
  - Uninjured endocardium (source side): rejection falls from 0.75-0.93 (shallow) to 0.16-0.30 (deep), a depth effect.
- **f** Uninjured → 3 dpi, RNA source of col11a1a / proliferating fibroblasts.
  - BOT and UOT put 47-50% of col11a1a incoming mass on endocardium.
  - ConfidenceOT retains no col11a1a cell (0%), and 5-7% of proliferating fibroblasts.
- **g** 3 → 7 dpi, RNA source of nppc fibroblasts (2 subsamples, range shown).
  - Endocardium share: BOT 0.48, UOT 0.52, ConfidenceOT-BOT 0.80, ConfidenceOT-UOT 0.82.
  - nppc cells retained by ConfidenceOT: 54% / 49%.
  - Published evidence:
    - scar lineage trees: nppc fibroblasts share nodes with endocardium (Hu 2022, Fig. 5d);
    - fli1:CreER tracing: endothelial label in nppc cells at 7 dpi (Fig. 5e).
- **h** Decomposition: the ConfidenceOT gates applied to the gate-free BOT / UOT couplings after the fit.
  - Source gate only: 0.71-0.72.
  - Target gate only: 0.62-0.68.
  - Both gates: 0.80-0.81.
  - ConfidenceOT refit: 0.80-0.82.
- **i** col12a1a fibroblasts, 3 → 7 dpi.
  - All methods: 0.64-0.67 of incoming mass from injury fibroblasts (col11a1a etc.); epicardium 0.10-0.17.

### Source data
`analysis/figB_zebrafish/`:
- composition.tsv
- rejection.tsv, rejection_by_depth.tsv
- markers.tsv
- origins.tsv
- nppc_decomposition.tsv

### Interpretation
- Cryoinjury creates fibroblast states (col11a1a, proliferating, later nppc and col12a1a) without an uninjured counterpart. ConfidenceOT flags them as new rather than inventing a source. BOT/UOT assign half of the col11a1a mass to endocardium, against the paper's evidence of epicardial ancestry.
- For nppc fibroblasts, confidence-aware correspondence agrees better with the independent endocardial lineage evidence (0.80 vs 0.48-0.52).
- **Why the methods differ (h):** the gain comes almost entirely from which cells are kept, not from a changed coupling.
  - Excluded source cells without a credible counterpart: injury fibroblasts and other types that gate-free OT spreads into nppc.
  - Poorly matched nppc targets are excluded.
  - Coverage drops to ~50% of nppc cells, mostly the shallower ones.
- col12a1a shows the difference between immediate state and ancestry. RNA correspondence points to the preceding injury fibroblast state (consistent with the paper's trajectory: constitutive → col11a1a → col12a1a). The ancestry is epicardial (tcf21:CreER, Fig. 4e), which RNA-only OT does not recover.

### Validation
Published lineage evidence (Hu 2022) only; no other OT implementation was run.

### Limitations
- Endocardial source-side rejection is a depth effect.
- col12a1a target rejection at 3 dpi is depth-dependent (0.36-0.92 across quartiles).
- Only 4 nppc cells at 3 dpi.
- Method comparisons are on 4,000-cell subsamples.
- RNA correspondence is not ancestry.

---

## Figure B-supp | IWR-1 (Wnt inhibition), morphine vs morphine + IWR-1, same dpi

### Caption
- **a** Share per heart of valve, spock3 and perivascular fibroblasts and col12a1a.
- **b** Depletion (log2 target / source share) vs source rejected share over types.
  - Spearman −0.75 (7 dpi, 25 types) and −0.36 (3 dpi).
- **c** Rejected share per source heart.
  - At 7 dpi, hearts Hr14 / Hr15 have 0.99-1.00 of endocardium rejected vs 0.19 in Hr30.
  - At 3 dpi, one heart (Hr10) carries almost all rejection.
- **d** 7 dpi:
  - BOT and UOT send 37-55% of the mass of valve / spock3 / perivascular cells to macrophages;
  - ConfidenceOT leaves them unmatched.

### Source data
`analysis/figB_iwr1/`

### Interpretation
- Rejection follows the published depletion of Wnt-dependent states at the cell-type level.
- **But** the rejection is driven by individual hearts, so a heart or batch effect cannot be separated from the treatment with 3 vs 3 hearts.
- nppc cells are nearly absent in both arms (1-4 cells), so the main published effect cannot be tested.

### Status
Supporting / limitation panel.

---

## Figure C | Kang PBMC IFN-β: response heterogeneity across 8 donors

### Caption
- **a** 8 donors, control vs IFN-β 6 h, one OT unit per donor. 12,193 control and 12,220 stimulated cells.
- **b** Hallmark IFN-α score per donor and type, control vs stimulated. Strongest in monocytes and DC.
- **c** Single ISGs per type (donor median). CXCL10 / CCL8 / CCL2 are myeloid-specific.
- **d** Stimulated cells, AUROC of the ISG score, rejected vs retained, per donor. Four versions: original, thinned, within depth quartiles, within ribosomal tertiles.
  - CD4 T cells: 0.62-0.97 in 8 / 8 donors; 0.70-0.98 within depth quartiles; 0.32-0.93 within ribosomal tertiles.
  - Monocytes: no consistent shift (CD14+ median 0.55, FCGR3A+ 0.33).
- **e** Donor-paired pseudobulk GSEA (all 50).
  - Stimulated CD4 T rejected: IFN-α NES 1.72 (FDR 0.005), IFN-γ 1.61 (FDR 0.02); 7 donors.
  - Control CD14+ rejected: IFN-α −3.06, IFN-γ −2.80, TNFα −2.20, inflammatory −2.13 (FDR < 0.001); 8 donors.
- **f** Confounders:
  - depth AUROC 0.16-0.65;
  - ribosomal-fraction AUROC: control monocytes 0.85-0.87 (rejected are RP-high); stimulated CD4 T 0.09.
- **g** Four methods per donor:
  - same-type share of transported mass: BOT 0.69, UOT 0.70, ConfidenceOT 0.70-0.72 (exact BOT 0.80, in source data);
  - ISG-high stimulated CD4 T retained: 0.93-0.95;
  - their incoming mass from control CD4 T: 0.76-0.80;
  - ISG shift of matched control CD4 T: ≈ 0.50 for all methods.

### Source data
`analysis/figC_kang/`:
- design.tsv, response.tsv
- heterogeneity.tsv
- pseudobulk_*
- transport.tsv

### Interpretation
- IFN-β induces a pan-leukocyte ISG programme and a myeloid-specific chemokine arm.
- Within stimulated CD4 T cells, the cells without a control counterpart are the strongest ISG responders, reproducibly across all 8 donors and robust to depth.
- This does not hold for monocytes; the rejected control monocytes are ISG-low and ribosome-high.
- **Genuine limitation:** ConfidenceOT barely changes the correspondence. Same-type share, ISG shift and CD4 T matching are nearly identical across the four methods. Its contribution here is flagging the extreme responders, not re-routing mass.

### Limitations
- Few rejected cells per donor (stimulated CD4 T: 3-55).
- The control-monocyte signature overlaps a ribosomal / ambient axis.
- Donor 1015 dominates the rejected control monocytes.

---

## Figure D | LARRY haematopoiesis: early fate bias vs clonal ancestry

### Caption
- **a** Barcoded LSK / LK progenitors, day 2 → day 4 / 6.
  - Truth = Neu / Mono composition of a day-2 cell's barcode sisters (clones with ≥ 2 Neu + Mono sisters).
  - Eligible day-2 cells: 120 / 402 / 454 / 236.
- **b** Early fate genes, Wilcoxon z, Neu- vs Mono-fated day-2 cells.
  - Neu-fated: Elane, Mpo, Ctsg, Gfi1, Cebpe.
  - Mono-fated: Irf8, Ccr2, Csf1r, Mef2c.
- **c** Hallmark GSEA of the fate programme (all 50).
  - Mono-fated cells are higher in E2F, G2M and MYC targets and in inflammatory / IFN sets (LK d2→d4).
- **d** Fate AUROC from the coupling (covered cells) and coverage:
  - BOT / UOT 0.78-0.79 (LK d2→d4, LSK d2→d4), falling to 0.57-0.62 at day 6;
  - ConfidenceOT similar AUROC on 52-83% of cells at day 4, and 0.4-29% at day 6.
- **e** Clone-level Spearman (predicted vs observed).
- **f** Exact relatives: mass on own sisters / chance.
  - Median ≤ 1 for every method.
  - ConfidenceOT medians 0.00-0.04 at day 4.
- **g** Rejected share of Neu- vs Mono-fated day-2 cells: no systematic difference.
- **h** Summary table for LK d2→d4.

### Source data
`analysis/figD_larry/`

### Interpretation
- The day-2 transcriptome carries a measurable, canonical early fate bias. OT recovers clone-level fate agreement (AUROC ~0.79), which decays with the interval.
- OT does not recover exact relatives.
- **Negative result:** ConfidenceOT does not improve fate prediction or relative recovery and does not select a fate. It mainly lowers coverage. Rejection is not evidence that a cell has no descendants.

### Limitations
- Target subsample of 4,000 cells.
- Few eligible clones at LSK d2→d4.
- LK d2→d6 flagged in the production calibration.

---

## Figure E | França 2024 resistance continuum

### Caption
- **a** Three escalation series, each stage seeding the next:
  - Kuramochi + olaparib, 10 stages, culture day 6-311;
  - A375 + dabrafenib, 9 stages, day 5-58;
  - PC9 + osimertinib, 9 stages, day 5-68.
- Acute arms: naive cells 9 days at one dose (Kuramochi 10 / 320 µM, 2 replicate pools; PC9 1.2 µM acute).
- Cumulative days were read from the paper's Fig. 1a / Extended Data Fig. 1 by the literature check.
- **b** Target cells retained (ConfidenceOT-UOT solid, ConfidenceOT-BOT dashed) for every adjacent pair; diamonds = naive → late.
  - PC9: 0.93-1.00 between adjacent stages; naive → T1.2 0.69, naive → P1.2 0.83.
  - Naive cells retained: 0.06-0.09, in both naive → T1.2 and naive → P1.2 (summary table).
  - Kuramochi: two low-retention steps, 5 → 10 µM (0.46) and 80 → 160 µM (0.44).
- **c** Authors' continuum states (G1 cells) per Kuramochi stage.
  - The two low-retention steps coincide with the S1/S2 → S2/S3/S4 and S3/S4 → S5 transitions.
  - T40 cells did not match the authors' G1 barcodes.
- **d** State-consistent mass at the transitions, per method.
  - 10 → 20 µM: S3 → S3, BOT 0.43 vs ConfidenceOT 0.68-0.69; S4 → S4, 0.23 vs 0.37.
  - 80 → 160 µM: S4 → S5, 0.70 vs 0.85-0.86.
- **e** Kuramochi naive → acute persisters (P) vs adapted lines (A), two replicate pools (GSE247688).
  - Target retained: P 0.82-0.92; A10 0.32-0.42; A320 0.06-0.50.
  - Naive retained: P 0.12-0.42; A 0.01-0.08.
- **f** Hallmark GSEA, rejected vs retained (all 50), both pools:
  - naive cells without a persister counterpart: E2F / G2M / MYC up (NES 2.5-2.9), IFN-α / γ down (−2.1 to −3.4); so the naive cells matched to persisters are non-cycling and interferon-high;
  - persisters without a naive counterpart: IFN, TNFα, hypoxia up;
  - adapted 10 µM cells without a naive counterpart: EMT up (NES 3.4 / 3.5), IFN and TNFα up.
- **g** Genes (Wilcoxon z): MKI67 / TOP2A; ISG15; VIM / FN1 / TGFBI / COL1A1 in the adapted cells.

### Source data
`results/cancer_pilots_20261201/analysis/`:
- summary.tsv
- author_labels.tsv, label_flows.tsv
- gsea_hallmark.tsv, de_*.tsv.gz
- programmes.tsv

### Interpretation
- Resistance develops through many small transcriptional steps. Adjacent stages almost always keep counterparts, while naive → late comparisons lose most of them.
- The two discontinuities in Kuramochi fall at the authors' state transitions. Across them, ConfidenceOT keeps the correspondence state-consistent where BOT/UOT mix states.
- At matched dose, acute persisters still resemble a subset of naive cells (non-cycling, interferon-high), whereas adapted lines have no naive counterpart and carry EMT / inflammatory programmes. This is replicated in both pools.
- This history dependence is a population-level transcriptional result. It is not evidence of genetic resistance or of which cell became which.

### Validation
- Published viability curves (adapted lines more resistant) and the authors' state annotation. The annotation is RNA-derived and not independent; neither was re-analysed here.

### Limitations
- Different experiments: inDrop escalation vs 10x acute / adapted, not combined.
- One RNA sample per escalation stage.
- Cumulative days read from the figure.
- In A375 / PC9 the few cells rejected between adjacent stages are the shallowest (depth AUROC ≈ 0-0.1).
- Kuramochi naive → T320 rejection leans towards deeper cells (AUROC 0.92).

---

## Figure F | Watermelon PC9 + osimertinib: cycling persisters lack a day-7 counterpart

### Caption
- **a** PC9 osimertinib 300 nM, days 0 / 3 / 7 / 14, two treated replicates.
  - Day 14 was FACS-sorted by H2B-mCherry dilution: high = few divisions, low = many divisions (cycling persisters).
  - Expressed lineage barcodes.
- **b** Retained shares per transition and replicate.
  - Day 0 → 3: naive cells almost entirely rejected (0.000-0.004).
  - Day 3 → 7: replicate-dependent (target 0.66 vs 0.17).
  - Day 7 → 14: target 0.69-0.80.
- **c** Day-14 cells retained by gate.
  - ConfidenceOT: mCherry-high 0.89-0.96, med 0.66-0.85, low 0.44-0.52, in both replicates.
  - BOT / UOT keep all cells by construction.
- **d** Share of transported mass reaching each gate. ConfidenceOT sends 0.08-0.18 to the low gate vs 0.21-0.28 for BOT / UOT. The horizontal mark is the high + med cell share.
- **e** Hallmark GSEA (all 50). Day-14 cells without a day-7 counterpart: E2F, MYC and G2M up (NES 2.0-2.8), both replicates.
- **f** Barcodes: median mass on own sisters / chance ≤ 1 for every method. Rejection is unrelated to clone expansion (AUROC 0.47-0.53).

### Source data
`results/cancer_pilots_20261201/analysis/`:
- d14_gates.tsv
- summary.tsv
- clones.tsv
- gsea_hallmark.tsv

### Interpretation
- Cycling persisters are a state that emerges between day 7 and day 14. ConfidenceOT leaves about half of them without a day-7 counterpart, while keeping nearly all non-cycling persisters.
- This is validated by a label measured by FACS and never used in fitting.
- No method recovers lineage relationships from RNA.

### Limitations
- The day-14 libraries are gate-sorted, so composition reflects sorting, not population frequency.
- The day 3 → 7 result is not reproducible between replicates.
- The near-total day 0 → 3 rejection says the drug shift is large, not that cells died.

---

## Not selected

- **CLL ibrutinib (GSE111014):** CLL cells called by light-chain restriction (dominant chain 0.96-1.00 per patient).
  - Retention is inconsistent across patients: CLL6 d0→30 1.00 vs CLL8 d0→30 0.19; late intervals 0.09-0.25.
  - No reproducible programme: GSEA NES mostly |NES| < 2.
  - Reported as negative.

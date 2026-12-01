# ConfidenceOT biological applications: status review and selection (2026-11-30)

Stage 1 of the application task. Compiled from existing outputs only; no OT was rerun. Figures are built in
`report_20261130_apps/` from the tables listed in each figure's `sources.md`.

## OT configuration (all applications)

- **Solver:** ConfidenceOT = entropic **unbalanced OT** (UOT; KL-relaxed marginals) plus a per-cell keep / reject gate,
  method M4-E (M4-R saved, not used: it cycles in most fits). It is not balanced OT. Example `run.json`
  (Cook E1): `transported_mass` 0.745, `rejection_cost_mode` null_calibrated, `calibration_null` within_side_split,
  `within_side_acceptance_minimum` 0.99, rejection budget cap 0.95 per side.
- **Representation ("best preprocessing"):** `ranknm256-midrank|none|scale|cos|pca50`, the Splatter N = 5,000 L5
  best and the report's main configuration. Chosen on simulation only, never on these data.
- **Comparison arm:** `logcpm|none|noscale|sqeuc|pca30` (logCPM + PCA). Run for every application except Cook (local
  pilot, best preprocessing only) and the Kang pilot controls (best preprocessing only).

## 1. Status of every data set

| Data set | Prepared | OT completed | Biological evaluation | Reliability notes |
|---|---|---|---|---|
| Kang PBMC IFN-β | 9 units (pooled + 8 donors) | yes, 18 rows (1164877-82) | yes (scoring 1164902) | best: 8/9 calibration-valid (pooled flagged); logCPM 2/9 |
| Kang pilot controls | 3 local units, 3,000 cells/side | yes (local) | yes (`truth.tsv`) | constructed one-sided controls: B cells removed from stim, FCGR3A+ removed from ctrl |
| sciPlex2 | 28 units | yes, 56 rows | yes | best 18/28 valid |
| Schiebinger | 14 units | yes, 28 rows | yes, incl. WOT signatures (1176050) | 10/14 valid; WOT cell sets do not match the pertpy subset |
| Pancreas | 3 units | yes, 6 rows | yes | 3/3 valid; stage is the only reference |
| LARRY in vitro | 4 units, 10,000 cells/side | yes (TACC 2026-11-13, 16-config grid) | yes (`03_score.py`) | best: 2/4 valid (LSK d2->d4, LK d2->d6 flagged) |
| LARRY in vivo | 3 units | yes, 6 rows | yes | 3/3 valid; 93-96% source rejected; LK d2->d9 shares no clone |
| C. elegans | 11 units | yes, 22 rows | yes | 7/11 valid; `<100` bin mostly germline |
| Zebrafish heart | 9 units | yes, 18 rows (1176238) | yes (1176276) | best 8/9 valid (morphine -> IWR-1 3 dpi flagged); logCPM 4/9 |
| Cook A549 EMT | 8 local units | yes (local, best only) | partial (gates, EMT programme) | calibration not read; almost no rejection |
| SPLINTR AML | 16 units | yes, 32 rows (1176237) | yes (1176276) | best 12/16 valid; baseline sheet cells only 64% in GEX (1-read droplets excluded) |
| PDX LTL331 | 7 adjacent pairs | yes (v3 grid + L5 best + logCPM) | yes (report Figure 3, fate GSEA) | no truth; 3 pairs flagged; rejected-vs-retained GSEA withdrawn (reads depth) |

## 2. Application comparison

| Data set | Biological question | Time points / conditions | Source -> Target | Main OT finding (best, M4-E) | Ground truth / validation | Strengths | Limitations | Figure feasibility |
|---|---|---|---|---|---|---|---|---|
| Kang PBMC | Cell-type-specific IFN-β response | ctrl vs IFN-β 6 h, 8 donors | ctrl -> stim per donor | identity kept (same-type mass 0.67-0.84 vs 0.21-0.42 expected); rejection low (donor median 0.042), highest in CD14+ monocytes (0.097) | donor, condition (independent); constructed one-sided controls (removed type rejected 0.51-0.54 vs 0.05-0.11 rest, AUROC 0.81-0.86) | all populations on both sides: natural negative control; plus known-truth removal controls | cell types from RNA; one time point | high |
| sciPlex2 | Dose response of 4 drugs | 7 doses per drug | vehicle -> dose | rejection rises with dose (Nutlin rho 0.86, Dex ~0) | dose, cells per dose (independent) | cleanest independent reference | no cell types; cell-level truth absent; 10/28 flagged | high (already in report Figure 5) |
| LARRY in vitro | Fate commitment of haematopoietic progenitors | day 2 -> day 4 / day 6; LSK and LK | day 2 -> later day | fate: Neu vs Mono AUROC 0.67-0.78, TV below shuffled null in 4/4; exact clone: mass on sisters below uniform (0.50-0.76) | DNA clone barcodes (independent) | independent clonal truth; positive and negative result | 2/4 units flagged; cell types from RNA | high |
| Zebrafish heart | Regeneration: emergence and origin of injury fibroblasts | Ctrl, 3, 7, 30 dpi; morphine, IWR-1 | earlier -> later time; treatment contrasts | identity kept (0.59-0.72 vs 0.09-0.15); injury fibroblasts rejected as targets at Ctrl -> 3 dpi (col11a1a 1.00, col12a1a 0.75); nppc incoming mass from endocardium 0.85 / 0.82 | published origin (Hu 2022 via moslin: col12a1a epicardial 77%, nppc endocardial 87%); within-heart scar trees | genuine time series with emerging states and a published origin reference | col12a1a comparison depends on the origin set (see below); trees within heart only | high |
| Schiebinger | Reprogramming bottleneck | D0-D16 + iPSC, 2i / serum | adjacent days | serum D16 -> iPSC keeps the high-pluripotency quarter | WOT signatures (from RNA) | rich time course | no independent truth; 2i reversed | medium |
| Pancreas | Endocrine differentiation | E12.5-E15.5 | adjacent stages | Fev+ -> alpha / beta in direction only | stage | well-known lineage | weak; no emergence signal | low |
| C. elegans | Embryonic lineage | 12 time bins | adjacent bins | lineage-compatible mass 10-30x expected | lineage names (inferred from RNA) | strong effect | names not independent; germline in early bin | medium |
| Cook EMT | TGF-β EMT and reversal | 0 h-7 d, withdrawal | adjacent times | almost nothing rejected; EMT score rises | time | simple | little to test | low |
| LARRY in vivo | In vivo fate | day 2 -> 9 / 16 | day 2 -> later | 93-96% rejected; no clone signal | clone barcodes | independent truth | not evaluable | negative only |
| SPLINTR | Clonal response to chemotherapy | baseline -> vehicle / day 2 / day 5-7 | baseline library -> mouse | 73-93% rejected, independent of clone recovery | expressed barcodes | independent truth | not evaluable | negative only |
| PDX LTL331 | PRAD -> NEPC transdifferentiation | 8 time points | adjacent weeks | retained links follow published state order (intermediate -> intermediate 0.93; ASCL1+ -> ASCL1- 0.70) | published state order (no truth) | genuine time series, clinical relevance | no independent truth; one sample per time | already report Figure 3 |

## 3. Selection

**Selected: Kang (Figure A), LARRY in vitro (Figure B), zebrafish heart regeneration (Figure C).**

They answer three different questions about what an OT coupling and its rejection mean:

1. **Kang:** perturbation without population change. Does the coupling keep cell identity, and where does
   ConfidenceOT withhold matches when every population is present on both sides? Constructed one-sided controls on the
   same data give a known-truth test of rejection.
2. **LARRY in vitro:** a time series with independent clonal truth. Does the day-2 coupling carry fate
   information, and does it identify the actual relatives? The positive fate-level result and the negative
   exact-clone result are both shown.
3. **Zebrafish:** a regeneration time series with emerging states and a published origin reference. Which states lack a
   counterpart, and where does the retained coupling place the origins of injury fibroblasts? The nppc agreement and
   the definition-dependent col12a1a comparison are both shown.

Together:
- perturbation, fate and regeneration;
- references that are condition / constructed truth, DNA barcodes, and published lineage tracing;
- a gradient from a negative control (Kang, little rejection) to emergence (zebrafish, injury states rejected).

**Not selected:**
- **sciPlex2:** strong, but it is already the main application of report Figure 5, and it has no cell-type
  correspondence to show.
- **PDX:** already report Figure 3, without independent truth.
- **Schiebinger, pancreas, C. elegans and Cook:** weaker or RNA-derived references.
- **LARRY in vivo and SPLINTR:** negative and not evaluable. They are kept as negative findings in the comparison
  table, not as a figure.

## 4. Zebrafish col12a1a: what is and is not settled

- **Published number.** moslin (Lange 2024, Fig. 4c, verified on PMC11492637): "77% of col12a1a fibroblasts are of
  epicardial origin", "87% of nppc fibroblasts originate from endocardial cell types". These are percentages of mass
  transferred to the transient fibroblasts from their ground-truth origins.
- **Not verified.** Which source clusters count as the col12a1a origin, which time pairs and which hearts.
  - The Methods could not be read verbatim: the Springer page and PDF need a login, and PMC returned only a model
    summary.
  - The summary lists the col12a1a origin set as epicardium (A, V) plus Fibroblasts (const.), (cfd), (cxcl12a) and
    (proliferating), and the nppc set as endocardium (A, V) plus Fibroblasts (spock3).
- **Our quantity.** The share of the incoming retained mass of col12a1a target cells that comes from each source type.
  - Retained x retained block, M4-E, untreated hearts.
  - Denominator: all transported mass arriving at the **retained** col12a1a target cells.
  - At Ctrl -> 3 dpi 75% of col12a1a target cells are rejected, so the share describes the retained quarter only.
- **Result under the two definitions** (best preprocessing):

  | Definition | col12a1a, Ctrl -> 3 dpi | col12a1a, 3 -> 7 dpi | nppc, Ctrl -> 3 dpi | nppc, 3 -> 7 dpi |
  |---|---|---|---|---|
  | Epicardium (or endocardium) clusters only | 0.06 | 0.14 | 0.85 | 0.81 |
  | moslin-reported set (unverified) | 0.93 | 0.41 | 0.85 | 0.82 |

- **Conclusion.** nppc agrees under both definitions. col12a1a agrees only if the constitutive fibroblasts count as
  epicardium-derived, which is unverified. The comparison is reported as unresolved.
- **Neither is ancestry.** moslin fits with lineage (alpha > 0) and growth priors. Our coupling uses RNA only and
  rejects cells.

## 5. What making the figures changed (2026-11-30, after rendering)

Earlier summaries overstated three readings. The figures and captions use the corrected readings below.

- **Kang, rejection vs IFN response.** Across the 8 cell types the association is weak (Spearman 0.31).
  - Monocytes have both the largest IFN shift and the most rejection.
  - DC have a large shift and are not rejected; megakaryocytes are rejected with a small shift.
  - The earlier phrase "rejection marks the cell types with the largest IFN response" is withdrawn.
  - Kang's strongest rejection evidence is the constructed one-sided control (Figure A e).
- **Kang, coupling.** CD8 T cells (diagonal 0.22) and megakaryocytes (0.31) send most of their retained mass to CD4 T
  cells.
- **LARRY in vitro, exact relatives.**
  - The mass on sisters is below uniform in every unit.
  - Top-10 sister hits are about 3x chance in the two LK units, but cover under 2% of cells.
  - In both LK units, day-2 cells with sisters are rejected more than cells without.
- **Zebrafish, rejection.**
  - Endocardium is rejected heavily as a Source at Ctrl -> 3 and 3 -> 7 dpi (0.51-0.74), and so are 3-dpi macrophages and
    neutrophils (0.87 / 0.77). This was not in the earlier summary.
  - Types that shrink are rejected as Sources: col11a1a 0.76 at 3 -> 7 dpi; col12a1a 0.92 and proliferating
    fibroblasts 1.00 at 7 -> 30 dpi.
- **Zebrafish, origins.** The origin comparison rests on few cells at Ctrl -> 3 dpi: 19 retained col12a1a and 3 retained
  nppc target cells. The 3 -> 7 dpi pair (267 / 143 cells) is the interpretable one.

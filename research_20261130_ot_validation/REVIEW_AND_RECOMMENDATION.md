# Critical review of the independent report, and consolidated recommendation (main session, 2026-11-30)

Inputs:
- `REPORT.md`, `METHODS_VALIDATION_TABLE.md`, `DATASET_CANDIDATES.md` and `derived/` (written by the independent
  research subagent; read-only work, no OT rerun);
- the three application figures in `report_20261130_apps/`.

## 1. What I checked myself

| Subagent claim | Check | Result |
|---|---|---|
| LARRY "sister mass below uniform" holds only for the median | Recomputed from `results/larry_20261112/score_tacc_20261113/per_cell.tsv.gz` (M4-E, best) | **Confirmed.** Median 0.50-0.76, mean 1.02-3.06, 31-42% of cells above uniform. Figure B caption corrected. |
| Kang: 1-NN same-type 0.88 vs coupling retained block 0.77 (pilot) | `derived/kang_gate_baselines.tsv` and `gate_vs_baselines.py` | **Numbers confirmed, comparison not like-for-like.** The kNN uses a generic log1p / HVG2000 / PCA50 / cosine space; the OT uses `ranknm256-midrank` rank encoding. It still shows that identity preservation needs no OT. Figure A caption updated. |
| Zebrafish rejects 48% of control cells at Ctrl -> 3 dpi | `gates.tsv`, label ALL, source | **Confirmed** (0.48). |
| moslin origin sets read verbatim from its Methods | Separate fetch of the Europe PMC full-text XML (PMC11492637) | **Not reproduced.** The zebrafish sections came back only as a model summary. The sets stay "reported, not verified verbatim" in Figure C. The 77% / 87% / persistence 0.79 numbers were confirmed earlier. |
| Literature table | Mostly fetched and summarised pages (`METHODS_VALIDATION_TABLE.md`, column V) | Treated as leads, except rows checked against primary text earlier (moslin, PRESCIENT). |

## 2. Where I disagree with or qualify the report

- **"The couplings do not beat a plain nearest neighbour."** This is a valid warning, but the test confounds
  representation with method. A fair test runs kNN on the OT's own coordinates; `joint_pca_coordinates.csv.gz` is saved
  per row on TACC. Until then the defensible statement is weaker: our readouts (same-type mass, fate AUROC) are also
  reached by simple expression similarity, so they do not on their own show that OT adds anything.
- **"Real data give no evidence that rejection is accurate."** Too strong.
  - The Kang removal controls do show detection: AUROC 0.81-0.86; the removed type is rejected 0.51-0.54 vs
    0.05-0.11 for other cells.
  - Detection is incomplete (F1 0.42-0.47). About half of the cells with no counterpart are still matched, to the
    nearest type.
  - Gate vs gate-free comparison: kNN does better on one control and worse on the other, and gate-free UOT was not
    scored. The superiority question is open, not answered negatively.
- **Gate and retained reliability.** In the Kang controls the retained block's same-type mass rises 0.69 -> 0.77,
  while a random gate of the same size leaves 0.69. This is the only real-data hint that the gate selects better-matched
  cells. As the report says, rejected rows are diffuse by construction, so part of the gain is built in.
  - Missing: the same-budget comparison with gate-free UOT's own mass ranking.
- **Depth.** I agree this is the main confounder. Depth AUROC is far from 0.5 in 5 of 8 data sets, in both directions
  (LARRY pilot 0.13-0.30, SPLINTR source 0.75). Any biological reading of rejected cells needs a depth-stratified check.

## 3. Consolidated scientific position

- **Established:**
  - With known truth (simulation), rejection detects missing counterparts: Case 2 F1 0.94-0.98 at L1-L4, 0.68 at L5.
  - On real data with a constructed missing population, the gate ranks the missing cells well (AUROC 0.81-0.86) but
    rejects only about half of them.
  - The couplings preserve cell identity and carry fate-level clonal information (LARRY AUROC 0.67-0.78) at the level
    of published methods.
  - The application readouts (identity, fate, origin) are not shown to exceed simple expression matching.
- **Consistent but not established:**
  - Real-data rejection patterns: dose (sciPlex2), emergence and disappearance of injury fibroblasts (zebrafish),
    myeloid concentration (Kang).
  - These co-vary with depth, sample size, condition-as-batch and calibration flags, so they are not yet evidence that
    "no credible counterpart" holds biologically.
- **Negative, and kept:**
  - LARRY in vivo and SPLINTR: no clonal signal.
  - LARRY exact relatives: the typical cell puts less mass on its relatives than uniform; a minority concentrates mass.
  - Kang: rejection is not a readout of IFN response strength.

## 4. Recommendation

1. **Do not add a new data set now.** The gap is missing baselines and real-data null controls on data we already
   have, not missing biology. Watermelon (GSE150949) is a reasonable later candidate. It is verified only at the
   GEO / PubMed level, and the Stage 2 data-set search should be redone with open web search.
2. **First, analyses from existing outputs (no OT, low cost).** Each is reported as a post hoc section, beside the
   frozen readouts.
   - (a) kNN baselines on the OT's own joint coordinates for Kang, LARRY, zebrafish and SPLINTR; the coordinates need
     to be downloaded from TACC.
   - (b) Rejection by depth stratum from the per-cell gate tables.
   - (c) Every readout with and without calibration-flagged units.
   - (d) Mean and median clone mass with top-k vs kNN for LARRY and SPLINTR.
3. **Then a small set of controls** (one TACC OT batch, your decision; nothing is submitted without your go):
   - (a) A same-condition split null on real data (Kang control split by donor halves; two hearts of one time point),
     to measure real-data false rejection, which has never been measured.
   - (b) Replicated removal controls (3-4 types x 8 donors x both directions).
   - (c) Gate-free UOT on the same cost, scored beside the gate, a same-budget UOT mass ranking and a random gate.
   - (d) Equal-n subsampling of the sciPlex2 targets.
4. **Figures.** Keep Figures A-C. Their captions now state the weak null (Kang), the skewed sister mass (LARRY) and the
   unverified origin set (zebrafish). If the controls in 3 are run, Figure A panel e is the natural place for the
   replicated removal controls and the gate-free comparison.

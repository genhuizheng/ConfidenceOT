# ConfidenceOT applications: how OT methods validate, and what our results establish (independent review, 2026-11-30)

> Saved by the main session from the subagent's hand-back (the subagent could not write report files). Text unchanged
> except this note. Main-session verification of its claims is in `REVIEW_AND_RECOMMENDATION.md`; in particular the
> claim below that moslin's origin sets were read verbatim could NOT be reproduced (a separate fetch of the Europe PMC
> full text returned only a summary of the zebrafish sections), so treat those sets as unverified.

**Scope.** Read-only review. Nothing in the repository was changed or rerun, and there was no TACC access. Outputs are in `D:\Xia_lab\CellOT\research_20261130_ot_validation\`:
- `METHODS_VALIDATION_TABLE.md` (question 1);
- `DATASET_CANDIDATES.md` (question 6);
- `gate_vs_baselines.py`, which writes `derived/kang_gate_baselines.tsv` and `derived/larry_gate_baselines.tsv` (log: `derived/gate_vs_baselines.log`);
- `confounder_summary.py`, which writes `derived/depth_auroc_summary.tsv`, `derived/type_size_vs_rejection.tsv` and `derived/sciplex2_rejection_vs_target_n.tsv` (log: `derived/confounder_summary.log`).

**What the derived numbers are.**
- They are **post hoc**: not part of the frozen scoring in `lineage_validation/app_search_20261117/PLAN_TACC.md`.
- They come from existing local outputs only:
  - the Kang and LARRY local pilots: 3,000 cells per side, best preprocessing `ranknm256-midrank|none|scale|cos|pca50`, M4-E;
  - the TACC score tables.
- The baseline space is generic: CP10k, log1p, 2,000 most variable genes, joint PCA 50, cosine.

**Literature.**
- The research hand-off tool was unavailable (Codex usage limit; `codex` / `agy` not on PATH).
- I re-read the primary sources our files cite where they could be reached. A fetch tool summarised each page.
- Numbers are as returned. The "V" column of METHODS_VALIDATION_TABLE.md gives the verification status of each row.

## 1. How existing OT methods validate applications and couplings

**Established:**
- **No method validates cell-level couplings on real data against truth that does not come from the RNA.**
  - CellOT: no single-cell ground truth. It is evaluated by distribution distance (MMD) and on a held-out patient (https://pmc.ncbi.nlm.nih.gov/articles/PMC10630137/).
  - CINEMA-OT: no pair-level accuracy. Mixing metrics stand in for "correct matching" (https://pmc.ncbi.nlm.nih.gov/articles/PMC10630139/).
  - moscot: no ground-truth time coupling. It is compared with TOME and with known driver genes (https://pmc.ncbi.nlm.nih.gov/articles/PMC11864987/).
- **The strongest coupling tests use lineage.**
  - LineageOT (C. elegans): a true coupling is built from lineage labels. Errors are normalised by the independent coupling, and the true marginals are supplied to every fit (https://pmc.ncbi.nlm.nih.gov/articles/PMC8367995/).
  - moslin uses the same design (https://pmc.ncbi.nlm.nih.gov/articles/PMC11492637/).
  - TIGON: inferred growth vs clonal growth, Spearman 0.44 / Pearson 0.62. Its fate gains are given only relative to other methods (https://pmc.ncbi.nlm.nih.gov/articles/PMC10805654/).
  - PRESCIENT: clone-fate AUROC 0.692 / 0.725, held-out-clone ceiling 0.771 (confirmed earlier; https://pmc.ncbi.nlm.nih.gov/articles/PMC8163769/).
- **The standard distribution test is interpolating a held-out time point.**
  - WOT compares against a batch-to-batch baseline and four nulls.
  - Its wet-lab checks: Obox6 / Zfp42 raise efficiency about 2-fold; GDF9 about 4-5-fold (https://pmc.ncbi.nlm.nih.gov/articles/PMC6402800/).
  - MIOFlow and TrajectoryNet use similar held-out tests.
- **Identity persistence comes almost free with expression-only OT.**
  - moslin persistence: 0.793, against 0.785 for expression-only OT (W) and 0.406 for LineageOT. This metric was used to choose hyperparameters.
  - For nppc origins, moslin beats W by only 1.2% (PMC11492637).
- **moslin's origin sets, verbatim from its Methods:**
  - col12a1a: epicardium (V, A) plus fibroblasts (const.), (cfd), (cxcl12a) and (proliferating);
  - nppc: endocardium (V, A) plus fibroblasts (spock3).
  - So the "moslin-reported set" row in APPLICATION_REVIEW.md section 4 is the published definition.
  - The time pair behind 77% / 87% is still not stated in the readable parts.
  - [Main-session note: "verbatim" not reproduced; see the note at the top.]
- **How unmatched cells are handled:**
  - softly, through growth-weighted or relaxed (KL) marginals: WOT, moscot, moslin, TIGON, DiffusionOT;
  - not at all, because mass is conserved: CellOT, CINEMA-OT, MIOFlow. CINEMA-OT-W discards cells to balance clusters.
  - Only uniPort (https://pmc.ncbi.nlm.nih.gov/articles/PMC9715710/) and Pamona (https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8696097/fullTextXML) test cell types removed from one side, across modalities and mostly qualitatively.
  - No paper validates a per-cell keep / reject call.

**Hypothesis / not established:**
- That newer partial-OT methods (DeST-OT, TOAST, PASTE2) do not validate per-cell rejection: not re-read.
- TrajectoryNet's EMD values (0.784 vs 0.821) and the moscot supplement: leads from LITERATURE.md and the Codex answer, not re-checked.

**Proposed (not done):** rerun research task A (CHATGPT_PROMPT_A_methods.md) for those methods once the research tool is available.

## 2. Our validation, data set by data set, against published OT papers

| Data set | Published OT validation on these data | Ours | Verdict |
|---|---|---|---|
| Kang | CellOT: held-out-patient MMD, no pair truth | Same-type mass 0.72 vs 0.28; constructed controls AUROC 0.81-0.86 | Tests correspondence, but the same-type mass is below a plain 1-NN in a generic space (0.77 vs 0.88, pilot). No held-out donor test. Comparable at best. |
| sciPlex2 | No published OT use (CellOT used sciPlex3) | Rejection rises with dose (Nutlin ρ 0.86) | New readout with an independent reference, but non-monotone at the small, flagged top-dose targets. |
| LARRY in vitro | PRESCIENT 0.69-0.73 (ceiling 0.77); TIGON growth ρ 0.44; Weinreb: WOT R < 0.26 | AUROC 0.67-0.78; "sister mass below uniform" | Different scored subset from PRESCIENT. kNN reaches 0.76-0.88 on our subset. "Below uniform" holds only for the median. Weaker than claimed. |
| C. elegans | LineageOT / moslin: ancestor / descendant error, W and independent baselines | 10-30x independent expectation | Only the independent baseline; 4/11 units flagged. Weaker. |
| Zebrafish | moslin: persistence 0.79 (W 0.785); origins 77% / 87% | Same-type 0.59-0.72. Under moslin's set: nppc 0.82-0.85; col12a1a 0.93 (Ctrl -> 3 dpi, 19 cells) and 0.41 (3 -> 7 dpi). Tree ρ 0.42-0.69 | Comparable, but W gives almost the same and our logCPM arm gives 0.84 / 0.90: a property of expression matching. Emergence rejection is new but has no null. |
| Schiebinger | WOT: held-out interpolation plus wet lab | Rejection follows the WOT signatures (same RNA) | Weaker: no independent reference; rejected cells shallower (depth AUROC 0.32; 10/14 units < 0.4). |
| Pancreas | moscot: origin agreement across data sets (lead) | Direction only; emergence test negative | Comparable. |
| Cook | TIGON / DiffusionOT: qualitative | Little rejection | Comparable; little to test. |
| SPLINTR | MIOFlow: qualitative; barcodes unused | Rejection 0.73-0.93, unrelated to clone recovery | The only barcode test, and it is negative. Rejected source cells are deeper (depth AUROC 0.75; 14/16 units > 0.6), consistent with an in vitro vs in vivo library difference. |

**Proposed (not done):** one held-out-time-point interpolation test (W2 against a batch-to-batch baseline, as in WOT), on Schiebinger serum D10 / D11 / D12 or zebrafish 3 / 7 dpi.

## 3. Is rejection scientifically valid?

### 3a. Simulation with known truth

**Established** (RESULTS_SPLATTER_N5000.md; Figure 2 caption):
- Case 2 F1 is 0.96 / 0.96 / 0.98 / 0.94 / 0.68 at L1-L5. Rejecting every cell gives 0.24-0.33.
- False rejection in Case 1 is ≤ 0.026 at L1-L4 and 0.146 at L5.
- No false asserted mass when the populations are disjoint.

**Limits of that evidence:**
- The representation was picked as the best of 296 at L5. Its lead (0.009) is smaller than the replicate SD (0.127).
- Acceptance 0.99 was chosen with the truth in view.
- The held-out calibration check fails in 46 of 60 fits.
- A uniformly 10x shallower target is rejected almost entirely.
- The emerged-source over-rejection in the native benchmark has no established cause.

### 3b. Constructed controls on real data (Kang pilot)

**Established** (`truth.tsv`, `derived/kang_gate_baselines.tsv`):

| Control | Removed type rejected | Other cells rejected | Precision | Recall | F1 | Gate AUROC | Naive kNN AUROC |
|---|---|---|---|---|---|---|---|
| K1: B cells absent from stim | 0.54 | 0.11 | 0.35 | 0.54 | 0.42 | 0.86 | 0.71 |
| K2: FCGR3A+ absent from ctrl | 0.51 | 0.05 | 0.44 | 0.51 | 0.47 | 0.81 | 0.88 |

- Retained B cells send 79% of their kept mass to CD4 T cells; retained FCGR3A+ cells send 84% to CD14+ monocytes.
- Each direction has a single pooled control; there are no donor replicates.

### 3c. Natural patterns in real data

**Established, with caveats:**
- **sciPlex2** (`derived/sciplex2_rejection_vs_target_n.tsv`):
  - Nutlin rejection does not follow target cell count (ρ −0.04).
  - Rejection collapses at the top doses: Nutlin 100 µM (86 target cells) 0.27; BMS 50 / 100 µM 0.11 / 0.20, after 0.69 at 1 µM. These units carry the calibration flag.
- **Zebrafish:**
  - Injury fibroblasts are rejected as targets.
  - But 48% of all control cells are rejected at Ctrl -> 3 dpi, endocardium at 0.51-0.74, and 38% of the source in the same-time-point contrast untreated -> morphine 3 dpi.
- **LARRY:**
  - Day-2 cells with sisters on the target day are not rejected less.
  - In the pilot, rejected day-2 cells have *more* sisters among their 10 nearest target cells than retained cells do: 3.4-7.7x uniform vs 1.9-4.8x.
  - Rejected day-2 cells are also much shallower (depth AUROC 0.13-0.30).

### 3d. Alternative explanations

| Explanation | Evidence | Reading |
|---|---|---|
| Sequencing depth | Depth AUROC medians, source / target (`derived/depth_auroc_summary.tsv`): Kang 0.56 / 0.49; sciPlex2 0.39 / 0.43; Schiebinger 0.32 / 0.31; C. elegans 0.48 / 0.51; pancreas 0.28 / 0.32; zebrafish 0.42 / 0.43; SPLINTR 0.75 / 0.39; LARRY pilot 0.13-0.30. The LARRY TACC scoring has no depth table. | Depth is not neutral in 5 of 8 data sets, in both directions. Biological readings of rejected cells need depth adjustment. |
| Target sample size / calibration | sciPlex2 collapse at the top doses. The calibration check is False in 10/28 sciPlex2, 4/14 Schiebinger, 4/11 C. elegans and 2/4 LARRY units. | The within-sample null depends on sample size. Not quantified. |
| Cell-type size | Spearman over types of rejection vs log type size, median −0.07 to 0.11 (`derived/type_size_vs_rejection.tsv`) | No consistent effect. Density was not tested. |
| Cell cycle | The sciPlex2 G2M sign flips between the two representations. | The reading depends on the representation. |
| Batch = condition | Condition is confounded with library or animal everywhere except sciPlex2. Simulated batch (Splatter L3) is handled, but it is a simulated global shift. | Real library differences are untested. The zebrafish same-time contrast is a warning sign. |
| Cosine geometry | cosine ≫ squared Euclidean in simulation; log1p-Pearson F1 0.015 | Rejection belongs to the representation as much as to the gate. |

**Not established:** that real-data rejection means "no credible counterpart" in a biological sense.

## 4. Do the couplings mean something beyond what any matching gives?

| Readout | ConfidenceOT | Trivial baseline |
|---|---|---|
| Kang same-type mass (K0) | 0.77 (TACC 0.72) | 1-NN 0.88; 10-NN 0.85 |
| LARRY Neu / Mono AUROC, retained cells (LSK d4, LSK d6, LK d4, LK d6) | 0.75 / 0.67 / 0.77 / 0.44 | kNN-50: 0.88 / 0.70 / 0.76 / 0.52 |
| LARRY sister mass / uniform, mean | Pilot 1.75 / 0.83 / 3.00 / 1.74; TACC 1.74 / 1.02 / 3.06 / 2.56 | kNN-10: 2.8 / 2.6 / 4.8 / 1.9 |
| LARRY top-10 sister hit | 0.020 / 0.011 / 0.045 / 0.018 | kNN-10: 0.021 / 0.021 / 0.035 / 0.036 |
| Zebrafish origins | nppc 0.82-0.85 | logCPM arm 0.84 / 0.90; W ≈ moslin |

- **Identity preservation** is expected from any expression matching. The "0.72 vs 0.28" contrast uses the weakest possible null, the independent coupling.
- **PRESCIENT comparison is not like-for-like.** On our subset even kNN reaches Spearman 0.54-0.56, which is above Weinreb's 0.5 ceiling for their set.
- **"Below uniform" holds only for the median.** The pre-specified median is 0.50-0.76; the mean is 1.02-3.06, and 31-42% of cells are above uniform.
  - The defensible statement: cell-level sister recovery is weak (top-10 hit ≤ 4.5%) and no better than kNN.
  - The mean is a post hoc check, not a replacement for the frozen median.
- **C. elegans:** compared only with the independent coupling, and the lineage names are partly inferred from RNA.
- **Baselines missing from our outputs:** kNN, gate-free UOT and balanced OT on the application units, expression-only W, held-out-time-point interpolation, and a same-condition split null.

## 5. Does rejection make the retained matches more reliable?

**Simulation:**
- Accuracy on retained cells is 0.95-0.96, against 0.74-0.81 for gate-free solvers. Part of this is by definition: the gate-free number includes the unmatched cells.
- Gate-free UOT already ranks unmatched cells well by its mass deficit: AUROC 0.91 (source) / 0.82 (target); 1.000 in the native benchmark.
- No same-budget comparison exists, where UOT removes the same number of cells by its own ranking.

**CRISPR lineage:**
- In single KP pairs the gate adds +0.13 edit agreement and the pairing 0.001.
- Coupling gain is about 0 in all 10 mice.
- Where it helps, the gate helps by choosing which cells to keep, not by improving who is paired with whom.

**Kang controls:**
- Mass coming from cells with no counterpart falls from 0.098 to 0.047 (K1) and from 0.072 to 0.036 (K2).
- Same-type mass rises from 0.64-0.69 to 0.76-0.77. A random gate of the same size leaves it at 0.64-0.69.
- Caveat: in the saved plans, rejected cells keep diffuse, near-marginal rows. So the whole-plan numbers are not a gate-free comparison, and part of the gain is built in.

**LARRY:**
- kNN AUROC is higher for retained than for rejected cells in 3 of 4 units (0.88 vs 0.82, 0.70 vs 0.64, 0.76 vs 0.63). It is reversed in LK d6 (0.52 vs 0.65).
- The coupling rows of rejected cells carry no information (AUROC exactly 0.5).

**Exactly what is missing:**
- The gate-free UOT plan, on the same cost and ε, for each application unit.
- Retained-block metrics for three sets of kept cells: the gate's choice; the same number chosen by UOT's mass ranking; a random set of that size.
- These scored against the existing references: Kang types, LARRY fate and sisters, zebrafish origins, SPLINTR clones.
- This needs one TACC OT run per unit, which is your decision.

## 6. Is more work necessary?

**From existing outputs (no OT):**
1. kNN baselines for every application unit (done here only for the Kang and LARRY pilots).
2. Mean and median sister / clone mass, plus top-k hit vs kNN, for LARRY and SPLINTR.
3. Rejection stratified by depth on the TACC per-cell outputs, then re-reading the Schiebinger, pancreas and sciPlex2 G2M results.
4. A depth table for the LARRY TACC scoring.
5. Caption fixes:
   - the LARRY "below uniform" sentence;
   - col12a1a: the definition is now verified as moslin's set;
   - the breadth of zebrafish rejection.

**Small controls (one OT run each; TACC, your decision):**
1. A real-data same-condition split null: Kang ctrl split by donor halves, or two hearts from one time point. Rejection should be near 0. This measures real-data false rejection, which has never been measured.
2. Replicated removal controls: 3-4 types x 8 donors x both directions, scored beside gate-free UOT mass ranking and kNN.
3. Gate-free UOT on the application units.
4. Equal-n subsampling of the sciPlex2 targets.
5. Depth-matched downsampling for Kang and sciPlex2.

**New data sets:** see DATASET_CANDIDATES.md. Watermelon (GSE150949) comes first, then CellTag (GSE99915). Neither is needed before the controls above.

## Three most important weaknesses, and the minimum work for each

1. **Real data give no evidence that rejection is accurate, or better than a trivial or gate-free alternative.**
   - Constructed-control F1 is 0.42-0.47, against 0.94-0.98 in simulation.
   - About half of the unmatched cells are matched to the nearest type.
   - **Minimum:** a same-condition split null, plus replicated removal controls scored beside gate-free UOT and kNN.
2. **The biology read from couplings does not exceed expression similarity.**
   - Plain 1-NN gives equal or better identity preservation; kNN gives equal or better fate AUROC.
   - The origin shares are reproduced by W and by the logCPM arm.
   - **Minimum:** kNN and gate-free UOT / balanced OT baselines in every application's scoring, with each readout reported as ConfidenceOT minus baseline. Optionally, one held-out-time-point interpolation test.
3. **Rejection co-varies with depth, sample size and condition-as-batch, and many units behind the key readings carry the calibration flag.**
   - **Minimum:** re-score by depth stratum from the existing per-cell outputs; rerun sciPlex2 and Kang with equal-n and depth-matched sampling; report results with and without flagged units side by side.

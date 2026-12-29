# Figure 2 (final): fits, methods and metrics, for review

Draft, 2026-12-17. Nothing here changes a fit; it records what each method fitted and how each metric is computed from
it. Items marked **[check]** are decisions for the user.

## 1. Data and units

- Splatter, paired simulation:
  - 5 groups (Group1-Group5) and 10,000 genes;
  - 5,000 cells per side from L0 to L5;
  - 3 simulations (replicates) per level;
  - generator `realdata_benchmark/splatter_n5000/20_generate_n5000.R`.
- Group labels:
  - The same Splatter run generates both sides, so `Group k` on the source and `Group k` on the target are the same
    population.
  - The ground-truth correspondence is therefore the identity on the group IDs. No relabelling is needed.
  - L4 perturbs Group1 on the target only; it is still Group1's counterpart.
- Cases, each a separate simulated unit with its own seed:

  | Case | Source groups | Target groups | Unmatched |
  |---|---|---|---|
  | Case 1, all shared | G1-G5 | G1-G5 | none |
  | Case 2, source lost | G1-G5 | G1-G4 | source G5 |
  | Case 2, target emerged | G1-G4 | G1-G5 | target G5 |
  | Case 3, none shared | G1-G2 | G3-G5 | every cell, both sides |

- Technical levels (cumulative):
  - L0: none.
  - L1: target depth × 0.5.
  - L2: + dropout on both sides.
  - L3: + batch effect.
  - L4: + Group1 perturbed on the target (10% of genes).
  - L5: + target proportions 40/25/15/12/8%.
  - L6: L5 + one side keeps 75, 50 or 25% of its cells, giving 6 arms (source keeps / target keeps).
- Fits per method: 12 conditions × 4 cases × 3 simulations = 144.

## 2. Methods and how each was fitted

All fits are the stored benchmark fits. The refits (section 4) reproduce them with the same code, inputs and seed, and
are checked against the stored metrics.

### Controlled cost (same representation and cost for every method)

- Representation C1 = `ranknm256-midrank | none | scale | cos | pca50`:
  - rank-256 midrank encoding, all genes, scaled, PCA 50, L2-normalised coordinates;
  - cost = squared Euclidean / median pair cost (`otdb_common.coordinates`, `cost_matrix`);
  - seed 20260925 + unit index.
- Marginals: a_i = 1/n and b_j = 1/m (each side sums to 1).

| Method | Solver | Settings | Gate |
|---|---|---|---|
| Exact BOT | `ot.emd` | ε = 0, numItermax 1e7 | none |
| BOT (entropic) | `ot.sinkhorn`, log domain | ε 0.1, 20,000 iterations, stopThr 1e-9 | none |
| UOT (entropic) | KL-UOT, log domain (`confidenceot._cpu_uot`, every cell open) | ε 0.1, λ 1, 100,000 iterations, tol 1e-4 | none |
| ConfidenceOT-UOT (main) | ConfidenceOT, UOT backbone | M4-E; within-side split null (10 nulls on 2,000-cell subsamples); acceptance 0.99; rejection-budget caps 0.95; ε 0.1, λ 1; rejection cost c calibrated per unit | binary, both sides |
| ConfidenceOT-BOT | ConfidenceOT, balanced backbone | as above, `backbone="balanced"` | binary, both sides |

- ConfidenceOT's coupling:
  - Pairs where both cells are retained are priced at the cell-to-cell cost.
  - Every pair with a rejected cell is priced at the constant rejection cost c (`np.where(gate, cost, c)` in
    `_cpu_uot.py` / `_cpu_balanced.py`).
  - That second part is the rejection channel, not cell-to-cell transport.

### Native pipelines (authors' preprocessing and settings, `run_external.py`)

| Method | Preprocessing | Settings | Input marginals → common scale |
|---|---|---|---|
| moscot balanced | log CP10k, PCA 50, `SinkhornProblem` | ε 1e-3, τ_a = τ_b = 1, scale_cost mean | uniform 1/n, 1/m (moscot default, normalised to 1): already common |
| moscot temporal | log CP10k, `TemporalProblem` (no proliferation key) | ε 1e-3, τ 1, scale_cost mean | uniform 1/n, 1/m: already common |
| moscot unbalanced | log CP10k, PCA 50, `SinkhornProblem` | ε 1e-2, τ_a = τ_b = 0.95 | uniform 1/n, 1/m: already common (plan total 0.17-0.73, never above 1) |
| CINEMA-OT tutorial | package `cinemaot_unweighted` | thres 0.5, smoothness 1e-5, eps 1e-3, dim 20 | `setr = 1/n`, `setc = 1/m`: already common. Its stopping tolerance is 1e-3 absolute per row/column, larger than one cell's marginal (2e-4) |
| CINEMA-OT default | as tutorial | thres 0.15, smoothness 1e-4 | as tutorial |
| WOT | paper downsampling to 15,000 UMI, log CP10k, HVG (seurat, min_disp 1), local PCA 30 | ε 0.05, λ1 1, λ2 50, growth_iters 3 | map = R / J with row target G_i (learned growth, initial 1 per cell): about 1 unit per source cell. Fixed conversion to the common scale: **π / n** (n = source cells) **[check]** |

- CINEMA-OT fallback:
  - When the package returns NaN, the same objective is solved in POT's log-domain ε-scaling.
  - Marginals 1/n and 1/m; iteration cap 100, POT default.
- Not in Figure 2:
  - CINEMA-OTW: per-cell weights only, no coupling.
  - CellOT, OT-CFM, SB-CFM: maps, no coupling.

## 3. Metrics (unified, user 2026-12-18; ConfidenceOT effective F1 restored the same day)

The L0-L6 benchmark has two primary metrics and no others:
- Rejection F1 at the cell level.
- Correct-group Mass Recovery (CMR) at the mass level.

Precision, recall, FRR, false asserted mass and the like stay in the TSVs as diagnostics only.

There is one implementation, `ot_depth_benchmark_20261117/unified_metrics.py`. It is used by:
- the Figure 2 tables (`unified_eval_l0l6.py`);
- the gate-diagnosis fits (`gate_diagnosis_20261218/unified_rescore.py`);
- the frozen W_full + min rerun (`gate_diagnosis_20261218/wfull_min_rerun.py`).

### Metric 1: Rejection F1

- Initial marginals: a_i = 1/n and b_j = 1/m for every method.
- ConfidenceOT M4-E / M4-R: effective rejection, which is the primary readout.
  - The effective coupling is π^eff_ij = δ_i η_j π_ij, with δ (source) and η (target) the final binary retention
    gates (`retained`, the same as `~rejected`, after the budget step).
  - Both sides keep at least one cell: each cell's label is its own native gate.
  - Either side keeps no cell: π^eff = 0, so there is no effective match, and every cell on both sides is effectively
    rejected.
  - One rule for every case. It never reads the truth or the case type.
  - The native-gate F1 (each side's gate alone) is kept as a diagnostic column (`f1_native`, `tp_native`, ...).
  - No mass thresholding.
- Methods without a native gate:
  - r_i = (Σ_j π_ij) / a_i on the source and r_j = (Σ_i π_ij) / b_j on the target.
  - A cell is rejected when r < 0.5.
  - One cutoff for every method, level and side; never tuned. No effective rule.
- Positives are the cells that should be rejected (ground-truth unmatched):
  - F1 = 2TP / (2TP + FP + FN);
  - undefined (NaN) on a side with no positive, never set to 0 or 1;
  - TP = 0 with positives present gives F1 = 0 by the formula.

### Metric 2: Correct-group Mass Recovery

- S = ground-truth shared groups. In this simulation, the groups present on both sides are exactly the groups with
  should_reject = False; the code asserts this.
- For each g in S:
  - A_g = Σ_{i in g} a_i and B_g = Σ_{j in g} b_j;
  - m*_g = min(A_g, B_g);
  - m_g = Σ_{i in g, j in g} π_ij.
- CMR = Σ_{g in S} min(m_g, m*_g) / Σ_{g in S} m*_g.
- The denominator is the should-retain mass from the marginals and the truth. It is never the transported mass.
- Cross-group mass and mass of lost or emerged groups are not credited.
- Each group is capped separately, so UOT excess in one group cannot make up for another.
- Mass is continuous; there is no 0.5 cutoff.
- ConfidenceOT: π is restricted to the retained × retained block, which excludes the rejection channel. Its coupling is
  on the 1/n scale (total ≤ 1). Rejected cells still carry rejection-channel mass (r ≈ 0.74 in a checked unit), which
  is why the block restriction matters.
- Undefined (NaN) when S is empty or Σ m*_g = 0.

### Readouts per case

| Case | Rejection F1 | CMR |
|---|---|---|
| Case 1, all shared | N/A | primary |
| Case 2, source lost | source side | primary |
| Case 2, target emerged | target side | primary |
| Case 3, disjoint | source and target sides | N/A |

### Per method

| Method | Rejection decision | π for m_g |
|---|---|---|
| ConfidenceOT-UOT / -BOT (S1, C1) | Effective gate, per cell; native gate as diagnostic. Refit job 1246645, `gates.tsv.gz`. | Retained × retained block (`group_mass.tsv`, support = block). |
| UOT (entropic), moscot unbalanced | r < 0.5, per cell. Refit job 1246630, `cell_mass.tsv.gz`. | Whole coupling (`TRANSITIONS_n5000.tsv`; splatter_ext `transitions.tsv`). |
| Exact BOT, BOT (entropic) | r < 0.5, settled by the stored max_i \|r_i − 1\| (≤ 1.7e-7): no cell has r < 0.5, so this is measured, not assumed. | Whole coupling (`TRANSITIONS_n5000.tsv`). |
| moscot balanced / temporal, CINEMA-OT ×2, WOT, Partial OT | r < 0.5. No coupling or per-cell mass was stored, so per-cell masses are refitted: job 1249715 (`cell_mass_natives_20261218`, 864 fits, checked against the stored metrics; section 4). | Whole coupling. WOT uses map / n, the existing common-scale conversion **[check]**. Partial OT is not in the Figure 2 method set. |

Outputs:
- Per replicate first, then mean / s.d. over the 3 replicates.
- Location: `results/ot_depth_benchmark_20261117/unified_metrics_20261218/`.
- `UNIFIED_per_fit.tsv`: TP / FP / FN / TN, CMR numerator and denominator, status.
- `UNIFIED_groups.tsv`: per group A_g, B_g, m*_g, m_g and the credited mass.
- `UNIFIED_summary.tsv`: primary readouts.
- `UNIFIED_checks.tsv`.

## 4. What is stored, and what is recomputed

| Quantity | Status |
|---|---|
| ConfidenceOT per-cell gates and retained-block group mass, both backbones (S1, C1) | Refit job 1246645 done, 144/144. It is not bitwise equal to the stored S1 fits: largest rejected-fraction difference 0.0068; primary F1 differs in 8 of 288 fits, by at most 0.0017. The refit gates are used. |
| Per-cell masses, UOT and moscot unbalanced | Refit job 1246630 done, 288/288. Matches the stored metrics (largest difference 1e-16). |
| Group × group mass, internal plans and native methods | Stored. |
| Per-cell masses, partial OT, moscot balanced / temporal, CINEMA-OT ×2, WOT | Never stored. Refit job 1249715 done, 864/864 (`cell_mass_natives_20261218`; benchmark code and seeds, read-only). Against the stored fits: moscot balanced / temporal and WOT ≤ 5e-13; CINEMA-OT ×2 ≤ 5e-5; Partial OT ≤ 4e-4 (30 of 144 fits above 1e-5, likely ties in the exact LP). CINEMA-OT tutorial rows rerun by `cinemaot_fallback_cap_20261217` are checked against that rerun. |

## 5. Fits not used (both metrics), reported as "not converged", never as 0

- Rule: the solver reported non-convergence (moscot flag), or the plan failed its own marginal check (COMPARE_ALL flag
  "marginals not met"). **[check]**
- Excluded fits:
  - moscot balanced: 21;
  - moscot temporal: 23;
  - CINEMA-OT tutorial: 35, of which 32 are fallbacks at the iteration cap with plan mass about 1e-7 (marginal error
    1.0), 2 are package plans summing to 2,975 and 3,020, and 1 is above the balanced ceiling;
  - CINEMA-OT default: 1.
- Internal UOT and ConfidenceOT have no stored convergence status. The iteration cap counts as a result (earlier user
  rule).

## 6. Figure 2 layout

- a: design.
- b, c: F1, source lost (source side) and target emerged (target side).
- d, e, f: Correct-group Mass Recovery for all shared, source lost and target emerged.
- g: cell level, L5 simulation 1, both directions:
  - stored S1 gates and UMAP of the C1 coordinates;
  - the same units as before, chosen by the median-F1 rule.
- x axis: L0-L5 and L6. L6 averages its 6 arms within each simulation **[check]**. Mean ± s.d. over 3 simulations,
  categorical, with no connecting lines.
- Supplementary:
  - every one of the 12 conditions for both metrics;
  - Case 3 F1 for both sides, with Recovery N/A;
  - C1-C4 sensitivity of the ConfidenceOT-UOT gate F1.


## 7. Consistency check against the earlier implementations (2026-12-18)

Source: `UNIFIED_checks.tsv`, plus the gate-diagnosis tables `unified_gate_vs_effective.tsv` and
`unified_gate_arms_with_min.tsv`.

| Check | Result |
|---|---|
| Restored effective F1 vs the earlier effective-readout code (`f1_by_scenario_n5000.py`, `decision_analysis.outcome` f1_eff / rec_*_eff), same gates | Identical: 288 / 288 ConfidenceOT S1 F1 values per backbone; 144 Case 2 and 72 Case 3 gate-diagnosis fits (difference ≤ 2e-16). The old rule flipped a side when the *other* side retained nothing; the new rule flips both sides. These are the same, because the empty side is already all rejected. |
| Effective F1 on the refit gates vs the stored `F1_BY_SCENARIO_per_fit.tsv` (S1 gates) | 8 of 288 primary values differ, by at most 0.0017. This is refit-vs-S1 gate noise; see section 4. |
| Effective vs native F1 (diagnostic) | Differ in 31 of 288 ConfidenceOT S1 F1 values per backbone. Case 3 target: 26 fits where the source rejects all (effective 1, native 0). Target emerged: 5 L6 source-keeps fits (effective 0.145-0.148, native 0). |
| Production `run_local_benchmark.score()` F1 vs unified native F1 | Same rule; equal to 2e-16 (and on one TACC grid unit, M4-E and M4-R). |
| `decision_diag.group_mass_cmr` / `mass_recovery.py` vs unified CMR | Same definition; equal to 6e-16, and on the TACC unit (0.560062). |
| A_g from cell counts vs the independent coupling a ⊗ b | Equal to 4e-16. |
| Cutoff label: stored u = clip(1 − r, 0, 1) > 0.5 vs r < 0.5 | Identical on all 288 UOT / moscot unbalanced fits. |
| `score_cutoff.py` primary f1 columns (effective rule applied to UOT / moscot unbalanced) vs r < 0.5 | UOT identical. moscot unbalanced Case 3 target differs in 27 fits (by 0.006-0.037). The plain r < 0.5 F1 (`f1_raw`) is the one used, per the rule that methods without a gate keep the cutoff. |

Consequences:
- With the effective rule, ConfidenceOT's Case 3 F1 is 1 on both sides wherever either side is wholly rejected.
- CMR is unchanged. An empty effective coupling gives CMR = 0 in Case 1 and Case 2.

### Main table (2026-12-19)

- Location: `unified_metrics_20261218/MAIN_table.tsv` (per fit: `MAIN_per_fit.tsv`), written by `unified_main_table.py`.
- It holds the two primary metrics only:
  - every Figure 2 method;
  - the frozen ConfidenceOT-UOT W_full + min configuration (job 1249708, M4-E, C1 and base);
  - ConfidenceOT S1 fits, kept as a reference.
- Every baseline F1 is now measured. With r < 0.5, the balanced natives (moscot balanced / temporal, CINEMA-OT ×2)
  reject nothing, so their F1 is 0 where positives exist. WOT and Partial OT reject some cells.

## 8. Unified effective coupling (user 2026-12-21; replaces the mass readouts of section 3 for Figure 2)

Every method is scored on pi_eff = diag(delta) pi diag(eta), the same cells its Rejection F1 calls retained: ConfidenceOT's native binary gates (stored retained x retained block); every other method r >= 0.5 on the common scale. No renormalisation, no Post-OT.

Primary: Case 1 false rejection rate (pooled over both sides); Rejection F1 for Case 2 (lost: source; emerged: target) and Case 3 (both sides), unchanged; Matching accuracy = sum pi_eff 1(g_i = g_j) / sum pi_eff for Case 1 and Case 2, without capacity clipping, N/A when the effective mass is 0, with the number of defined replicates reported. Supplementary: Mass-F1 / precision / recall on pi_eff, effective transported mass, retained cell fraction, rejection precision / recall, the unmasked-coupling mass metrics, convergence flags.

Gate-free plans with >= 1 cell r < 0.5 were not stored, so 449 rows are refitted with the Phase 2 inputs (PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md section 18). The CMR and Mass-F1 results and their figures are kept.

## 9. Final figure set (user 2026-12-23; frozen: Figure 2 and Supplementary Figures 1-3, no further figures)

Scripts:
- `figure2_splatter/fig2_set_20261223.py`: Figure 2, Supplementary Figure 2, and Supplementary Figure 3 with `--aligned`.
- `figure2_splatter/supp3_aligned.py`.
- `ot_depth_benchmark_20261117/config_selection_20261219/fig_supp1_screening.py`: Supplementary Figure 1.

Output goes to `figure2_splatter/out_set_20261223/`, with every plotted value in `source_data/`. All earlier Figure 2 outputs are kept.

**Figure 2.** Original ConfidenceOT parameters (ε = 0.1, λ = 1); Phase 2, N = 5000, replicates 101-103.
- **a.** Design.
- **b-f.** Case 1 FRR (pooled over both sides), Case 2a lost Rejection F1 (source), Case 2b emerged Rejection F1 (target), Case 3 Rejection F1 (source, then target).
  - Settings: L0-L5 and L6 source keeps 0.75 / 0.5 / 0.25.
  - Bars: mean ± s.d. over the three replicates. Flagged replicates are kept and hatched.
  - Methods: ConfidenceOT-UOT / -BOT and the external benchmark. No partial OT.
- **g.** Representative cells, L5 replicate 101, Case 2a and Case 2b.
  - Unit rule, fixed in `p2_cell_level.py` before plotting: the ConfidenceOT-UOT replicate whose Case 2 F1 is the median of the three, in each direction.
  - One UMAP per unit (`cell_level_v2`, min_dist 2 / spread 4, display only). It is computed on the selected-configuration coordinates and shared by every method and both sides. All cells are shown, with the same point size, transparency and axis range everywhere; rejected cells are drawn on top.
  - Colour: blue retained, red rejected. In the ground-truth column, blue means should be retained and red means should be rejected.
  - ConfidenceOT shows its effective M4-E gates.
  - Layout (user 2026-12-29): one block per case, i.e. one OT problem. The case name appears once, on the left, vertically centred, and a bracket joins it to that block's Source and Target rows. A light grey rule and a gap separate the two cases. The column titles and the colour key are drawn once for both blocks. The key states both meanings: in the ground-truth column, should be retained / should be rejected; in the method columns, the method's own decision. Panels a-f, the UMAP coordinates, the cells and the F1 / FRR values are unchanged. Output: `figure2_splatter/out_set_20261229c/`.
  - Each map carries the side's Rejection F1 (the side with ground-truth positives) or FRR (the side without). The script checks that its labels reproduce the benchmark's F1 / FRR of the same fit.

**Caption note for g (required).** For WOT, moscot and CINEMA-OT, which have no native binary rejection, the rejection shown is inferred from the benchmark's fixed mass cutoff (individual cell mass r < 0.5 on the common scale). It is not a label output by the tool.

**Supplementary Figure 1.** Internal preprocessing screening: 296 configurations × 144 units = 42,624 fits on selection replicates rep1-3, original parameters. Values are read from the frozen selection tables; nothing is rerun or reselected.
- **a-c.** Rejection F1 heatmaps: Case 2a lost (source), Case 2b emerged (target), and Case 3 (mean of the source and target sides, the rule's Q).
  - Every configuration appears as a row, in the order of the rule's P (Case 2 F1).
  - The selected ranknm512-expected|none|scale|cos|pca50 is marked; it ranks 2nd by P. The rank-1 configuration left the funnel at step 3a (Case 1 FRR).
- **d.** The 50 Pareto-front configurations and the production baseline, with P, Q, R and the funnel step at which each left. The selected configuration is shown in red.

**Supplementary Figure 2: mass-based population matching accuracy, capacity-adjusted.** This is the existing Mass precision, renamed; the formula is unchanged.
- Formula:
  - Matching accuracy = TP_m / M_eval;
  - TP_m = Σ_{g shared} min(M_gg, A_g, B_g), with the frozen group-capacity capping;
  - M_eval = the mass of the coupling scored.
- Coupling scored: ConfidenceOT uses its retained × retained effective block; methods without native rejection use their original full coupling with no mask.
- No renormalisation. M_eval = 0 is reported as N/A.
- Panels: Case 1, 2a, 2b on all 12 settings; dots show the replicates.

**Caption and Methods note for Supplementary Figure 2 (required).**
- It measures how much of the transported mass lies between matching populations, within each population's capacity.
- It is not a single-cell classification accuracy, and it is not the uncapped Matching accuracy of section 8.
- Read it with coverage. The full table keeps CMR / Mass recall, Mass-F1 and transported mass; those are not drawn.

**Supplementary Figure 3: sensitivity to OT parameters.**
- Four arms, all with the same preprocessing, gate, M4-E and calibration procedure:

  | Arm | ε | λ | Tolerance |
  |---|---|---|---|
  | ConfidenceOT-BOT default | 0.1 | — | 1e-4 |
  | ConfidenceOT-UOT default | 0.1 | 1 | 1e-4 |
  | ConfidenceOT-BOT moscot-aligned | 1e-3 · mean(C) | — | 1e-3 |
  | ConfidenceOT-UOT moscot-aligned | 1e-2 · mean(C) | 0.19 · mean(C) | 1e-3 |

- Panels: a-e are the Figure 2 b-f quantities; f-h are Matching accuracy; all 12 settings.
- The aligned arms come from `p2_aligned.py` (GPU, float32).
- The per-row reader reproduces the Phase 2 values exactly on the 288 default rows before it reads the aligned rows.
- Improvements and losses are both reported. The supplementary result does not change the main figure's default configuration.

## 10. Simulation: Methods text (user 2026-12-28: every step beyond Splatter's own simulation is stated)

**Generator.**
- `realdata_benchmark/splatter_n5000/20_generate_n5000.R` runs `--param-set splatter_default --pairing paired`. The Splatter version is recorded in each `generation.json`.
- Splatter `splatSimulate(method = "groups")` is called with the package defaults, except for the benchmark factors listed below.
- 5,000 cells per side (`batchCells = c(N, N)`): source = batch 1 of one call, target = batch 2 of a second call. Each call has 10,000 genes and 5 groups.

**Benchmark factors.** Each is absent before its level and cumulative afterwards.

| Level | Factor added |
|---|---|
| L1 | target library size × 0.5 (`lib.loc`) |
| L2 | dropout on both sides (`dropout.type = "experiment"`, default `dropout.mid` / `dropout.shape`) |
| L3 | batch effect (default `batch.facLoc` / `batch.facScale`) |
| L4 | target-side perturbation of Group1 (custom, below) |
| L5 | target group proportions 0.40 / 0.25 / 0.15 / 0.12 / 0.08 (`group.prob`; source equal) |
| L6 | L5 with one side keeping 0.75 / 0.5 / 0.25 of its cells (below) |

**Custom steps inside the simulation (not native Splatter functions; all of them change the simulated counts).**
1. **Group1 perturbation, L4 onwards.**
   - Splatter's `splatSimulate` has group DE (applied to a group in every batch) and batch effects (applied to every group in a batch). It has no group-specific effect confined to one batch.
   - The perturbation draws per-gene factors from Splatter's own group-DE distribution:
     - probability 2 × 0.5 × `de.prob` per gene;
     - log factor ± N(`de.facLoc`, `de.facScale`);
     - down-regulated with probability `de.downProb`;
     - expected squared log shift 0.5 · D.
   - The factors multiply the latent cell means (`BaseCellMeans`) of target Group1 cells. This is done through a `trace()` hook at the entry of `splatSimBCVMeans`, so BCV, counts and dropout follow from the perturbed means.
   - Perturbed cells keep their Group1 label (shared population).
2. **Batch factors at levels without batch (paired mode).**
   - Splatter draws its batch factors at the default scale in every level, so every level consumes the same random numbers.
   - At L0-L2 (no batch), a `trace()` hook at the entry of `splatSimBatchCellMeans` sets the drawn factors to 1 before they are applied. This is equivalent to no batch effect, while keeping the random stream paired.
3. **Count sampler (paired mode).**
   - Splatter's final draws are replaced by our own sampler over Splatter's `BaseCellMeans`, with Splatter's model and parameters:
     - BCV = (`bcv.common` + 1/√mean) · √(`bcv.df` / χ²);
     - CellMeans ~ Gamma(1/BCV², mean · BCV²);
     - counts ~ Poisson(CellMeans);
     - dropout keep ~ Bernoulli(1 − logistic(log CellMeans; `dropout.mid`, `dropout.shape`)).
   - Draws use the inverse CDF of common uniforms fixed per replicate and call, so the levels of one replicate differ only by their own factors.
   - This sampler is a reimplementation. Each generation writes `sampler_check.csv`, which compares it per gene with Splatter's own counts from the same call (mean, zero fraction).

**Condition building.** `21_build_conditions_n5000.py` calls the frozen `benchmark/20_build_conditions.py` with `--theta 1.0 --depth-mechanism splatter`.
- No post-generation thinning: the target depth comes from Splatter's `lib.loc`.
- Counts are written to h5ad as generated (integer raw counts). There is no normalisation, gene or cell filtering, QC or rounding.
- Cases remove whole groups only:
  - Case 2a lost: Group5 removed from the target;
  - Case 2b emerged: Group5 removed from the source;
  - Case 3: Group1-2 source only, Group3-5 target only.
- The truth (`should_reject`) comes from the simulator's group labels.
- L6 (`l6_cellnumber_20261216/build_l6.py`):
  - the reduced side is a subset of the L5 cells, stratified by population and nested across 0.75 / 0.5 / 0.25;
  - the other side is the L5 file copied byte for byte;
  - the truth is the L5 truth restricted to the kept cells.

**Method-side input processing (part of each method, applied by the method, not to the shared data).**
- ConfidenceOT: the selected preprocessing; no cell QC (`cell_qc.applied = False`); the per-side cell cap of 10,000 is not reached at 5,000.
- WOT: the authors' pipeline, which downsamples cells with more than 15,000 UMI to 15,000 without replacement (`run_external.py`; the count is recorded as `n_downsampled`), then CP10k, log1p and Seurat HVG.
- moscot and CINEMA-OT: the authors' normalisation, HVG and PCA.

**Verification (2026-12-28, read only on TACC; `audit_sim.py`, tables in `results/.../audit_sim_20261228/`).**
- **h5ad files.** All 288 Phase 2 source / target h5ad files (144 units × 2 sides) were checked:
  - CSR, every value integer and ≥ 0, 10,000 genes, labelled "raw counts";
  - no layers, obsm or raw slot;
  - n_obs equals the truth table in every file.
- **Cell counts follow the design.** 5,000 per side, with whole groups removed by case:
  - Case 2a target 3,980-4,044;
  - Case 2b source 3,972-3,988;
  - Case 3 source 1,964-1,988 and target 2,999-3,013 (L5 target 1,671-1,759);
  - L6 = the L5 counts × 0.75 / 0.5 / 0.25.
- **Mean library size** is about 60,600 UMI per source cell (Splatter default `lib.loc` 11).
- **Paired sampler vs Splatter's own draw of the same call** (`sampler_check.csv`, 36 generation sides, 10,000 genes each):
  - per-gene mean correlation 0.99997-0.99999;
  - total-mean ratio 0.9994-1.0004;
  - mean zero fraction 0.6090 vs 0.6090;
  - median per-gene relative mean difference 1.7-4.5%, and median per-gene zero-fraction difference 0.004-0.009.

  These two are independent realisations of the same model, so per-gene differences of this size are expected from sampling alone; no null was computed.
- **WOT downsampling.** The authors' 15,000-UMI downsampling changes WOT's input in all 144 units: 2,155-10,000 cells per unit (median 7,604), because the simulated libraries are larger than 15,000 UMI. It applies only to WOT's input, as in the WOT paper.

## 11. Supplementary Figure 3: results and geometry provenance (2026-12-28)

**Fits.** All 288 aligned rows DONE (144 units × BOT / UOT, N = 5000, replicates 101-103), all inner and outer converged.
- 284 rows: job 1263814 (GPU env, geometry rebuilt there).
- 4 rows (L4 rep101 emerged, L6 S50 rep103 emerged; BOT and UOT): job 1284993, on the frozen Phase 2 coordinates. Their `aligned.json` records `geometry = frozen Phase 2 coordinates`, and their original stop is kept as `ERROR_geometry_check_20261224`.
- `calibration_m4e_inference_valid`: aligned BOT 122 / 144, aligned UOT 143 / 144 (default 106 / 144 and 104 / 144). Flagged fits are kept and drawn.
- Figure: `figure2_splatter/out_set_20261228/SupplementaryFigure3_parameter_sensitivity/`; per-fit and summary tables in `out_set_20261228/source_data/`.

**Geometry check (GPU-env rebuild vs frozen Phase 2, 26 units, job 1284991; `p2_geom.py`).**

| Quantity | G vs P difference |
|---|---|
| Weighted coordinates before MNN (XE / YE) | rel. 3e-5 - 3.7e-4 |
| MNN anchors | Jaccard 0.92 - 1.0 |
| MNN shift | rel. 0.2 - 5 % |
| Correction applied | rel. 0 - 3.1 % (0 where the gate is closed) |
| Corrected target Yf | rel. 7e-5 - 2.8 % |
| Full cost matrix | rel. Frobenius 7e-7 - 3.4e-3, max abs ≤ 0.026, nearest-neighbour agreement 0.94 - 1.0 |
| MNN gate decision | identical in all units |

Small coordinate differences (package versions) change a few MNN anchors, and the MNN shift amplifies them. The 2 stopped units have the largest cost differences (3.4e-3, 3.0e-3).

**Controlled comparison (job 1284993; `p2_geom_fitcompare.py`).** The design:
- 3 units, chosen in advance as the largest full-cost differences among the 24 anchor-differing units: L1 rep103 emerged, L6 S25 rep101 emerged, L2 rep102 all_shared.
- × BOT / UOT, with the same aligned parameters, device and environment. Only the coordinates differ (frozen P vs GPU-env G).
- ε and λ are tied to mean(C) of the geometry used, so they move with it (|Δε| ≤ 3e-6).

| Readout | Max difference over 6 fits |
|---|---|
| M4-E gate flips per side | ≤ 3 cells (of 1,250 - 5,000) |
| Rejection F1 | 0.0014 |
| FRR | 7.5e-4 |
| Matching accuracy | 5.0e-4 |
| Rejection cost c | 4.2e-4 |
| Convergence, `calibration_m4e_inference_valid` | identical |

The rebuilt geometry has no material effect on the gate or the metrics, so the 284 GPU-env rows are used as they are. The table is in `results/.../aligned_20261228/GEOMETRY_FIT_COMPARE.tsv`.

**Results (means over replicates; default → aligned).** Gains and losses are both reported; the main configuration and parameters are unchanged.
- Case 1 FRR falls in both backbones. UOT at L5: 0.189 → 0.099. BOT at L5: 0.292 → 0.241. At L6 T0.25 the BOT FRR rises (0.167 → 0.209).
- Case 2a (lost, source F1) falls:
  - BOT: L0 0.986 → 0.849, L5 0.890 → 0.764;
  - UOT: L0 0.985 → 0.954, L5 0.957 → 0.905.
- Case 2b (emerged, target F1):
  - UOT rises from L1 on: L5 0.389 → 0.495; L6 0.47 - 0.56.
  - BOT is mixed: L0 0.980 → 0.822, L1 0.892 → 0.739, L5 0.360 → 0.432, L6 S25 0.321 → 0.150.
- Case 3 (disjoint):
  - Source F1 stays ≥ 0.98 from L1 on.
  - Target F1 collapses for aligned BOT: 0.03 - 0.71 (default 1.00). This is the mechanism of section 19d of the PLAN: at small ε the plan concentrates near nearest neighbours while c barely changes.
  - Aligned UOT stays ≥ 0.96 from L1 on.
- Matching accuracy rises for both backbones from L1 on, to about 0.99 vs 0.92 - 0.97. It falls where whole sides are small: L6 S25 / T25 in Case 2, aligned BOT 0.77 - 0.86, UOT 0.82 - 0.85.

## 12. Figure 1: method figure, rebuilt from the frozen configuration (user 2026-12-29)

Code: `figure1_method/fig1_method.py`. Iterations are in `figure1_method/out_V1` to `out_V4`; the final figure (= V4) is in `out_final/Figure1/`. Each output has PDF, SVG and PNG, one file per panel, and source data for panel d.

Nothing was rerun. No OT, no preprocessing selection, and no metric change.

**Old-configuration leftovers found and corrected.** Every algorithm fact was read from the code of the frozen configuration, listed in the script's docstring.

| Item | Old Figure 1 (2026-12-02) | Frozen configuration (code) |
|---|---|---|
| Encoding | top 256 genes, value 1 - rank/256 | `rank_encode(K = 512, 'expected')`: top 512, value 1 - r/512, ties get the expected slot value |
| Representation | 2,000 genes, scaled, PCA 50 | W_full: side weights 1/(2 n_S), 1/(2 n_T) for gene selection, centring, scaling and PCA 50; unit rows |
| Correction | `mnncovlocal` (calibration v3) | symmetric min MNN gate (ref, dis = min over both orientations; open iff ref > dis and obs > dis); open: local shift of the target; closed: unchanged |
| Calibration | "keeps 99% of a within-sample split null" | random halves of each side (≤ 2,000 cells; 5 calibration + 5 validation nulls per side); smallest c with acceptance ≥ 0.99 on both halves; M4-R validation on held-out nulls |
| Panel d unit | v3 grid L2 rep2 (old configuration) | the Figure 2g unit (L5 rep101, Case 2a), chosen by the rule fixed before plotting: the ConfidenceOT-UOT replicate with the median Case 2 F1 |

**Panel d checks.**
- The per-cell labels reproduce the frozen EFF values: source Rejection F1 0.971, target FRR 0.291.
- The group-mass table sums to the frozen M_eff, 0.424. The full solver coupling is 0.729; the retained × retained block is the output.
- Group 5 (lost) has no retained source cell, so its row is shown as empty.
- The acceptance curve in c-II is a schematic. The real calibration curve is not stored in the Phase 2 rows, so its shape is not data; only its direction and the selection rule are.

**Iterations (each one rendered and inspected as a whole figure).**

| Version | Problems found | Changes |
|---|---|---|
| V1 | Science correct. Panel d clipped; overlapping labels in a, b and c-III; empty boxes in module I; ConfidenceOT title in red (red means rejected); c* note clipped | — |
| V2 | Clarity pass. Panel d still clipped at the bottom; module III label collision; heatmap labels crowded; c-II axis label cramped | Direct state labels; correspondence arrows; one key for b (ribbon = mass, blue ring = retained, red = rejected); icons in module I; c* note inside the axes; method titles in ink |
| V3 | At final size, nothing clipped. "state 4" over the state 2 cloud; heatmap "target group" collides with the subtitle; formulas below 5.5 pt | Panel d enlarged; module III spacing; heatmap moved |
| V4 (final) | No overlaps, nothing clipped, all text ≥ 5.5 pt | State layout; formulas at 5.5 pt; heatmap subtitle merged into the axis label; × and ≥ characters |

**Caption.** Figure 1 | ConfidenceOT jointly estimates a transport correspondence and explicit cell-level rejection.

**a**, Why rejection is needed (schematic, ground truth). Two samples share states 1 and 2, which have a correspondence. State 3 exists only in the source and state 4 only in the target. Neither has a counterpart, so both should be rejected (red regions).

**b**, The same samples under three transport models (schematic).
- Balanced OT fixes both marginals, so every cell sends and receives all its mass, and the unmatched states are forced together (dashed ribbon).
- Unbalanced OT relaxes the marginals with KL penalties. It can move less mass where matches are poor, but it does not declare any cell unmatched.
- ConfidenceOT adds binary cell gates to UOT. It outputs a retained × retained coupling (blue rings) and rejected cells on both sides (red).
- Ribbon width shows transported mass.

**c**, How ConfidenceOT works (schematic of the frozen benchmark configuration).
- **I.** Counts are rank-encoded per cell: the top 512 genes get value 1 - r/512, and ties get the expected value over random tie-breaking. They are then embedded with both sides weighted equally (W_full: 2,000 genes, scaled, PCA 50, unit length). An MNN correction gate, which acts on the representation and not on cells, either shifts target cells locally (open) or leaves them unchanged (closed). The cost is the squared distance between unit vectors divided by its median.
- **II.** The rejection cost c is calibrated on nulls built from random halves of one sample, which share all states by construction (source halves and target halves). c is the smallest cost at which M4-E accepts at least 99% of both halves. 0.99 is a calibration target on these nulls, not a guaranteed acceptance on new data. The curve is a schematic.
- **III.** The coupling π is the KL-unbalanced OT plan (ε = 0.1, λ = 1) on the gated cost, where C~_ij = C_ij if both cells are retained and c otherwise. The source gate keeps cell i when its retained-partner transport cost Σ_j π_ij η_j (C_ij - c) is negative; the target gate follows with the updated source gate. The three steps repeat until the gates stop changing (M4-E). The output is the retained × retained block of π plus the rejected cells on both sides. Inside the solver, the rows and columns of rejected cells are not set to zero.

**d**, Real output: Splatter simulation, level L5 (depth, dropout, batch, Group 1 perturbation, target composition), replicate 101, Case 2a (group 5 absent from the target). This is the same unit as Figure 2g, chosen by the median-F1 rule.
- Rows show the cell states, the ground truth (blue: should be retained; red: should be rejected) and the ConfidenceOT-UOT prediction (blue: retained; red: rejected), for source and target separately.
- All maps use one joint UMAP of the OT coordinates, for display only, with the same axes in every map.
- Below the prediction maps: Rejection F1 on the side with cells to reject (source) and false rejection rate on the side without (target).
- Right: the ConfidenceOT output coupling by group. Each row is the share of that source group's retained mass going to each target group; bars show each row's absolute mass. Group 5 has no retained cells. The retained × retained mass is 0.42 of an input mass of 1 per side; the full solver coupling is 0.73.

**Old Figure 1 deleted (user 2026-12-29).**
- Renders, removed from disk (untracked): `report_20261118/out/Figure1/`, including its old-configuration `data/example`, and `figures/schematic/fig_confidenceot_schematic.{png,pdf}`.
- Generators, `git rm` (recoverable from history): `report_20261118/fig1_framework.py`, `tacc_fig1_example.{py,slurm}`, `scripts/make_method_schematic.py`.
- The 2026-11-18 deck builders (`report_20261118/build_deck.py`, `assemble_docs.py`) still list a Figure 1 slot and will now find no Figure 1 there.

**Observation (label only, nothing changed).** In the Phase 2 data, the pair folders and `pair_id` strings of L3-L6 reuse the stem `L2_depth_dropout`, for example `L5_batch_perturb_imbalance/N5000_rep101_L2_depth_dropout_population_lost`. The files sit under the correct condition folder, and the cell counts follow each level's design (L5 target 4,614 cells). Everything is keyed by level and replicate, so no table is affected.

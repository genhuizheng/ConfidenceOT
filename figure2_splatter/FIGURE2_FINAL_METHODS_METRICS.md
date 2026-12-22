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

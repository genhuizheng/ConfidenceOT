# Figure 2 with Rejection F1: change log and source tables (2026-12-17, draft for review)

Scripts:
- `figure2_splatter/fig2_f1.py` writes `out_f1_20261217/Figure2_F1/`.
- `figure2_splatter/fig_precision_coverage_n5000.py` writes `out_f1_20261217/FigurePC_n5000/`.

Results root: `results/ot_depth_benchmark_20261117/n5000_l0l6_20261217`. No result was recomputed, no definition was
changed, and no simulation was rerun.

## Changes from the previous Figure 2 (`out_l0l6_20261217`)

| Panel | Before | Now |
|---|---|---|
| a | design + method key | Unchanged. The key title now reads "Methods in c-f", because b is coloured by cost family, not by method |
| b | all shared: correct-group share | **Case 2 Rejection F1 (primary)**: new panel, described below |
| c | source lost: correct-group share | old b (all shared), unchanged |
| d | target emerged: correct-group share | old c (source lost), unchanged |
| e | no population shared: matched mass | old d (target emerged), unchanged |
| f | precision-coverage + N = 200 | old e (no population shared, matched mass, lower is better), unchanged |
| g | ConfidenceOT robustness | **removed** |

- The old panel f is removed from Figure 2. Its left and middle plots (N = 5,000) are now a separate figure,
  `FigurePC_n5000`. The N = 200 plot is not drawn anywhere.
- The old panel g is removed.
- No supplementary figure was made.

## Panel b

**Readout.** Rejection F1, effective readout, per fit. It comes from `f1_by_scenario_n5000.py`, which reproduces the
v3 grid's `case2_f1_eff`.
- Source population lost: source-side F1.
- Target population emerged: target-side F1.

**Levels.** L1-L5 and all six L6 arms, each shown separately:
- "L6: source keeps" 0.75 / 0.5 / 0.25;
- "L6: target keeps" 0.75 / 0.5 / 0.25.

L0 is not in b, as specified. It stays in c-f.

**Methods and configurations.**
- Rows: ConfidenceOT-UOT (solid, filled markers) and ConfidenceOT-BOT (dashed, open markers).
- Lines: C1-C4. C1 is the main configuration (red, thick). C2-C4 are grey with distinct markers.

**Variability.** Mean ± SD over the 3 replicates. All 176 groups have F1 defined in 3 of 3 fits, so no undefined F1
was averaged.

**Reference.** Reject-all F1, the dashed rule. It is computed per fit as 2p / (1 + p), where p is the share of the
side's cells in populations absent from the other side (`summarize_local.py` line 51 definition). Per-level mean:
- 0.33 for source lost, at every level;
- 0.33 for target emerged at L1-L4, and 0.14 at L5 and L6, where the emerged population is 8% of the target.

**N/A.** The panel states that F1 is N/A for Exact BOT, BOT, UOT (entropic) and the native pipelines, because they
output no rejection decision. Nothing is plotted for them as 0.

## Checks of the precision-coverage figure

Source: `source_data/pc_definition_checks.tsv`.
- **Gate diamonds = panel d / e correct-group share** of the same ConfidenceOT version, per level. The largest absolute
  difference is 1.8e-8. The y quantity is therefore the same as in Figure 2.
- **Gate-free dots = panel d / e correct-group share** of Exact BOT / BOT / UOT, per level. The difference is 0. Each
  dot is the curve's quantity with every cell of both sides kept.
- **Display rule, kept from the old panel.** A curve point is drawn only when at least 90% of the 15 units reach that
  coverage. This is why the curves end before the gate diamonds. The number of units reaching each point is in
  `pc_curves_n5000.tsv` (`units_reaching`, `shown`).
- **Levels.** L1-L5 only (15 units per case). Cell-level curves need saved couplings, and only the v3 grid saved them,
  which covered L1-L5. The L0 / L6 grid now running on TACC saves couplings, so L0 / L6 curves become possible once it
  finishes.
- **Point to check.** The dashed vertical line sits at 0.8, the shared fraction of the query side.
  - It is exact for source lost at every level, and for target emerged at L1-L4.
  - For target emerged at L5 the shared fraction is 0.92 (the emerged population is 7.7%).
  - The pooled emerged curve mixes L1-L4 (0.8) with L5 (0.92). The line was left as it was.

## Source tables (`out_f1_20261217/source_data/`)

| Panel | File | Content |
|---|---|---|
| b | `b_case2_rejection_f1_per_fit.tsv` | per fit: level, case, side, replicate, cost, method, F1, precision, recall, share to reject, reject-all F1 |
| b | `b_case2_rejection_f1_summary.tsv` | per case × method × cost × level: F1 mean / SD / defined fits, reject-all F1 mean / SD |
| c, d, e | `c_d_e_correct_group_share.tsv` | per case × method × level: correct-group share mean / SD / n, transported mass, rows marginals not met / not converged / numerical failure |
| f | `f_disjoint_matched_mass.tsv` | per method × level: matched mass mean / SD / n, rows did not finish, rows marginals not met |
| PC | `pc_curves_n5000.tsv` | per case × version × coverage: mean / SD over units, units reaching, shown |
| PC | `pc_gate_per_unit_n5000.tsv` | per unit: gate coverage and correct-group share |
| PC | `pc_gatefree_per_fit_n5000.tsv` | per fit: gate-free correct_mass (S1, C1, L1-L5) |
| PC | `pc_definition_checks.tsv` | the two definition checks above |

Upstream tables:
- `tables/F1_BY_SCENARIO_per_fit.tsv` (b).
- `TRANSITIONS_n5000.tsv` (b reference).
- `tables/COMPARE_ALL_long.tsv` (c-f).
- `METRICS_n5000.tsv` (PC dots).
- `figure2_splatter/data/e_n5000_CELL_CURVES.tsv` and `e_n5000_CELL_GATE.tsv` (PC curves and gates, TACC job 1186980).

# Figure 2 v3 (Splatter, N = 5,000, L0-L6): panels, sources, change log, limitations

Draft for review, 2026-12-17. Layout per the user's revision plan of 2026-12-17.

Figure: `figure2_splatter/out_v3_20261217/Figure2_v3/` (one PDF, PNG and SVG for the whole figure and for each
panel), made by `figure2_splatter/fig2_v3.py`. Source tables are in `out_v3_20261217/source_data/`.

Review sheet, placement not decided: `out_v3_20261217/Figure2_v3_extreme_cells/`. It shows panel f's layout on the four
extreme L6 units.

Review deck: `out_v3_20261217/Figure2_v3_review.pptx`, made by `figure2_splatter/deck_fig2_v3.py`.

Results root (`RES`): `results/ot_depth_benchmark_20261117/n5000_l0l6_20261217`.

## 1. Panel by panel

**a. Design and methods.**
- Five populations, 5,000 cells per side, 3 simulations per level.
- Cases:
  - Case 1: all populations shared.
  - Case 2: one population lost from the target (source unmatched), or emerged in the target (target unmatched).
  - Case 3: no population shared.
- Levels are cumulative from L0 to L6. L6 is L5 plus one side keeping 0.75, 0.5 or 0.25 of its cells, giving six arms.
- Method key for b-e:
  - Same-cost methods share the C1 representation with ε = 0.1.
  - Native pipelines use their authors' preprocessing.

**b-d. Correct-group share of the matched mass, by method and level.**
- Definition: correct-group mass / the method's transported mass on its own support.
  - Gate-free methods: the support is the whole coupling.
  - ConfidenceOT: the support is the retained × retained block.
- Cases: b all shared, c source lost, d target emerged.
- What it shows: how pure each method's correspondences are.
- What it does not show: how much mass each method matched. A method that transports little can score high; see
  limitation 4.

**e. Case 3 matched mass.**
- No correct partner exists, so all matched mass is wrong-group mass. Lower is better.
- ConfidenceOT: false asserted mass, not normalised.
- What it shows: whether a method transports anything when nothing should be matched.

**f. Cell-level gate against the known truth, on two predefined full-scale units.**
- Units: L5, simulation 1, source lost and target emerged.
- Selection rule, fixed before plotting: L5, C1, ConfidenceOT-UOT, the replicate with the median Case 2 F1 in each
  direction.
  - Source lost: F1 per replicate 0.973 / 0.980 / 0.786, so replicate 1.
  - Target emerged: F1 per replicate 0.437 / 0.590 / 0.287, so replicate 1.
- Per unit, four UMAPs of the C1 coordinates: true population and gate-vs-truth, for the source and for the target.
- Gate outcomes: correct retention, correct rejection, false rejection, missed rejection.
- Also per unit: rejected fraction per population for both sides, and the counts (TP / FP / FN, precision, recall, F1,
  the other side's false rejection).
- The gate drawn is the stored S1 C1 ConfidenceOT-UOT gate, the gate behind panel g. Its F1 reproduces g's per-fit
  table exactly (0.9727 and 0.4371).

**g. Metric 1: Case 2 rejection F1 of every method** (user rule, 2026-12-17).
- Positives are the ground-truth cells without a counterpart. F1 = 2TP / (2TP + FP + FN).
- Readout: source-side F1 for source lost, target-side F1 for target emerged. Each side is computed separately.
- Decision per method:
  - ConfidenceOT-UOT / -BOT: their own gate (C1, effective readout, as in the per-fit F1 table).
  - UOT (entropic, C1) and moscot unbalanced: fixed cutoff, u_i = clip(1 - (sum_j pi_ij) / a_i, 0, 1), with
    a_i = 1/n; reject when u_i > 0.5. The target side uses columns.
  - Balanced plans (Exact BOT, BOT, moscot balanced / temporal, CINEMA-OT tutorial / default): every cell is
    retained, so F1 = 0. Drawn as a coloured dash at 0.
  - WOT: N/A. Its transport mass carries growth, so the cutoff is not applied.
- No oracle threshold, and no cutoff chosen from the truth.
- Bars: mean over 3 simulations. Dots: each simulation. Dashed line: reject-all F1, 2p / (1 + p).
- Levels: L0-L5 and the six L6 arms.
- **UOT and moscot unbalanced are "pending"** until the per-cell mass refit (`cell_mass_cutoff_20261217`) has run and
  been scored. The stored runs kept no coupling, so the masses must be recomputed.

**h. Metric 2: total transported mass M = sum_ij pi_ij of every coupling, by case** (Case 1, Case 2 lost, Case 2
emerged, Case 3).
- No cutoff and no renormalisation.
- ConfidenceOT: the full coupling, not the retained block.
- Balanced plans carry 1 by construction. Hatched bars: marginals not met.
- WOT's transport map is not normalised to a total of 1. Its sum (465-4,869) is written on the clipped bar.
- CINEMA-OT tutorial: plans near 0 (cap fallback) are labelled "≈0", and plans far above 1 have their value written.
- CINEMA-OTW has no coupling and is not shown.
- Bars: mean. Dots: each simulation.

**i. Representation and cost sensitivity: Case 2 Rejection F1 of ConfidenceOT-UOT under C1-C4.**
- C1 is marked as the predefined primary.
- This is a sensitivity analysis of four predefined configurations. It is not a search for the best one; see
  limitation 5.

**Extreme sheet (review).**
- Same layout as f, on L6 with the side keeping 0.25 of its cells, both directions, for both "source keeps" and
  "target keeps".
- Replicate: the median-F1 replicate of C1 ConfidenceOT-UOT, the same rule as f.

| Arm | Direction | F1 per replicate | Replicate shown |
|---|---|---|---|
| S 0.25 | source lost | 0.326 / 0.338 / 0.342 | rep 1 |
| S 0.25 | target emerged | 0.145 / 0.158 / 0.189 | rep 1 |
| T 0.25 | source lost | 0.805 / 0.871 / 0.927 | rep 1 |
| T 0.25 | target emerged | 0.158 / 0.179 / 0.299 | rep 2 |

## 2. Source tables and code

| Panel | Source table (`out_v3_20261217/source_data/`) | Upstream table | Code |
|---|---|---|---|
| a | none (schematic) | `simulation generation.json` per level | `fig2_v2.panel_a` via `fig2_splatter` |
| b-d | `b_c_d_correct_group_share.tsv` | `RES/tables/COMPARE_ALL_long.tsv` | `compare_all_methods_n5000.py`, then `fig2_splatter.load_bars_dis` / `bars_panel` |
| e | `e_none_shared_matched_mass.tsv` | `RES/tables/COMPARE_ALL_long.tsv` (`wrong_mass`) | as b-d, `disjoint_panel` |
| f | `f_cells_<tag>.tsv`, `f_per_population_<tag>.tsv`, `f_confusion_<tag>.tsv`, `f_gate_agreement_<tag>.tsv` | S1 gates `results/.../figure2_cell_level_20261217/s1_gates/`; coordinates `results/.../figure2_cell_level_20261217/out/<unit>/cells.tsv` | `figure2_splatter/tacc/cell_level_unit.py` (TACC job 1246121), `fig2_v3.load_cells` / `panel_f` |
| g | `g_rejection_f1_all_methods_per_fit.tsv`, `g_rejection_f1_all_methods_summary.tsv` | ConfidenceOT: `RES/tables/F1_BY_SCENARIO_per_fit.tsv`; UOT and moscot unbalanced: `results/ot_depth_benchmark_20261117/cell_mass_cutoff_20261217/CUTOFF_F1_per_fit.tsv`; reject-all line: `RES/TRANSITIONS_n5000.tsv` | `ot_depth_benchmark_20261117/cell_mass_cutoff_20261217/` (`cell_mass_row.py`, `score_cutoff.py`), `fig2_v3.load_metrics` / `panel_g_all` |
| h | `h_total_transported_mass_per_fit.tsv`, `h_total_transported_mass_summary.tsv` | `RES/tables/COMPARE_ALL_long.tsv` (`mass`); WOT: `RES/METRICS_ext.tsv` (`transported_mass`) | `fig2_v3.load_metrics` / `panel_h_mass` |
| i | `g_rejection_f1_C1_per_fit.tsv`, `h_rejection_f1_C1_C4_UOT_per_fit.tsv` (+ summaries) | `RES/tables/F1_BY_SCENARIO_per_fit.tsv` | `fig2_v3.load_f1` / `panel_h` (letter i) |

## 3. Change log (from the F1 draft, `out_f1_20261217`)

- The order follows the plan:
  - a: design + methods;
  - b-e: the four grouped-bar panels, unchanged;
  - f: new, cell level;
  - g: metric 1, Case 2 rejection F1 of every method (user 2026-12-17);
  - h: metric 2, total transported mass of every coupling (user 2026-12-17);
  - i: C1-C4 moved to the end as a sensitivity analysis, ConfidenceOT-UOT only.
- The C1-only F1 line panel (old g) is replaced by g, which shows the same ConfidenceOT numbers as bars next to every
  other method. Its source tables are still written.
- Panel b of the F1 draft (C1-C4 × UOT/BOT in one panel) is split:
  - g keeps C1 for both versions;
  - h keeps C1-C4 for ConfidenceOT-UOT.
- The precision-coverage figure, N = 200 and the old robustness panel are not in Figure 2. No supplementary figure was
  made.
- No protocol, threshold, simulation, result or core implementation was changed.

## 4. Limitations and open issues

1. **Panel f coordinates were recomputed, not stored.**
   - The v3 grid does not save coordinates. `cell_level_unit.py` recomputes the C1 coordinates with the grid's code and
     seed (`v3_common.representations`, seed 20260925 + manifest index), refits the gate, and computes the UMAP
     (cosine, 30 neighbours, min_dist 0.3, seed 20261217).
   - The gate drawn is the stored S1 gate. The S1-vs-grid and S1-vs-refit agreement per side is in
     `f_gate_agreement_<tag>.tsv`.
   - TACC job 1246121 (2026-12-17, all six units): the S1 gate, the stored grid gate and the refit gate agree on every
     cell of every side, for the two f units and the four extreme units (0 cells differ in each of the 12 unit-sides).
2. **L5 grid gates come from a different Python environment.**
   - The L1-L5 grid ran in the 2026-11-04 conda environment. The L0/L6 grid and the refit ran in the venv.
   - On the check rows, the two environments differ by at most 10 of 5,000 cells per side and by at most 0.0016 in F1.
3. **The selected units still carry false rejection on the other side.**
   - L5 source lost: target-side FRR 0.184.
   - L5 target emerged: source-side FRR 0.053.
   - Extreme units:
     - S 0.25 source lost: every source cell is rejected.
     - S 0.25 target emerged: source FRR 0.811.
     - T 0.25 source lost: target FRR 0.275.
     - T 0.25 target emerged: source FRR 0.996.
4. **b-d reward purity, not coverage.**
   - moscot unbalanced transports about one third of the mass even in Case 1 (0.34), yet it has the highest correct
     share.
   - Panel g gives the gate-free methods a cell-level rejection with the fixed cutoff u > 0.5 (user rule
     2026-12-17); see limitation 8.
5. **h is four predefined configurations, not the grid.**
   - The v3 grid on L0 + L6 has finished for UOT; the BOT parts are near the end and the collects are pending.
   - Until those results are scored, no claim is made about which configuration is best on L6.
   - Differences between C1-C4 involve the whole representation (rank or log transform, HVG, scaling, PCA dimension),
     not the cost function alone.
6. **Figure size.** The figure is 7.2 × 17.75 in, taller than one journal page. Splitting it is a layout decision left
   to the user.
7. **CINEMA-OT tutorial.**
   - 33 of 38 fallback fits stop at the iteration cap with empty plans.
   - These fits are hatched and flagged "marginals not met". They are not read as low matched mass.
8. **Metric 1 is pending for UOT (entropic) and moscot unbalanced.**
   - Their per-cell masses were never stored, so `cell_mass_cutoff_20261217` refits them: 288 fits, every L0-L6 unit.
   - Each refit is checked against the stored metrics of the original fit.
   - Submitted to TACC as job 1246630 (2026-12-17, 4 gg nodes); g shows "pending" for these two methods until it
     has been scored.
9. **The readout applied to the cutoff baselines is the protocol's effective readout, as for ConfidenceOT.**
   - The raw readout is written alongside it (`f1_raw_*`).

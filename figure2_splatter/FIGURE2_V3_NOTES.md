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

**g. Case 2 Rejection F1, C1 (primary metric).**
- Readout: source-side F1 for source lost, target-side F1 for target emerged.
- Levels: L1-L5 and the six L6 arms.
- ConfidenceOT-UOT (solid) and ConfidenceOT-BOT (dashed) are shown together but never merged.
- Points: mean ± s.d. over 3 simulations.
- Dashed line: reject-all F1, 2p / (1 + p).
- Methods with no rejection decision are N/A, not 0.

**h. Representation and cost sensitivity: Case 2 Rejection F1 of ConfidenceOT-UOT under C1-C4.**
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
| g | `g_rejection_f1_C1_per_fit.tsv`, `g_rejection_f1_C1_summary.tsv` | `RES/tables/F1_BY_SCENARIO_per_fit.tsv`, `RES/TRANSITIONS_n5000.tsv` | `f1_by_scenario_n5000.py`, then `fig2_v3.load_f1` / `panel_g` |
| h | `h_rejection_f1_C1_C4_UOT_per_fit.tsv`, `h_rejection_f1_C1_C4_UOT_summary.tsv` | as g | `fig2_v3.panel_h` |

## 3. Change log (from the F1 draft, `out_f1_20261217`)

- The order follows the plan:
  - a: design + methods;
  - b-e: the four grouped-bar panels, unchanged;
  - f: new, cell level;
  - g: Case 2 F1 of C1 only;
  - h: C1-C4 moved to the end as a sensitivity analysis, ConfidenceOT-UOT only.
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
     `f_gate_agreement_<tag>.tsv`; see the numbers below.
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
   - Per-cell masses of the gate-free methods were not stored, so these methods have no cell-level rejection. A
     cutoff-based rejection for them is defined (`benchmark/comparator_rejection.py`: u = clip(1 - n·row sum, 0, 1),
     reject u > 0.5, oracle cutoff as an upper bound only). It is waiting for the user's confirmation and a TACC refit
     that saves per-cell masses.
5. **h is four predefined configurations, not the grid.**
   - The v3 grid on L0 + L6 has finished for UOT; the BOT parts are near the end and the collects are pending.
   - Until those results are scored, no claim is made about which configuration is best on L6.
   - Differences between C1-C4 involve the whole representation (rank or log transform, HVG, scaling, PCA dimension),
     not the cost function alone.
6. **Figure size.** The figure is 7.2 × 12.7 in, taller than one journal page. Splitting it is a layout decision left
   to the user.
7. **CINEMA-OT tutorial.**
   - 33 of 38 fallback fits stop at the iteration cap with empty plans.
   - These fits are hatched and flagged "marginals not met". They are not read as low matched mass.

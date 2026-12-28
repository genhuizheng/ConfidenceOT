# Preprocessing selection under W_full + min, then the Splatter benchmark (PLAN, 2026-12-19, draft for the user)

Written before any selection result exists. Nothing in Step 1 or Step 2 has been run.

## 0. Frozen (not changed by either step)

| Item | Value |
|---|---|
| Algorithm | ConfidenceOT-UOT, M4-E, acceptance 0.99, ε 0.1, λ 1, within-side split null, c recalibrated in the embedding (`02_run_pair`) |
| Embedding | W_full: `rep_balance.weighted_coordinates`, side weights 1/(2 n_S), 1/(2 n_T) for HVG choice, centring, scaling and PCA |
| MNN gate | mnncovlocal arithmetic, symmetric min gate (ref = min(ref_S, ref_T), dis = min(dis_S, dis_T)); open: local kernel shift |
| Metrics | Rejection F1 (ConfidenceOT effective; others r < 0.5) and CMR, `unified_metrics.py` |
| Not done | Growth-aware (cancelled); no change to ground truth |
| Code | `gate_diagnosis_20261218/wfull_min_rerun.py` (job 1249708), production snapshot `v3_grid_l0l6_20261217/code` (247d0a6) |

## 1. The earlier screening, recovered

| Question | Answer (source) |
|---|---|
| Candidates | 296 configurations: 37 encoding keys (logcpm; ranknm / rank_value K ∈ {128, 256, 512, 1024, 2048} × ties production / expected / midrank; rankhvg H ∈ {2000, 3000} × ties) × scale / noscale × cos / sqeuc × PCA 30 / 50; no DS (`realdata_benchmark/v3_grid/README.md`, `factorial_common.grid()`) |
| Range | Splatter N = 5,000, L1-L5 × 4 cases × replicates 1-3 = 60 units (TACC v3 grid 2026-11-04). L0 and L6 were added on 2026-12-16/17, after C1 was chosen |
| Readout | Effective Case 1 FRR, Case 2 Rejection F1 (mean of lost and emerged), Case 3 unmatched recall (`summarize_local.py`) |
| Pre-registered rule | `SELECTION_RULES.md` (2026-11-04): per level, rank by Case 2 F1; best set = within one replicate SD of the top; no composite, no single winner. The Pareto → F1 → SD → FRR rule there is for the calibration stage (L−1), not the grid |
| How C1 was chosen | 2026-11-05, post hoc: rank 1 by **L5** Case 2 F1 (0.675), ties by the L1-L5 mean F1 (C1 also first, 0.902) (`build_deck_20261105.py`). Under the pre-registered rule C1 is one of **99** configurations within one SD (0.127) of the L5 top; it is not in the L1-L3 best sets and is on the Pareto front only at L5 |
| C1 on the later L0 / L6 grid (old algorithm) | rank 177 / 296 at L0; at L6 S75 / S50 / S25 rank 92 / 217 / 191, T75 / T50 / T25 rank 3 / 15 / 66 |
| Did the W_full + min run screen? | **No.** Job 1249708 ran only `gate_diag.CONFIGS` = C1 and base (288 fits = 144 units × 2) |
| Does the new algorithm void the old ranking? | Yes for every unit with n_S ≠ n_T: all Case 2 / 3 units at every level and all L6 units. There the weighting changes the HVG set, the scaling SD and the PCA axes, so a configuration no longer gives the same coordinates; c is recalibrated in the new space; the min gate changes open / closed decisions. Only Case 1 at L0-L5 has the same embedding (uniform weights), and even there the gate can differ. The old ranking was also not settled at L5 (99 within one SD) and was never run on L0 / L6. So C1 has no standing under W_full + min |

## 2. Step 1: preprocessing configuration selection

**Selection set.** The existing Splatter N = 5,000 replicates 1-3, L0-L5 + six L6 levels × 4 cases = 144 units (the units of job 1249708). They are the selection replicates and are never called a test set.

**Fits.** All 296 configurations × 144 units = 42,624 W_full + min fits, each exactly the `wfull_min_rerun.py` path with the configuration id swapped (`gate_diag.spec_of` accepts every grid id). New versioned directory `config_selection_20261219/`; the frozen script is imported, not edited. Saved per fit: `unified_per_fit.tsv` rows (M4-E and M4-R), per-group CMR contributions, per-cell gates, gate open / closed with ref / dis / obs. Couplings are not saved (about 1.6 TB); the selected configuration's couplings come from Step 2.

**Pilot first (1 node).** 296 configurations × 2 units (L5 rep1 target emerged, L6 S25 rep1 source lost) = 592 fits. Pass conditions: C1 and base rows equal job 1249708 exactly; no crash; measured time per fit sets the node count. Then the full array on about 20 gg nodes (estimate 74 node-hours, about 4 h).

**Selection rule** (user 2026-12-19, second revision: three-objective Pareto screening on Case 1 FRR, Case 2 F1 and Case 3 F1; among Pareto-optimal configurations Case 2 F1 first, with Case 1 FRR, Case 3 F1 and stability across difficulty and replicates also weighed; CMR not used). M4-E, effective readout (one side all rejected → both sides all rejected), the same rule for F1 and FRR. Fixed here, applied once, to whatever configuration wins. The 12 levels are L0, L1, ..., L5, L6 S75 / S50 / S25 / T75 / T50 / T25, each separately, never pooled.
1. **Case 1 score R** (minimise). Per configuration and replicate r, at each of the 12 levels the Case 1 FRR = mean of the source-side and target-side false rejection rates. R_r = mean over the 12 levels; R = mean of R_1..R_3.
2. **Case 2 score P** (maximise). Per replicate, the 24 Case 2 values: F1 of the source-lost unit (source side) and of the target-emerged unit (target side) at each level. P_r = their mean; P = mean of P_1..P_3.
3. **Case 3 score Q** (maximise). Per replicate, the 24 Case 3 values: source-side and target-side F1 of the disjoint unit at each level. Q_r = their mean; Q = mean of Q_1..Q_3.
4. **Pareto screening.** Keep the configurations that no other configuration dominates on (R, P, Q): dominated = another configuration is no worse on all three and strictly better on one. One front on the aggregated scores, not a count of per-level fronts.
5. **Case 2 first.** Within the front, keep P ≥ P* − sd(P*), where P* is the highest P on the front and sd(P*) the replicate SD of that configuration's P_r. This is the "within one replicate SD" rule of `SELECTION_RULES.md`, so replicate noise decides what counts as a tie.
6. **Case 1 and Case 3 weighed.** In that set, keep R ≤ R* + sd(R*) (R* = lowest R in the set), then Q ≥ Q* − sd(Q*) (Q* = highest Q in what is left). Each filter keeps at least its best configuration.
7. **Stability across difficulty.** In what is left, the highest worst-level Case 2 value, i.e. the minimum over the 24 replicate-mean Case 2 values. Ties: the lowest worst-level Case 1 FRR (maximum over the 12 levels), then the highest worst-level Case 3 value (minimum over its 24).
8. **Stability across replicates.** Remaining ties: the smallest replicate SD of P_r, then of R_r, then of Q_r.
9. Case 1 / 2 CMR and the M4-R readouts are reported for every configuration and not used.
10. A fit that crashes is rerun once; a configuration with a persisting crash is not eligible and is listed with the failing units. An iteration cap is a result, not a failure.

Output: `SELECTION_per_config.tsv` (R, P, Q, their replicate SDs, the 12 + 24 + 24 values, front membership, the step at which each configuration drops out, worst-level values, CMR, failures for all 296), and the selected configuration id written to `SELECTED_CONFIG.json`. A Claude subagent recomputes the rule from the per-fit table without seeing my result.

**Smaller alternative (decision D3).** Stage A: 296 × L1-L5 (60 units, 17,760 fits, about 31 node-hours), the original screening range; stage B: only the stage-A candidate set on L0 + L6. Not recommended: on the old grid the L6 leaders differ from the L1-L5 leaders (C1 drops to rank 191-217 at S25 / S50), so a shortlist made without L6 could drop the configurations that survive L6.

## 3. Step 2: benchmark on new seeds

**Evaluation data.** New Splatter N = 5,000 replicates eval1-eval3, same generator and parameters (`realdata_benchmark/splatter_n5000/20_generate_n5000.R`, `21_build_conditions_n5000.py`, `splatter_default`, paired; L6 by `l6_cellnumber_20261216` code), seeds 20261219 + 1000 r + 137 k (k as `seed_of`; no overlap with any earlier seed), L6 subsampling seeds 20271219 + 1000 r + case index + 10 × side index. New root `splatter_n5000_eval_20261219`. 144 units. Generated after Step 1 has fixed the configuration.

**Methods** (the Figure 2 method set, `FIGURE2_FINAL_METHODS_METRICS.md` section 2):
- ConfidenceOT-UOT (main) and ConfidenceOT-BOT, W_full + min, the selected configuration.
- Controlled-cost baselines refit on the selected configuration: Exact BOT, BOT (entropic), UOT (entropic). They receive the same cost matrix as ConfidenceOT-UOT (W_full coordinates, corrected when the min gate opens) so that only the solver differs (decision D4).
- Native pipelines with their authors' preprocessing, unchanged: moscot balanced / temporal / unbalanced, CINEMA-OT tutorial / default, WOT. Per-cell masses saved in the same run (no later refit).
- Partial OT is removed (user 2026-12-19) and not run.

**Scoring.** `unified_metrics.py` as frozen: Rejection F1 + CMR per fit and per replicate, then the mean over eval1-eval3. Failed or not-converged fits stay in the tables as such.

**Figure 2.** Main: L0-L5 and L6 S75 / S50 / S25, each level on its own (never an L6 average). Supplementary: L6 T75 / T50 / T25 and the complete tables, including the 296-configuration selection table from Step 1 (labelled as selection replicates). A Claude subagent checks the tables against the per-fit files before the figure is drawn.

## 4. Decisions for the user

- D1 / D2 settled by the user 2026-12-19: Case 1 FRR, Case 2 F1 and Case 3 F1 all enter the rule (three-objective Pareto); CMR does not.
- **D3:** full Step 1 (42,624 fits, about 4 h on 20 nodes), or the staged A / B version?
- **D4:** controlled-cost baselines on the ConfidenceOT corrected cost (as now) or on the uncorrected W_full coordinates?

## 5. Step 1 result (2026-12-20, post hoc; nothing above was changed)

- **Runs.** TACC pilot 1251789: 592 of 592 fits done; C1 and base are identical to job 1249708 on both units. Full array 1251983: 42,624 of 42,624 fits done, 0 errors, 20 nodes, 3.3-4.1 h. Collect and selection: job 1252003. Code 9cc0856.
- **Outputs.** In `results/ot_depth_benchmark_20261117/config_selection_20261219/out_full/` (gitignored): `selection/SELECTED_CONFIG.json`, `SELECTION_per_config.tsv`, `SELECTION_values_by_level.tsv`, `UNIFIED_per_fit.tsv` and `GATES.tsv`.
- **Funnel.**
  - 296 configurations are eligible, and 50 are on the Pareto front.
  - Case 2 within 1 SD keeps 3. The front top is ranknm512-production scale cos pca50, P 0.795, SD 0.025, so the cut is 0.770. C1 has P 0.769 and misses the cut by 0.0008.
  - Case 1 FRR within 1 SD keeps 2: ranknm512-production drops with R 0.127 against a cut of 0.122.
  - Case 3 within 1 SD keeps 2.
  - Worst-level Case 2 decides: 0.324 against 0.313.
- **Selected: `ranknm512-expected|none|scale|cos|pca50`.**
  - R 0.109 ± 0.015.
  - P 0.786 ± 0.029.
  - Q 0.997 ± 0.004.
  - Worst levels: Case 2 0.324 (L6 S25 emerged), Case 1 FRR 0.206 (L6 S50), Case 3 0.947 (L0 target).
  - The three surviving configurations differ only in the tie rule.
- **Independent check.** A Claude subagent applied the rule from this text and the raw tables, without the selection script. It got the same configuration and the same counts at every step.
  - Ambiguities it noted: "replicate-mean" is stated only for the Case 2 worst level, and the subagent used replicate means for all three; no tie occurred for P*, R* or Q*; 9 pairs on the front have identical scores (rank_value expected = midrank). None of these changes the outcome.

## 6. Step 2 as revised by the user (2026-12-20); this replaces section 3 where they differ

- **Preprocessing scope.** The selected preprocessing and MNN correction apply to ConfidenceOT-UOT and ConfidenceOT-BOT only: `ranknm512-expected|none|scale|cos|pca50`, W_full, the symmetric min gate, local MNN correction and within-side calibration.
  - No other method inherits any of these. Decision D4 is withdrawn.
  - Exact BOT, Entropic BOT and Entropic UOT use the standard preprocessing C2 of `PLAN.md`: normalize_total 1e4, log1p, 2,000 HVG (seurat, joint), scale max 10, PCA 50, squared Euclidean / median pair cost. This is `otdb_common.coordinates(..., "C2")`, the S1 C2 path.
  - moscot, CINEMA-OT and WOT use their native pipelines (`run_external.py`).
- **Methods.** 11 method configurations: ConfidenceOT-UOT, ConfidenceOT-BOT, Exact BOT, Entropic BOT, Entropic UOT, moscot balanced / temporal / unbalanced, CINEMA-OT tutorial / default, and WOT. Partial OT is not run.
- **Data.** eval1-3 have replicate labels 101-103, so pair ids read `N5000_rep10r_...`, never the selection replicates. 144 units. Seeds:

  | Step | Seed |
  |---|---|
  | Generation | 20261219 + 1000 r + 137 k |
  | Conditions builder | 20260925 + 7919 × label + 104729 × level index |
  | L6 subsampling | 20261216 + 1000 × label + case index + 10 × side index |

  The builders run unchanged. The L6 seed base therefore differs from the 20271219 written in section 3; the seeds are still new and do not overlap any earlier seed.
- **Metrics.** Frozen (`unified_metrics.py`): Rejection F1 (ConfidenceOT effective; others r < 0.5) and CMR. FRR, precision, recall and native F1 are diagnostics.
- **Flags.** The Figure 2 flags are kept unchanged: the moscot convergence flag, and a balanced plan whose total or correct share shows the marginals were not met.
  - The per-level summary gives values both without and with the flagged fits.
  - Every failed, timed-out or flagged fit is listed in `ISSUES.tsv`.
- **Outputs.**
  - ConfidenceOT: gates and the M4-E coupling (on TACC).
  - Every other method: per-cell relative mass r and group × group mass, no coupling.
  - Everything: unified rows (TP / FP / FN, CMR numerator and denominator) and per-group CMR contributions.
- **Code.** `phase2_eval_20261220/`. It was smoke-tested locally on one N = 200 unit (all 9 row kinds). The pre-submission check reruns one selection unit (L5 rep1 emerged) and compares it with the stored fits.
- **Deliverables (user correction 2026-12-20).** No figures at this stage: per-fit and per-level tables are downloaded locally, and coupling paths on TACC are documented.

## 7. Step 2 run record (2026-12-21; nothing in sections 0-6 was changed after seeing these results)

**Execution**

| Job | What | Outcome |
|---|---|---|
| 1254415 | Pre-submission check on selection unit L5 rep1 emerged | Passed. ConfidenceOT-UOT: 17,966 cell gates and every unified value identical to the selection run. ConfidenceOT-BOT: balanced backbone. Classical C2 vs S1: max difference 1.4e-7. The 6 natives: per-cell mass difference 0. |
| 1254414 | Data generation | Failed. The R step was fine; the builder failed on `import anndata`. Conda env `worldmodel_withconfidenceot` had bin/ and stdlib purged from scratch on 2026-11-21, so `conda activate` fell through to /usr/bin/python. Logs in `data/logs/failed_1254414/`. |
| 1256004 | Data generation, rerun (0eacd77) | Done. Builder under `confidenceot_20261123` (same anndata / numpy / pandas / scipy / h5py versions). Rebuilding selection rep1 L0_matched under it gives 39 of 39 files identical to the stored build (`data/envcheck/`). 144 units; seeds as section 6. |
| 1256015 | Run, array 0-19 | 1,296 of 1,296 rows DONE (9 kinds x 144), 4-11 min per shard; no failure, no timeout. |
| 1256016 | Collect | Done. |

**Flags (Figure 2 rules, unchanged).**
- 81 fits flagged, 127 primary readouts excluded from the main summary:
  - moscot balanced 27 and moscot temporal 27: moscot convergence flag, 15 of them also above the balanced ceiling;
  - CINEMA-OT tutorial 26 and CINEMA-OT default 1: fallback solver at its iteration cap, plan mass near 1e-7, mostly Case 3.
- Every one is listed in `ISSUES.tsv`; SUMMARY gives values both with and without them.
- 20 summary cells have no unflagged fit:
  - moscot balanced / temporal Case 1 CMR at L0-L4;
  - CINEMA-OT tutorial Case 3 at L5 and at four L6 levels.
- 28 cells rest on one fit.
- `p2_run.py` applies the balanced-marginal check to Exact BOT and Entropic BOT as well; it never triggered (largest |total - 1| = 4.8e-14).

**Anomalies kept under the rules (not excluded).**
- ConfidenceOT-UOT and -BOT, rep102 population_emerged at L6 cells0p25_source, cells0p5_target and cells0p25_target:
  - the symmetric min gate stays closed (`open` False) and every source cell is rejected;
  - target F1 is about 0.14 and CMR 0;
  - both backbones share the gate, so the values are identical;
  - this is the closed-gate failure seen at S25 in the 2026-12-18 gate study.
- moscot unbalanced (converged 144/144): from L3 on, r < 0.5 rejects about 98 % of source and 89 % of target cells, so its F1 and CMR sit on a plateau (lost F1 0.34, emerged F1 0.16).

**Independent verification (Claude subagent, read-only, 2026-12-21): PASS.**
- Completeness: 1,296 / 1,296 rows; 2,772 primary values with no NaN.
- Configuration fidelity from RECORDS.
- F1 recomputed for all 3,744 side-level fits from the per-cell tables: 0 count mismatches, maximum difference 1.1e-16.
- CMR recomputed for 1,872 fits: maximum difference 5.6e-16.
- Flags re-derived: 0 mismatches. No silent exclusion: n + excluded + no value = 3 in all 924 summary rows.
- Summary recomputed: maximum difference 1.1e-16.
- Only replicates 101-103 present.
- Not checkable locally: group masses, which need the couplings. A bound check holds.

**Stability of the selected configuration (diagnostic only, no decision taken from it).** ConfidenceOT-UOT, mean +- replicate SD:

| | R | P | Q |
|---|---|---|---|
| eval1-3 | 0.105 +- 0.010 | 0.779 +- 0.059 | 0.995 +- 0.004 |
| selection rep1-3 | 0.109 +- 0.015 | 0.786 +- 0.029 | 0.997 +- 0.004 |

**Locations**
- Local, gitignored: `results/ot_depth_benchmark_20261117/phase2_eval_20261220/out_v1/`. md5 verified against TACC. Files:
  - STATUS, WORKLIST, RECORDS, FROZEN_CONFIG;
  - UNIFIED_per_fit, UNIFIED_groups, PRIMARY_per_fit, SUMMARY_by_level, ISSUES;
  - CELLS_<kind>.tsv.gz (per-cell r / gates / labels);
  - logs/.
- TACC: `/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220/out_v1/rows/<level>__rep<r>__<case>/cot_{uot,bot}/coupling_m4e.npz`. That is 288 couplings, 11 GB. Every row's raw outputs (record.json, cell_mass / cell_confidence, group masses) are in the same tree.
- Eval data: `.../phase2_eval_20261220/data/{generated,conditions}/N5000/rep10{1,2,3}/`.

## 8. Quality metric changed: Mass-F1 replaces CMR (user 2026-12-21; nothing else changed)

**Definition.** Over the shared populations S of a unit:
- A_g and B_g are the group masses of the independent coupling (a_i = 1/n, b_j = 1/m); m_g is the effective coupling's mass from group g (source) to group g (target).
- M* = sum_S min(A_g, B_g).
- TP_m = sum_S min(m_g, A_g, B_g).
- M_eff = the total mass of the effective coupling.
- FP_m = M_eff - TP_m, and FN_m = M* - TP_m.

  Mass-F1 = 2 TP_m / (2 TP_m + FP_m + FN_m) = 2 TP_m / (M_eff + M*)

**Which coupling.**
- ConfidenceOT: only the retained x retained effective coupling (the M4-E block).
- Every other method: its actual coupling (natives on the common scale; WOT as pi / n).
- There is no 0.5 cutoff.

**Readouts and exclusions.** The readouts are those CMR had: Case 1, Case 2 lost, Case 2 emerged. Case 3 has no shared population. Exclusions are the same fits as for CMR (Figure 2 flags): 62 readouts.

**Computation.**
- `phase2_eval_20261220/p2_mass_f1.py`, run on the TACC login node, single-threaded and read-only. No OT was refitted.
- TP_m and M* are the stored CMR numerator and denominator; TP_m / M* reproduces the stored CMR.
- M_eff is the sum of the stored group x group mass matrix, whose diagonal equals the stored m_g (max difference 3e-24).
- 1,188 fits: 11 methods x 36 level-replicates x 3 cases.

**Outputs.**
- `results/.../phase2_eval_20261220/out_v1/massf1/{MASSF1_per_fit, PRIMARY_massf1, SUMMARY_massf1_by_level}.tsv`, md5 checked against TACC.
- The CMR tables (`PRIMARY_per_fit`, `SUMMARY_by_level`, `UNIFIED_*`) are kept unchanged for the archive.

**Figure 2.**
- f-h (and supplementary e-g) now show Mass-F1, in `figure2_splatter/out_phase2_massf1_20261221/`.
- The CMR version is archived in `figure2_splatter/out_phase2_20261221/`.
- Rejection F1, cell level, style and the screening heatmaps are unchanged.

**Choices confirmed by the user (2026-12-21).** Readouts are Case 1, Case 2 lost and Case 2 emerged. Exclusions are the same fits as for CMR. A_g / B_g are the independent-coupling marginals, with natives on the common scale. Mass-F1 is undefined when M_eff + M* = 0; this never occurred.

**M4-R (diagnostic), added the same day.**
- Run as `p2_mass_f1.py --m4r`.
- Its group-mass matrix was not written to disk. M_eff therefore comes from the stored total of the scored retained x retained block: the `transported_mass_common_scale` column of the CMR row, written by `unified_metrics.py` line 144.
- Check: for M4-E, the stored block sum equals that column (max difference 1.7e-15).
- TP_m and M* come from the M4-R rows of `unified_groups`. They equal the stored CMR numerator and denominator.
- 216 fits. Output in `out_v1/massf1_m4r/`, md5 checked.

## 9. Figure 2 drawing rules revised (user 2026-12-21)

- **Flagged replicates are not dropped.** This covers replicates that moscot reported as not converged and CINEMA-OT plans that did not meet their marginals; the user said not to remove them by assumption.
  - Every bar is the mean +- s.d. over all three replicates.
  - Cross-hatching marks a bar that contains at least one flagged replicate.
  - The means without the flagged replicates stay in the source data (`mean_without_flagged`), and so does the collector's SUMMARY (`mean` = without flagged, `mean_all` = all).
  - This supersedes, for the figure, the exclusion described in sections 6-8.
- **Methods drawn.** ConfidenceOT-UOT and ConfidenceOT-BOT, plus the external benchmark (moscot balanced / temporal / unbalanced, CINEMA-OT tutorial / default, WOT).
  - The internal BOT / UOT baselines (Exact BOT, Entropic BOT, Entropic UOT; C2 preprocessing) are not drawn. Their values remain in every table.
- **Main sheet layout.** Panel a is the redesigned schematic (`panel_a_design.draw_R2`). The method key is its own strip, and panels b-h follow.
  - The output is `figure2_splatter/out_phase2_v3_20261221/`. Earlier versions are archived in `out_phase2_massf1_20261221/` and `out_phase2_20261221/`.
  - The main sheet is 7.2 x 11.1 in. It is taller than one page (9.72 in) and needs a layout decision.

## 10. Local pilot: why ConfidenceOT-BOT's Mass-F1 falls below a standard BOT (2026-12-21; N = 200, mechanism only, not benchmark results)

Scope: the user asked for local N = 200 data only, so the units are local Splatter replicate 1 (results/splatter_local_20261103). They cover L0, L5 and L6 (source keeps 0.25, built with `build_l6.nested_subsets`), each in Case 1, Case 2 lost and Case 2 emerged.

Fixed across experiments:
- the production ConfidenceOT-BOT fit, run unchanged;
- the base cost (W_full + min-gate coordinates, cosine / stored scale, checked against the stored median);
- eps and c.

Scripts: `phase2_eval_20261220/pilot_bot_mass_20261221.py` and `pilot_bot_m4r_20261221.py`.
TSVs: `results/.../pilot_bot_mass_20261221/PILOT_bot_mass.tsv` and `PILOT_m4e_m4r.tsv`.

**Checks.**
- Standard BOT run through confidenceot with all gates = 1 equals POT `sinkhorn_log`: max |diff| 6e-12.
- The in-process M4-E reproduces the stored coupling (3e-9) and gates. The in-process M4-R reproduces the stored M4-R gates.
- The final coupling equals a fixed-gate BOT solve with the final gates, for both M4-E and M4-R: max |diff| 6e-7. The code re-solves when the gates change at the end (`_cpu_balanced.py` 460-480), so the final gates and the final coupling agree.

**A-D: Mass-F1, with M_RR / M_RJ / M_JR / M_JJ under B's gates.**

| unit | MNN gate | A standard BOT | B ConfidenceOT-BOT | C = A masked by B's gates | D fixed-gate BOT |
|---|---|---|---|---|---|
| L0 shared / lost / emerged | open | 0.844 / 0.771 / 0.769 | 0.845 / 0.775 / 0.779 | = B | = B |
| L5 shared / lost / emerged | **closed** | 0.631 / 0.606 / 0.658 | 0.120 / 0.157 / 0.086 | 0.208 / 0.259 / 0.160 | = B |
| L6 S0.25 shared / lost / emerged | open | 0.625 / 0.634 / 0.656 | identical to A (no cell rejected) | = A | = A |

- **Where B falls below A.** Only in the three L5 units, where the MNN gate is closed. B rejects 144-178 of 200 source cells and 113-148 of 200 target cells.
  - **A vs C, false rejection.** About 0.40-0.50 of Mass-F1 is lost by masking alone. M_RR of A under B's gates is only 0.06-0.10.
  - **C vs B, re-optimisation under the modified cost.** A further 0.07-0.10 is lost. M_RR falls from 0.063-0.099 (C) to 0.033-0.058 (B), and mass moves into RJ: 0.026-0.031 becomes 0.061-0.072.
  - **B vs D.** Identical: there is no gate / coupling inconsistency.
- **Where B matches A.** In the gate-open units B is equal to or slightly above A. In L6 S0.25 at N = 200 no cell is rejected at all, so Case 2 Rejection F1 is 0.
- **Preprocessing.** It is excluded as a cause here, because A uses the same base cost.
- **Limit of this pilot.** It does not reproduce the N = 5000 regime, where the MNN gate is open and the BOT leak to rejected cells is 0.064-0.082 (section 8 decomposition). At N = 200 the open units reject almost nothing, so there is no leak to measure.

**Original M4-E vs original M4-R** (same cost, c, eps, budgets):

| units | result |
|---|---|
| Gate-open units (L0, L6) | Gates, Mass-F1, blocks and Case 1 FRR are identical (L0 Case 1 FRR 0.005). One target re-entry at L0 emerged. |
| L5 (gate closed), M4-R vs M4-E | Mass-F1 0.17-0.19 vs 0.09-0.16. Rejection F1 lost 0.441 vs 0.381; emerged 0.193 vs 0.183. Case 1 FRR 0.730 vs 0.768. |
| L5, M4-R behaviour | 107-145 source cells rejected. 32-41 source and 10-16 target cells re-enter. In 2 of 3 units it does not converge (30 outer iterations, cycle detected). M_RJ is larger (0.20-0.25 vs 0.06-0.07). |

Both variants stay far below standard BOT, because the closed MNN gate dominates.

**Retained-only M4-E / M4-R: feasibility from the code (not implemented).**
- **Block-only OT.** Possible as a stand-alone wrapper using `solve_fixed_bidirectional_*` on `C[ret_s][:, ret_t]` with the original weights and `normalize_weights=False`. No production change is needed.
- **Re-entry under the current coefficients.** Both depend on rejected cells still holding mass in pi. M4-E uses `sum_j pi_ij eta_j (C_ij - c)`; M4-R uses `partner_mass_i * (cf_i - c)` and also uses partner_mass as its tie scale. Once a cell has no row, its coefficient is 0, which is treated as a tie that keeps the old gate. Rejection then becomes absorbing in both variants.
  - M4-R's counterfactual cost cf_i can still be computed from the retained-block duals.
  - But re-entry needs a new weight for rejected cells (for example the nominal mass a_i). That is a change of rule, not a reuse.
- **c.** It is reusable only as a gate threshold. It was calibrated (within-side null, 0.99) under the original model, in which rejected cells pair at c. The calibration would have to be re-run under the wrapper (same procedure, no new parameter).
- **BOT.** Retained masses are unequal, so a balanced block problem is infeasible with the original masses. It needs an explicit mass rule; renormalising to 1 would inflate M_eff and is excluded. There is no rule-free option.
- **UOT.** It can use the truncated original marginals directly.
- **Monotone descent.** Retained-only M4-E no longer minimises the original objective, because the block plan is infeasible for the original marginals. Descent of the original objective therefore cannot be claimed.
- **Behaviour.**
  - Without re-entry, the gates only ever reject: there is no oscillation, but early mistakes are irreversible.
  - With a counterfactual re-entry rule, M4-R-style cycling is expected. Original M4-R already cycles in the closed-gate L5 units.
  - All-rejected is prevented by the existing budget floor (at least 5% accepted per side).
- **What it could remove.** Retained-only can remove the RJ / JR leak by construction, but not the closed-gate failure. In this N = 200 pilot the open units show no leak, so the pilot cannot show a benefit.

## 11. ConfidenceOT-BOT vs a standard BOT when the MNN gate is open (2026-12-21; existing N = 5000 results + one local screen)

**Data.** Phase 2 N = 5000 fits with the MNN gate open. BOT marginals are exact, so the blocks follow from stored quantities: M_RJ = R_S - M_eff, M_JR = R_T - M_eff, M_JJ = 1 - R_S - R_T + M_eff. Per-fit table: `results/.../pilot_bot_mass_20261221/N5000_cotbot_blocks_per_fit.tsv` (108 ConfidenceOT-BOT fits).

**Representative units.** The filter was: gate open, ConfidenceOT-BOT Rejection F1 > 0.85, Mass-F1 below Exact BOT / Entropic BOT / moscot balanced, and RJ + JR > 0.03.
- In L5 and L6 S0.25 only one unit passes: rep101, L6 S0.25, lost. There ConfidenceOT-BOT scores 0.809, Exact BOT 0.808 and moscot balanced 0.813.
- Across all levels, three units pass.

Means over the gate-open fits:

| | Case 1 | Case 2 emerged | Case 2 lost |
|---|---|---|---|
| ConfidenceOT-BOT Mass-F1 | 0.863 | 0.867 | **0.884** |
| Exact BOT (C2, eps 0) | 0.909 | 0.874 | 0.844 |
| moscot balanced | 0.909 | 0.874 | 0.845 |
| fits where ConfidenceOT-BOT < Exact BOT | 86% | 49% | 14% |
| FN false rejection | 0.063 | 0.067 | 0.018 |
| FN retained mass sent to rejected cells | 0.064 | 0.064 | 0.083 |
| FN cross-group | 0.030 | 0.022 | 0.021 |
| RJ / JR forced by R_S != R_T (\|R_S - R_T\|) | 0.069 | 0.182 | 0.088 |
| RJ / JR not forced (min(M_RJ, M_JR)) | 0.077 | 0.059 | 0.104 |

**Without rejection (L0, Case 1).**
- ConfidenceOT-BOT rejects almost nothing: false rejection plus mass sent to rejected cells is about 0.002.
- It still loses 0.019-0.037 to cross-group transport and 0.040-0.051 to off-diagonal FP, so precision is 0.95-0.96. Its Mass-F1 is 0.954-0.968, against 0.986-0.993 for Exact BOT and 0.977-0.982 for Entropic BOT on C2 (also eps 0.1).
- The same eps = 0.1 blurs more across groups on ConfidenceOT's cosine / median-scaled cost than on the C2 cost. This is a cost-geometry x eps effect (preprocessing / cost scale), not a rejection effect.

**Upper bound, not a measurement.** If every unit of capacity lost to rejected cells instead landed correctly inside the RR block, the aggregate Mass-F1 would rise:
- Case 1 from 0.874 to at most 0.918;
- emerged from 0.872 to at most 0.920;
- lost from 0.891 to at most 0.954.

**Local N = 200 screen** (`pilot_bot_rep_20261221.py`, `PILOT_bot_rep.tsv`). There is no representative unit:
- L1 and L2 lost: gate open, 0 cells rejected (44 / 41 should be).
- L3 and L4 lost: gate closed, 159 cells rejected against 41 that should be, Rejection F1 0.41.
- L0, L5 and L6 S0.25 were run before (section 10).

The A-D comparison on a shared cost, and the hypothesis that a flat c draws mass that would otherwise be mis-matched towards rejected cells, therefore remain untested. No further N = 200 pilot was run.

## 12. Local pilot: cost floor on rejected pairs (2026-12-21; N = 200, fixed gates, mechanism only)

**Question (user).** Does forbidding rejection from lowering the transport cost reduce avoidable RJ / JR transport and improve Mass-F1?

**Cost variants.**

    Original     Ctilde = C_ij (retained x retained), c (pairs touching a rejected cell)
    Cost floor   Ctilde = delta_i eta_j C_ij + (1 - delta_i eta_j) max(C_ij, c)

**Setup.**
- The 9 local units, with BOT and UOT backbones. Each uses its own production fit's C, calibrated c, eps, lambda and marginals.
- The gates are fixed and never updated. Two gate sets: the fit's final M4-E gates, and an oracle gate (ground truth), which is diagnostic only and outside ConfidenceOT and the benchmark.
- One fixed solve per variant with confidenceot's solvers.
- Script `pilot_cost_floor_20261221.py`; TSV `results/.../pilot_bot_mass_20261221/PILOT_cost_floor.tsv`.

**Checks.**
- All 72 solves converged.
- 'Original' with the fit gates reproduces the stored M4-E coupling: max |diff| 5.8e-7 (BOT) and 1.9e-7 (UOT).
- The rebuilt cost median is within 2e-6 relative of the stored median.

**Results.**

| gate / units | result |
|---|---|
| Oracle, BOT | Avoidable RR loss min(R_S, R_T) - M_RR = 0.000 under **both** costs. RJ + JR (0.08-0.21) equals \|R_S - R_T\|, i.e. forced. Mass-F1 changes by +0.000 to +0.009. |
| Oracle, UOT | RJ + JR falls slightly (L5 lost 0.150 -> 0.125). Mass-F1 rises by +0.000 to +0.014. Total transported falls by at most 0.015. |
| Fit gates, MNN gate open (L0, L6 S0.25) | Almost no rejection, and no change with either backbone (within about 0.001). |
| Fit gates, MNN gate closed (L5; 113-178 rejected per side) | BOT: avoidable RR loss 0.061-0.072 -> 0.023-0.028, RJ + JR 0.29-0.40 -> 0.22-0.31, Mass-F1 0.09-0.16 -> 0.17-0.27. UOT: Mass-F1 0.08-0.12 -> 0.14-0.20, total transported 0.689 -> 0.639. Every value stays far below a standard BOT on the same cost (0.61-0.66). |

**Answer.**
- The cost floor never lowered Mass-F1.
- Where an avoidable leak exists, it removes most of it. In this pilot that only happens in the closed-gate L5 units, a gate-failure regime.
- With correct (oracle) rejection at N = 200 there is no avoidable leak to remove, so the floor changes nothing there.
- The regime that matters is the N = 5000 gate-open fits, with an unforced leak of about 0.08 for BOT (section 11). It is not represented at N = 200, so the floor's effect there is untested.

## 13. Local pilot: cost floor inside the iterative ConfidenceOT-BOT (2026-12-21; N = 200, BOT only, experimental wrapper)

**Wrapper.** `pilot_floor_iter_20261221.py` reproduces the library outer loop line for line. Each transport solve uses Ctilde = delta eta C + (1 - delta eta) max(C, c). The gate coefficients keep the library formulas on C and the calibrated c. No descent is claimed.

**Check.** With the original filtered cost, the wrapper reproduces the library M4-E and M4-R in all 9 units: gates identical, coupling difference 0.0.

**Output.** TSV `results/.../pilot_bot_mass_20261221/PILOT_floor_iter.tsv`.

**Units with the MNN gate open (L0, L6 S0.25).**
- Cost floor gives the same gates and Mass-F1 as the original for both M4-E and M4-R.
- In L6 S0.25 no cell is rejected by any method, so every method equals Standard BOT. In L0, all ConfidenceOT variants have Mass-F1 at or slightly above Standard BOT (0.845 / 0.775 / 0.779 vs 0.844 / 0.771 / 0.769), with Rejection F1 only 0.10-0.15.
- Exception: cost-floor M4-R in L0 emerged starts a one-cell gate cycle (30 outer iterations, not converged). The original converges in 3 iterations. The metrics are unchanged.

**Units with the MNN gate closed (L5): gate-failure regime.**

| | Case 1 | lost | emerged |
|---|---|---|---|
| Standard BOT Mass-F1 | 0.631 | 0.606 | 0.658 |
| Original M4-E: Mass-F1 / source rejected | 0.120 / 178 | 0.157 / 174 | 0.086 / 144 |
| Cost-floor M4-E: Mass-F1 / source rejected / re-entered | 0.322 / 158 / 20 | 0.345 / 163 / 11 | 0.304 / 126 / 18 |
| Original M4-R: Mass-F1 / re-entered / converged | 0.171 / 40 / no (cycle) | 0.187 / 32 / no | 0.186 / 41 / yes |
| Cost-floor M4-R: Mass-F1 / re-entered / converged | 0.180 / 15 / no (cycle) | 0.167 / 5 / no | 0.146 / 11 / yes |

- Cost-floor M4-E: Case 1 FRR 0.768 -> 0.738; Rejection F1 lost 0.381 -> 0.402, emerged 0.183 -> 0.186; slightly more target cells rejected.
- Cost-floor M4-R: Case 1 FRR 0.730 -> 0.818; Rejection F1 lost 0.441 -> 0.389.

**Answers (N = 200, pilot).**
- **Coupling or rejection accuracy?** Cost-floor M4-E changes mainly the coupling. Fewer early source rejections (10-18 cells re-enter) raise M_RR, while rejection accuracy changes little. Cost-floor M4-R does not help: more cells are rejected and Mass-F1 does not rise.
- **Fewer early M4-E rejections?** Yes, partly, in L5: 11-20 source cells are re-accepted. The units remain grossly over-rejected because the MNN gate is closed.
- **M4-R oscillation.** Re-entries fall (from 32-41 to 5-15 source cells), but the L5 cycles remain. Cost floor also starts a new one-cell cycle at L0 emerged.
- **Above Standard BOT on the same cost while keeping rejection?** Not shown.
  - In gate-open units the methods are equal (L6, no rejection) or about +0.003-0.010 (L0, where Rejection F1 is only 0.10-0.15).
  - In L5 every ConfidenceOT variant stays far below Standard BOT.
- **Bottom line.** At N = 200 the cost floor helps only in the gate-failure regime. There is no N = 200 unit where the gate is open and rejection is accurate, so it cannot be shown to help where it matters.

## 14. Local pilot: post-estimation of the effective coupling from the converged duals (2026-12-21; N = 200, BOT, fixed gates)

**What the duals allow.** Under fixed gates the balanced solver returns pi_ij = a_i b_j exp(u_i + v_j - Ctilde_ij / eps). This was checked by rebuilding pi from (a, b, u, v, Ctilde, eps): max |diff| 6e-18; the fit-gate coupling equals the stored one to 5.8e-7.
- **Reusing u and v unchanged on the retained set** gives exactly the RR block: no new information.
- **One-pass post-estimation, no iteration.** The M4-R counterfactual row distribution (`_counterfactual_losses`) restricted to retained targets gives P(j | i) = softmax_{j in R}(log b_j + v_j - C_ij / eps), and Q_ij = a_i P(j | i).
  - Q is a **semi-coupling** on the original scale. The source marginal is exact on retained sources, rejected cells are excluded, and the total equals the retained source mass.
  - The other side's marginal is **not** constrained. The target-side version is symmetric.
- Satisfying both marginals at once requires iterative rescaling, i.e. Sinkhorn. That is **Post-OT**, not post-estimation.

**Pilot.** Script `pilot_post_est_20261221.py`, TSV `results/.../pilot_bot_mass_20261221/PILOT_post_est.tsv`. Gates: the fit gates, and an oracle gate (diagnostic only). Post-OT is a retained-block balanced solve with marginals scaled to min(R_S, R_T).
- **From the side with the smaller retained mass**, the post-estimate equals the original RR block wherever that side sends nothing to rejected cells. This holds for every oracle Case 2 unit; for example lost L0 0.8522 = 0.8522 and emerged L0 0.8600 = 0.8600.
- **From the larger side**, the post-estimate pushes the forced excess |R_S - R_T| onto the other side's retained cells.
  - The total rises to 1.0 and the other side exceeds its capacity by 0.175-0.256.
  - Mass-F1 rises only through this inflation (for example oracle lost L0 0.852 -> 0.886). This is **not admissible**.
- **Where both sides leak (here only the closed-gate L5 fit gates)**, the smaller-side post-estimate moves the leaked mass back into the RR block at a capacity excess of about 0.
  - Mass-F1: Case 1 0.120 -> 0.262, lost 0.157 -> 0.320, emerged 0.086 -> 0.219. Post-OT gives 0.219, 0.283 and 0.223.
  - Cost: about 0.2-0.4 ms, against 2-4 ms for Post-OT.
- **Gate-open units (L0, L6 S0.25)**: changes are at most 0.003.

**Meaning and limits.**
- The smaller-side post-estimate is a one-sided conditional re-estimate. It is exact on that side, its total does not exceed min(R_S, R_T), and the other side's capacity is checked, not enforced.
- Its gain exists only where the retained block leaks on both sides. At N = 200 that happens only in the gate-failure regime. Its value in the N = 5000 gate-open regime (unforced leak about 0.08) is untested.

## 15. Local pilot: post-estimation from the RR block, ConfidenceOT-BOT and -UOT (2026-12-21; N = 200)

**Inputs.**
- The stored production M4-E couplings and final gates of both backbones (actual gates).
- Oracle gates, which are diagnostic only: their 'original' coupling comes from one fixed-gate solve of the M4-E transport step, as in sections 12 and 14.

**No OT is solved for the post-estimate.**
- O is the RR block.
- P_row and P_col are the row- and column-normalised O. Rows or columns without mass stay 0. They are saved as `prob_*.npz` (36 files).
- The post-estimate puts the smaller retained side's nominal mass on its conditional: a_i P_row or b_j P_col.
- UOT also gets a labelled diagnostic ('rowmass') that rescales to the mass each cell actually transported, so that it recovers only the rejected-related part.

Script `pilot_post_est_v2_20261221.py`; TSV `results/.../pilot_bot_mass_20261221/post_est_v2/PILOT_post_est_v2.tsv`. Rejection F1 and Case 1 FRR are unchanged by construction. Post-estimated Mass-F1 values sit in their own rows, with the original denominator and mass scale.

**BOT.**
- Oracle gates: the post-estimate is **identical** to the original in all 9 units, because the smaller side sends nothing to rejected cells.
- Actual gates, MNN gate open (L0, L6 S0.25): change of at most 0.002.
- Actual gates, MNN gate closed (L5): Mass-F1 rises, Case 1 0.120 -> 0.262, lost 0.157 -> 0.320, emerged 0.086 -> 0.219.
  - The recovered mass, 0.061-0.072, all comes from transport to rejected cells; relaxation contributes 0.
  - Precision is unchanged and capacity excess is 0.000-0.001.

**UOT.**
- Mass-F1 rises in every unit, by +0.10 to +0.14 with gates open or oracle (for example L0 Case 1 actual 0.732 -> 0.856, L5 lost oracle 0.556 -> 0.690). Recall goes up, precision falls slightly, and the other side exceeds its capacity by 0.003-0.035.
- **The recovered mass is almost entirely marginal relaxation** (0.21-0.36). The rejected-related part is at most 0.007 outside L5 (0.049-0.051 in L5 actual).
- The 'rowmass' diagnostic recovers only the rejected-related mass. It leaves Mass-F1 unchanged (within 0.001) except in L5 actual (0.095 -> 0.210, 0.117 -> 0.241, 0.083 -> 0.193).
- So for UOT, the post-estimate mainly re-imposes the nominal marginal that KL-UOT chose to relax. It is not a rescue of rejection leakage.

**Reading (N = 200 pilot).**
- With correct rejection, the BOT post-estimate changes nothing.
- It helps BOT only where the retained block leaks on both sides, which here happens only in the closed-gate regime.
- For UOT its gain is the reversal of marginal relaxation, which changes what the UOT readout means.

## 16. Local pilot: Post-OT refinement after ConfidenceOT rejection (2026-12-21; N = 200)

**Setup.**
- Script `pilot_post_ot_20261221.py`; TSV `results/.../pilot_bot_mass_20261221/post_ot/PILOT_post_ot.tsv`, plus row- and column-normalised matching probabilities (`prob_*.npz`).
- Stage-1 gates (actual and oracle) are kept, rejected cells are removed, and one OT is solved on the retained x retained base cost:
  - Post-BOT: marginals scaled to M_R = min(R_S, R_T).
  - Post-UOT: truncated nominal marginals with the fit's eps and lambda.
- Standard BOT and UOT use the same base cost.
- Rejection F1 and FRR of every Post-OT method equal stage 1 (asserted).
- Post-OT costs at most a few ms per unit at N = 200.

**Actual gates, MNN gate open (L0, L6 S0.25).** Every ConfidenceOT readout is within 0.004 of the original. Almost nothing is rejected, so Post-OT has nothing to change.

**Actual gates, MNN gate closed (L5).**

| | Case 1 | lost | emerged |
|---|---|---|---|
| Original CoT-BOT -> + Post-BOT | 0.120 -> 0.219 | 0.157 -> 0.283 | 0.086 -> 0.223 |
| Original CoT-UOT -> + Post-UOT | 0.095 -> 0.285 | 0.117 -> 0.332 | 0.083 -> 0.259 |

- Off-group mass rises from about 0.002 to 0.02.
- Every ConfidenceOT readout stays far below Standard BOT (0.61-0.66), because of the gate failure.

**Oracle gates.**

| | L0 lost | L0 emerged | L5 lost | L5 emerged | L6 S0.25 lost | L6 S0.25 emerged |
|---|---|---|---|---|---|---|
| Standard BOT | 0.771 | 0.769 | 0.606 | 0.658 | 0.634 | 0.656 |
| Original CoT-BOT (RR) | **0.852** | **0.860** | **0.684** | **0.688** | **0.723** | **0.686** |
| CoT-BOT + Post-BOT | 0.827 | 0.837 | 0.667 | 0.678 | 0.690 | 0.679 |
| Original CoT-UOT (RR) | 0.733 | 0.743 | 0.556 | 0.568 | 0.638 | 0.585 |
| CoT-UOT + Post-UOT | 0.749 | 0.764 | 0.585 | 0.576 | 0.648 | 0.590 |

- With correct rejection, the **original** ConfidenceOT-BOT RR readout beats Standard BOT, and Post-BOT is **lower than the original**.
  - Post-BOT has lower precision and more off-group mass (for example L0 lost 0.122 -> 0.143), because scaling the larger side down spreads its mass more evenly.
- Post-UOT raises UOT Mass-F1 only by re-adding transported mass (M_eff 0.51-0.62 -> 0.57-0.65), at lower precision.
- Case 1: all methods are equal under oracle gates (nothing is rejected).

**Answers (N = 200 pilot).**
1. Post-BOT does not improve the matching. With correct gates it is worse than the original RR readout; only in the closed-gate regime does it add back mass.
2. Post-UOT reduces UOT's effective mass loss only by transporting more mass, with lower precision.
3. UOT + Post-BOT keeps UOT's gates (its Rejection F1) and gets BOT-level mass use. Under oracle gates it is identical to BOT + Post-BOT (0.827-0.837 L0), which is still below the original ConfidenceOT-BOT readout.
4. Post-OT adds off-group mass: +0.02 in L5 actual, +0.005-0.03 under oracle gates.
5. Under oracle gates, Post-BOT beats Standard BOT in Case 2, but the original ConfidenceOT-BOT beats it by more.

**Recommendation.** Do not keep Post-OT refinement on this evidence.

## 17. Local pilot: Post-OT on the C2 standard cost (2026-12-21; N = 200; user: second stage on the baseline = C2)

**Setup.**
- Script `pilot_post_ot_c2_20261221.py`; TSV `results/.../pilot_bot_mass_20261221/post_ot_c2/PILOT_post_ot_c2.tsv`, plus `prob_*.npz`.
- Stage 1 is unchanged: the selected-configuration ConfidenceOT fits and their gates.
- Stage 2 and the Standard OT comparators use the Phase 2 C2 path (`otdb_common.coordinates(..., "C2")` + `cost_matrix`), with eps 0.1 and lambda 1 as for the Phase 2 Entropic BOT / UOT.

**Checks.** The C2 cell order matches the fits. Every Post-OT Rejection F1 and FRR equals stage 1 (asserted). Post-OT costs at most 0.04 s, and capacity excess is at most 0.011.

**Mass-F1.**

| | L0 Case 1 / lost / emerged | L5 Case 1 / lost / emerged | L6 S0.25 Case 1 / lost / emerged |
|---|---|---|---|
| Standard BOT, selected-config cost (section 16) | 0.844 / 0.771 / 0.769 | 0.631 / 0.606 / 0.658 | 0.625 / 0.634 / 0.656 |
| Standard BOT, C2 | 0.820 / 0.748 / 0.739 | 0.544 / 0.511 / 0.579 | 0.514 / 0.502 / 0.541 |
| Oracle gates: original ConfidenceOT-BOT (RR) | 0.844 / 0.852 / 0.860 | 0.631 / 0.684 / 0.688 | 0.625 / 0.723 / 0.686 |
| Oracle gates: CoT-BOT + Post-BOT on the selected cost (section 16) | 0.844 / 0.827 / 0.837 | 0.631 / 0.667 / 0.678 | 0.625 / 0.690 / 0.679 |
| Oracle gates: CoT-BOT + Post-BOT on C2 | 0.820 / 0.822 / 0.822 | 0.544 / 0.578 / 0.599 | 0.514 / 0.570 / 0.558 |
| Actual gates: CoT-BOT + Post-BOT on C2 | 0.818 / 0.750 / 0.745 | 0.197 / 0.248 / 0.203 | 0.514 / 0.502 / 0.541 |

**Findings.**
- At N = 200 with eps 0.1, the C2 cost carries more off-group mass than the selected-config cost (for example oracle L6 S0.25 lost 0.390 vs 0.280).
- Post-OT on C2 is therefore lower than both the original ConfidenceOT-BOT readout and Post-OT on the selected cost, in every case and level.
- Post-UOT on C2 behaves the same way: oracle L0 lost 0.692 against 0.733 for the original UOT readout.

Exact BOT (eps 0) on C2 was not part of this pilot.

**Recommendation.** Do not use C2 for the Post-OT stage.

## 18. Unified effective-coupling evaluation (user 2026-12-21; supersedes the mass readouts of sections 8-9 for Figure 2)

**Stopped.** Every ConfidenceOT improvement experiment (cost floor, Post-OT, dustbin, growth-aware, post-estimation). Kept unchanged: the internal screening, the selected preprocessing `ranknm512-expected|none|scale|cos|pca50`, W_full + symmetric min MNN gate, the original M4-E (M4-R diagnostic), the Phase 2 data, seeds and hyperparameters.

**Why.** Rejection F1 counted a gate-free method's cell as rejected when r < 0.5, while Mass-F1 / CMR still counted that cell's transported mass (whole coupling). moscot unbalanced rejects 91-99 % of cells from L3 on and still scored Mass-F1 0.44-0.53.

**Effective coupling, every method k:** pi_eff = diag(delta) pi diag(eta), no renormalisation, no Post-OT.

| Method | delta, eta | pi_eff from |
|---|---|---|
| ConfidenceOT M4-E (M4-R diagnostic) | native binary gates; empty block when a side retains nothing | stored retained x retained block (M4-R: stored block totals) |
| Other methods | r >= 0.5 on the common scale (the Rejection F1 rule) | stored whole-plan group mass when no cell has r < 0.5 (then pi_eff = pi exactly); otherwise a refit |

**Primary metrics.**

| Metric | Definition | Cases |
|---|---|---|
| False rejection rate | false rejections / should-retain cells, pooled over both sides (per side kept) | Case 1 |
| Rejection F1 | unchanged (stored Phase 2 values) | Case 2 (lost: source, emerged: target), Case 3 (both sides) |
| Matching accuracy | sum pi_eff 1(g_i = g_j) / sum pi_eff; no capacity clipping; N/A when sum pi_eff = 0 (never 0 or 1); defined-replicate count always reported | Case 1, Case 2 |

**Supplementary (kept in full).** Mass-F1, Mass precision, Mass recall (on pi_eff), effective transported mass, retained cell fraction per side, rejection precision / recall, the same mass metrics on the original unmasked coupling, convergence / marginal flags. Matching accuracy must be read with the effective mass and the retained fraction.

**What is exact now, and what needs a refit** (`phase2_eval_20261220/p2_eff.py`; local exact part in `results/.../out_v1/eff_local_v1/`):

| Method | fits | pi_eff |
|---|---|---|
| ConfidenceOT-UOT / -BOT, M4-E and M4-R | 4 x 144 | exact (stored block); matching accuracy = stored uncapped correct mass / block mass (max diff 2.6e-15) |
| Exact BOT, Entropic BOT, moscot balanced, moscot temporal | 4 x 144 | exact (no cell r < 0.5) |
| CINEMA-OT default | 143 / 1 | 143 exact; 1 refit (Case 3) |
| CINEMA-OT tutorial | 112 / 32 | 32 refit |
| WOT | 15 / 129 | 129 refit |
| Entropic UOT | 1 / 143 | 143 refit |
| moscot unbalanced | 0 / 144 | 144 refit |

Refit scope: **449 rows** (Case 1: 107, Case 2 lost: 112, Case 2 emerged: 104, Case 3: 126). The original plans were never stored (p2_native.py line 10). The refit reuses the Phase 2 data, seeds, preprocessing and hyperparameters (`p2_native_eff.py` = p2_native.py's `cell_mass_row.external`; Entropic UOT = p2_run.run_classical's C2 + `solve_all(("uot",))`) and checks each refit against the stored row (per-cell r, r < 0.5 label flips, whole-plan group mass). Stored Phase 2 compute for these rows: about 28,000 s; one gg node, `p2_eff.slurm`, writes `$P2/out_eff_v1` only. Bounds are never used in place of the exact values.

**Figure 2 (new version, after the refit).** a design; b Case 1 FRR; c Case 2 lost Rejection F1; d Case 2 emerged Rejection F1; e Case 3 source Rejection F1; f Case 3 target Rejection F1; g-i Matching accuracy for Case 1, Case 2 lost, Case 2 emerged. Main: L0-L5 + L6 S75/S50/S25; supplementary: all 12 settings. The current Figure 2 versions stay archived.

### 18a. Pipeline and refit scope (diagram, 2026-12-21)

```
 Phase 2 out_v1  144 units x 9 kinds = 1,296 rows (13 method rows per unit with M4-R + classical x3)
     |
     +-- ConfidenceOT (cot_uot, cot_bot), M4-E + M4-R            4 x 144 = 576 fits
     |       pi_eff = stored retained x retained block           -> exact now
     |
     +-- other methods, 9 x 144 = 1,296 fits
             |  per-cell r (common scale), any r < 0.5 ?
             |
             +-- no  : 847 fits -> pi_eff = pi, stored whole-plan group mass   -> exact now
             +-- yes : 449 fits -> plan never stored                         -> refit needed
                         Case 1 107 | Case 2 lost 112 | Case 2 emerged 104 | Case 3 126
                         minimum scope (primary + supplementary mass metrics, Cases 1-2): 323
                         Case 3 (126) only adds effective mass / unmasked mass for Case 3
                              |
                              v
             refit = same data, seeds, preprocessing, hyperparameters (p2_native_eff.py; C2 + uot)
             check vs stored row: per-cell r, r < 0.5 label flips, whole-plan group mass
                              |
                              v
             EFF_per_fit.tsv / EFF_summary_by_level.tsv (defined / pending / flagged replicate counts)
```

**Reference for Matching accuracy (not a metric, the independent coupling a b^T):** sum_S A_g B_g = 0.20 in Case 1 and Case 2 lost at every level; 0.20 (L0-L4) and 0.23 (L5, L6) in Case 2 emerged. A plan that ignores the data scores this value.

### 18b. Refit run and results (2026-12-21)

- **Job.** TACC 1257327 ran `p2_eff.slurm` on 1 gg node with 24 processes, Cases 1-2 only. It took 11 min 40 s and used 47 GB maximum RSS. All 323 refit rows finished DONE (0 FAILED / ERROR / TIMEOUT).
- **Reproduction.** Every refit reproduced its stored row:
  - per-cell r max |diff| 8.9e-16;
  - 0 label flips on either side;
  - group mass max |diff| 1.0e-16;
  - every refit Mass-F1 lies inside the earlier local bounds (323 / 323).
- **Not refitted.** The 126 Case 3 rows were not refitted. Case 3 has no matching-accuracy readout, and these rows' effective mass stays marked "refit pending".
- **Outputs.**
  - `$P2/out_eff_v1/eval/EFF_{per_fit, summary_by_level, STATUS}.tsv`, mirrored locally under `results/.../out_eff_v1/`.
  - The ConfidenceOT unmasked metrics are computed from the stored full M4-E coupling (288 / 288 fits).
- **Primary readouts: replicates defined of 468.** Case 1 accuracy 466, Case 2 lost accuracy 467, Case 2 emerged accuracy 458. FRR and Rejection F1 have all 468. The N/A fits are:
  - CINEMA-OT tutorial: 5 fits, a flagged plan that rejects every cell on one side;
  - ConfidenceOT-UOT and -BOT: 3 fits each, the rep102 L6 emerged fits with an empty block;
  - M4-R: 1 fit per backbone.
- **Read Matching accuracy with coverage.** moscot unbalanced scores Matching accuracy 1.000 at every level. From L3 on, that accuracy rests on:
  - 5-133 retained source cells;
  - an effective mass of 1e-6 to 2.5e-4;
  - Mass-F1 at most 7e-4.

  The accuracy says that the few pairs it keeps are correct. It says nothing about coverage. This is the case the coverage panels (Figure2_eff_coverage) exist for.
- **Figures.** `figure2_splatter/fig2_eff.py` writes to `out_eff_20261221/`: Figure2_eff (main, a-i), Figure2_eff_supplementary (12 settings) and Figure2_eff_coverage (effective mass and retained fraction). The earlier Figure 2 outputs are untouched.
- **Audit of the moscot unbalanced accuracy (2026-12-21, read only: no refit, no code change).** The question was why its Matching accuracy reads 1.000 at L3-L6. The audit covers 108 fits; output is in `results/.../out_eff_v1/audit_moscot_unbal_v1/`.
  - The numerator and denominator come from the same masked matrix, `Pc * outer(keep_s, keep_t)`. Both masks are applied: in every fit, M_eff is strictly below what the retained cells carry on each side. same + cross = M_eff to 1.1e-16.
  - From L3 on, no fit is exactly 1. Accuracy runs from 0.99999963724537244 to 0.99999999994251665. Exactly 1.0 occurs only in 7 L0 fits, where cross mass is 1e-20 to 1e-17.
  - moscot runs in float32 (JAX without x64). The underflowed mass is at most n·m·2^-149 = 3.5e-38.
  - There is no empty-block fallback and no label misalignment. The index is the same throughout.
  - M_should = Σ_S min(A_g, B_g) equals the frozen M* (`cmr_denominator`) to 3.3e-16 in all 1,746 fits that have a value.
  - Mechanism: the original plan moves only 0.24-0.29 of the mass, so the mean r is below 0.5. The r < 0.5 rule then leaves 5-133 source cells, and the surviving block (M_eff / M_should = 7.4e-7 to 3.4e-4) is within-group.

## 19. Final evaluation and experiment design (user 2026-12-21; supersedes the Figure 2 layout of sections 9 and 18)

### 19a. What stays

| Item | Status |
|---|---|
| Internal preprocessing selection | Kept as run: 296 configurations, 42,624 fits, selected `ranknm512-expected\|none\|scale\|cos\|pca50` (section 5). It was run with ConfidenceOT's original solver parameters (ε = 0.1, λ = 1), W_full + min MNN gate and the original within-side split calibration (acceptance 0.99). No reselection; data and seeds unchanged |
| Formal benchmark | Phase 2 as run (section 7): evaluation replicates 101-103, N = 5000, Cases 1-3, L0-L6, all methods. Primary evaluation: Rejection F1, plus Case 1 FRR |
| Matching evaluation | Unified effective coupling of section 18 (verified, section 18b audit) for every matching readout |
| Quality results | None deleted (CMR, Mass-F1, Matching accuracy, mass precision / recall, unmasked metrics) |
| Not done | No new objective, no change to ConfidenceOT's core, no cost floor / Post-OT / dustbin / growth-aware, no new metrics, no post hoc choice of a parameter version from Phase 2 results |

### 19b. Figure 2 (main) and supplementary

| Sheet | Content |
|---|---|
| Main | Benchmark design; Case 1 FRR; Case 2 lost and emerged Rejection F1; Case 3 source and target Rejection F1; a representative cell-level UMAP. Mass-F1 / CMR / matching bars are no longer main panels |
| Supplementary | CMR; Matching accuracy; Mass-F1; Mass precision and recall; relative transported mass (M_eff / M_should, M_should = M*); original vs moscot-aligned parameters; all 12 difficulty settings; internal screening heatmap; convergence and failures |

### 19c. moscot-aligned solver parameters (solver sensitivity only)

Purpose: test whether ConfidenceOT's gap to moscot in CMR, Mass-F1 and Matching accuracy depends on the fixed ε = 0.1, λ = 1. This is not a reselection. A parameter version can become the main method only through selection on the internal-selection data, never from Phase 2 results. Both the original and the aligned results are kept.

**Audit of the installed packages.** These are the versions Phase 2 ran on TACC (otdb_moscot: moscot 0.4.3, ott-jax 0.5.2, jax 0.6.2), checked against the same versions installed locally.

| Item | moscot (as run in Phase 2, `run_external.run_moscot`) | ConfidenceOT (original) |
|---|---|---|
| Objective | ⟨C,P⟩ + ε KL(P‖abᵀ) + ρ_a KL(P1‖a) + ρ_b KL(Pᵀ1‖b) (`ott` `kl_reg_cost`), ρ = ετ/(1−τ) (`ott.math.unbalanced_functions.rho`) | same form, generalized KL (`traditional_ot.unbalanced._objective`); Sinkhorn exponent λ/(λ+ε) = τ |
| Cost | squared Euclidean on moscot's X_pca, `scale_cost="mean"` → C / mean(C) | squared Euclidean on unit rows of the selected embedding / median pair scale (`02_run_pair.median_pair_scale`) |
| ε | absolute on the scaled cost (`relative_epsilon` None). Balanced: 1e-3 (package default). Unbalanced: 1e-2 (tutorial 700) | 0.1 |
| τ / λ | balanced τ = 1 (no finite λ). Unbalanced τ_a = τ_b = 0.95 → ρ = 0.19 on the mean-scaled cost | λ_a = λ_b = 1 (τ = 1/1.1 = 0.909) |
| Convergence | OTT Sinkhorn: threshold 1e-3, `max_iterations` None → OTT default 2,000, inner 10, lse_mode | tolerance 1e-4 and the package's own caps (unchanged) |

**Conversion.** moscot's cost is ConfidenceOT's cost divided by its mean, so per unit:

- ε_CoT = ε_moscot · mean(C);
- λ_CoT = ε_moscot · τ/(1−τ) · mean(C).

| Arm | ε | λ |
|---|---|---|
| ConfidenceOT-BOT original | 0.1 | unused by the balanced backbone |
| ConfidenceOT-BOT moscot-aligned (moscot balanced defaults) | 1e-3 · mean(C) | unused |
| ConfidenceOT-UOT original | 0.1 | 1 |
| ConfidenceOT-UOT moscot-aligned (moscot unbalanced, tutorial 700) | 1e-2 · mean(C) | 0.19 · mean(C) |

Only `--epsilon` and `--lambda-a/-b` change, set through `worker.fit_args` in the wrapper. The original calibration procedure re-runs inside the fit with the new values (`calibrate_confidence_cost` takes ε and λ), so c is recomputed. Unchanged: preprocessing, gate, M4-E / M4-R, cost geometry, tolerance, ground truth, metrics.

**Order.**
1. Local N = 200 pilot: `pilot_moscot_aligned_20261221.py`, 12 units (L0, L5, L6 S25 × Cases 1-3) × 4 arms. It checks that the fits run, converge and calibrate.
2. After the user's review, the N = 5000 parameter-aligned rerun of Phase 2 (rep101-103, 144 units × 2 aligned arms) goes into a new versioned directory. The job scope is stated before submission.
3. Evaluation uses the section 18 evaluator. The comparison is against the original arms and the existing moscot balanced / unbalanced results (reused, not rerun).

### 19d. N = 200 pilot results (2026-12-22; pilot only, not benchmark results, never used to choose parameters)

**Runs.**
- TACC CPU job 1257885 (gg, otdb_otbench, the Phase 2 env): 48 / 48 fits done, 0 failed, 2.5 min. Local copy in `results/.../pilot_moscot_aligned_tacc_cpu_1257885/`.
- Aligned arms at tolerance 1e-3 (user). At 1e-4, a first local run failed 3 of 6 aligned-BOT fits in calibration (`BalancedInnerSolverError`, L1 marginal error 1.26e-4 at the 20,000-iteration cap).
- GPU job 1257889 (gh-dev, env `confidenceot_20261123`, float32) is queued. It serves only the CPU / GPU consistency check, never parameter choice.

**Parameters as run.**

| Arm | ε | λ | Tolerance | c (calibrated, per unit) |
|---|---|---|---|---|
| Original BOT | 0.1 | unused (balanced) | 1e-4 | 0.786-1.243 |
| Original UOT | 0.1 | 1 | 1e-4 | 0.785-1.242 |
| Aligned BOT | 1e-3 · mean(C) = 0.00094-0.00101 | unused | 1e-3 | 0.787-1.288 |
| Aligned UOT | 1e-2 · mean(C) = 0.0094-0.0101 | 0.19 · mean(C) = 0.179-0.191 | 1e-3 | 0.772-1.269 |

Shared settings, all arms:
- Cost scale is the median of sampled pair distances (1.51-2.45); after scaling, mean(C) is 0.94-1.01 and the median is 1.
- Inner Sinkhorn cap 20,000 (calibration solves too); outer cap 30; gate tolerance 0; ConfidenceOT's package default tolerance is 1e-3.
- What the tolerance measures:
  - BOT: L1 marginal error, max of the two sides (`traditional_ot.balanced`);
  - UOT: max change of the log scalings (`traditional_ot.unbalanced`).
- Calibration: within-side split null, acceptance 0.99, grid 5.
- Inner iterations used (total per fit): original BOT 6-29, original UOT 48-97, aligned BOT 542-3,997, aligned UOT 77-171.

**Convergence and validity.**
- In all 48 fits: inner and outer converged, feasible c found, M4-E calibration clean.
- `calibration_m4e_inference_valid` is True in 3 / 4 / 7 / 7 of 12 fits (original BOT / original UOT / aligned BOT / aligned UOT). Phase 2 at N = 5000: 106 / 144 (BOT) and 104 / 144 (UOT).
- It is False when the held-out M4-R validation's average raw acceptance falls short of 0.99 (`calibration.py`: `m4e_inference_valid = feasible and m4e_clean and validation_aggregate_valid`).
- The earlier pilot readout read non-existent run.json keys (NaN); fixed in 716431d.

**Tolerance fairness.**

| Comparison | Max coupling diff | Gate flips | Max diff in c | Max diff in F1 |
|---|---|---|---|---|
| Original arms, 1e-3 vs 1e-4 (local control, 24 fits) | 9.1e-4 | 2 / 6,840 cells | 3.6e-4 | 0.011 |
| Aligned UOT, 1e-4 vs 1e-3 (8 units) | 5.4e-6 | 0 | — | — |
| Aligned BOT, 1e-4 vs 1e-3 (4 units) | 5.0e-3 | 3 / 400 cells in one unit | — | — |

- At 1e-4, 3 aligned-BOT units do not converge within the cap.
- Local vs TACC CPU at the same tolerance: original couplings ≤ 4.6e-7, 0 flips.

**Case 3 F1 drop under aligned ε (L5, BOT, 0.94 → 0.48).**
- The gate retains a cell when its conditional expected cost Σ_j T_ij C_ij (`decision_cost`) is ≤ c.
- At ε = 0.1 on a median-1 cost, the conditional plan is close to uniform. The decision cost then sits near the average cost: median 1.008 for Case 3 source cells, vs mean C 1.006. It exceeds c (0.890) for 89% of cells.
- At ε ≈ 1e-3, the plan concentrates near the nearest neighbours: median 0.836, against a nearest-neighbour median of 0.816. Only 32% of cells exceed c (0.882, almost unchanged).
- In this geometry, only 4-9% of the disjoint cells have a nearest cross-side neighbour above c.
- The same shift happens to cells that should be kept. In L5 Case 1, source decision-cost medians are 0.985 vs 0.722, so 89% vs 38% exceed c (FRR 0.77 vs 0.32).
- At L5, N = 200, both arms reject shared and disjoint cells at almost the same rate: 0.89 / 0.89 original, 0.38 / 0.32 aligned. The original's high Case 3 F1 comes from the entropic blur raising every cell's decision cost, not from separating disjoint from shared cells.
- Case 3 has no negatives, so its Rejection F1 rewards rejecting everything; read it together with Case 1 FRR.
- N = 200, one replicate. At N = 5000 the original arm's L5 Case 1 FRR is 0.19 (ConfidenceOT-UOT), so the pilot does not predict the N = 5000 result.

### 19e. Final figure set and N = 5000 aligned run (2026-12-23)

**Frozen figures.**
- Figure 2: rejection only (a design; b-f FRR / Rejection F1; g UMAP case study).
- Supplementary Figure 1: internal screening.
- Supplementary Figure 2: capacity-adjusted Matching accuracy.
- Supplementary Figure 3: OT parameter sensitivity.

Definitions and caption notes are in `figure2_splatter/FIGURE2_FINAL_METHODS_METRICS.md` section 9. CMR, Mass-F1, Mass recall and transported mass stay in the tables only.

**N = 5000 moscot-aligned run.**
- Runner: `p2_aligned.py` (288 rows = 144 units × aligned BOT / UOT, reading `out_v1` read-only). Output: `$P2/out_aligned_v1/`.
- GPU on gh, env `confidenceot_20261123`, float32.
- Array 1258058 (submitted 12-22 00:33, started after about 12 h in the queue): every task failed within 10 s with `ModuleNotFoundError: worker`, before any row ran.
- Fix 38494d9 imports gate_diag before worker. It was checked on the login node, then resubmitted as array 1263814 (15 jobs, 4 processes per node).

**CPU / GPU consistency (N = 200 pilot, 48 fits, TACC CPU 1257885 vs GPU 1257889).**
- All 48 GPU fits converged.
- Coordinate hashes differ: the GPU env has newer numpy / sklearn / scanpy. Cost scale differs by ≤ 8.6e-5 and c by ≤ 3.9e-5.
- Coupling max diff: original arms ≤ 4.6e-7; aligned UOT ≤ 5.4e-6; aligned BOT ≤ 1.2e-4.
- Gate flips: 0 / 3,420 cells except aligned BOT (2 / 3,420).
- Max |ΔF1| 0.0033, |ΔFRR| 0.0054, |ΔCMR| 1.3e-5.
- `calibration_m4e_inference_valid` differs in 1 aligned-BOT fit (L6 Case 1), a flag near its 0.99 threshold. The fit is kept and flagged.
- Table: `results/.../pilot_moscot_aligned_tacc_gpu_1257889/CPU_GPU_consistency.tsv`.
- **Aligned N = 5000 run 1263814 (2026-12-24).** All 15 tasks COMPLETED, 1 h 44 min - 2 h 25 min each.
  - 284 / 288 rows DONE.
  - 4 rows ERROR, 2 units × (BOT, UOT): L4 rep101 emerged and L6 S50 rep103 emerged. The runner's geometry check stopped them: the cost median rebuilt in the GPU env differs from the stored Phase 2 fit by 1.2e-3 and 4.6e-3 relative (limit 1e-3).
- **Geometry of the 284 DONE rows vs Phase 2** (`out_aligned_v1/GEOMETRY_CHECK.tsv`):
  - MNN gate decision identical in 284 / 284;
  - coordinates never bit-identical (GPU env packages);
  - anchor count identical in 236 / 284 rows; a few anchors different in 48 rows = 24 units (BOT and UOT rows share the geometry);
  - cost-median relative difference: median 2.5e-7, max 8.6e-4.

  The aligned-vs-default comparison therefore also carries a small environment difference in the MNN correction. Resolved 2026-12-28 by the geometry check below.
- **Geometry check (user 2026-12-28; no full rerun, thresholds unchanged).** `p2_geom.py` (17fbd58), `$P2/geomcheck_20261228/`.
  - Job 1284991 (gg) rebuilds the geometry of 26 units (the 24 anchor-differing units and the 2 stopped units) in the Phase 2 env. Hash-checked against the stored record, these are the frozen Phase 2 coordinates.
  - It also rebuilds the same 26 units in the GPU env, then compares: weighted coordinates before the MNN correction, the MNN evidence (anchors, shift), the correction and the corrected target, and the full cost matrix (max / relative Frobenius / nearest-neighbour agreement).
  - Job 1284993 (gh, after 1284991) fits on the frozen geometry with the moscot-aligned parameters unchanged:
    1. the 4 stopped rows, into `out_aligned_v1` (their ERROR kept as `ERROR_geometry_check_20261224`);
    2. a controlled comparison of 3 units × BOT / UOT, into `out_aligned_geomcheck_v1`. The units are the largest relative cost differences among the 24, a rule fixed before any gate or metric was seen. The comparison is against the GPU-env fits of 1263814.
- **Geometry check result (2026-12-28).**
  - 1284991: the P-env dump reproduces the stored hashes, gates and anchors in all 26 units. The GPU-env rebuild differs by cost rel. Frobenius 7e-7 - 3.4e-3, driven by MNN anchors and shift.
  - 1284993: the 4 stopped rows are DONE on the frozen coordinates, so `out_aligned_v1` has 288 / 288 rows.
  - Controlled 6 fits, P vs G: ≤ 3 gate flips per side, |ΔF1| ≤ 0.0014, |ΔFRR| ≤ 7.5e-4, |ΔMatching accuracy| ≤ 5e-4, flags identical. No material effect, so the 284 GPU-env rows stand.
  - Supplementary Figure 3 is drawn (`figure2_splatter/out_set_20261228/`); results are in the report, section 11.
- **WOT (user 2026-12-28).** The authors' preprocessing, including the 15,000-UMI downsampling, is kept and recorded in Methods. No refit.

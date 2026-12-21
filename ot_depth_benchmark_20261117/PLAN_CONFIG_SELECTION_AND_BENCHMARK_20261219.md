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

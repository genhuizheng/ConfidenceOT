# Growth-aware ConfidenceOT: four approaches (2026-12-03)

User 2026-12-03: put a growth rate into ConfidenceOT, four approaches; do not change `src/`, use a new file.
Code: `growth_confidenceot.py` in this folder (approaches); `growth_worker.py` (TACC runner). It is a wrapper around the public API (`ConfidenceOT.fit(...,
source_weights=...)`, `_cpu_uot.refit_post_selection_uot`), and nothing in `src/` is edited.

## Why

- **WOT asks "how much".** Schiebinger et al., Cell 2019 ([PMC6402800](https://pmc.ncbi.nlm.nih.gov/articles/PMC6402800/)) assume that every cell has a counterpart.
  - A difference in quantity is explained by growth, `g_i = exp((beta_i - delta_i) dt)`.
  - The source marginal becomes `a~_i = a_i g_i`, and the KL terms absorb what is left over.
- **ConfidenceOT asks "is there one".** For each cell it asks whether any counterpart exists, as a calibrated binary gate.
- **The two can be confused.**
  - Under WOT, a population that is absent from the target can only appear as death.
  - Under ConfidenceOT, a population that grew fast can appear as having no counterpart.
  - Our applications already show proliferation leaking into the rejection decision:
    - sciPlex2: the gate removes cycling vehicle cells.
    - Watermelon: about half of the cycling persisters have no day-7 counterpart.
    - Cycling x CNV factorial: removing non-G1 cells takes E2F and G2M out.
- **Intended division of labour:**
  - growth explains quantity;
  - the gate decides support (whether a counterpart exists);
  - the coupling pairs cells within that support.

## Growth estimate (shared by A-D)

- **Scores.** `signature_score` computes, per cell, the mean z-scored log expression of a proliferation set and of an apoptosis set.
  - Source and target are scored together, so both sides share one scale.
  - A set with fewer than 5 genes present is an error.
  - This follows WOT's `mean_z_score` (`wot/gene_set_scores.py`): z over the cells passed in, zero-sd genes set to 0, clip at ±5, mean over the set.
  - Gene sets (user 2026-12-03): WOT's own lists, `Cell.cycle` and `Apoptosis` from the WOT tutorial's `data/gene_sets.gmx`.
  - Symbols are matched case-insensitively, because WOT's lists are mouse symbols and the Quinn data are human.
  - Expression: log1p(counts per 10,000) of the unit's raw counts. This is our choice; the WOT tutorial scored its own normalised matrix.
- **Rates.** `RateCurve` is WOT's `gen_logistic`, `rate_min + (rate_max - rate_min) / (1 + exp(-(4/width)(s - center)))`.
  - The defaults are WOT's (user 2026-12-03), from Notebook-2: birth max 1.7, min 0.3, center 0.25, width 0.5; death max 1.7, min 0.3, center 0.1, width 0.2.
  - WOT set these for its reprogramming data, where cells double every 9 to 60 hours.
- **dt.** The CRISPR lineage units are snapshots with no real time, so they use the dt = 1 convention (user 2026-12-03): `g = exp(beta - delta)`, in the curves' own unit.
- **Normalisation.** The solver renormalises weights to sum 1, so only relative growth between source cells enters.

## The four approaches

| | Where growth enters | Gate | Coupling | Calibration |
|---|---|---|---|---|
| **A prior** | source marginal, fixed from signatures | sees g | sees g | frozen v3 unchanged (within-side nulls have dt = 0, so g = 1) |
| **B learned** | WOT's growth iterations (`growth_iters = 3`): fit, then `g_hat_i = g_i * row_mass_i / a~_i` on retained cells (rejected cells keep g0), refit; 2 updates and 3 fits, w = 1 | sees g | sees g | as A |
| **C post-gate** | only in the refit of KL-UOT on the retained endpoints | the production gate, unchanged | sees g | as production |
| **D geometry to mass** | proliferation / apoptosis scores regressed out of the joint embedding (`regress_out`, no cell removed); cost rebuilt; then A | sees g, on the new cost | sees g | **re-run**: the cost changes, so the frozen protocol is applied to the new cost |

What each approach tests:
- **A:** does a growth prior alone keep fast-growing populations from being rejected, and change the pairing?
- **B:** WOT-style refinement.
  - Risk: g_hat moves the input marginal towards the fitted one, which in effect weakens lambda_a. It is reported per round (`history`).
- **C:** separates the two questions completely. The gates equal today's, so every existing rejection result stands, and only the pairing changes.
- **D:** keeps the proliferation programme out of the geometry, so that a cycling cell is not "far" from everything.
  - Risk: if proliferation coincides with a real population (for example, the population that grew), regressing it out erases that population's identity.
  - The synthetic smoke test shows this: its score is the population label, and D then rejects 9% / 29% of the cells in a case where nothing is missing.
  - D needs a check that the scores are not a population label.

## Smoke test (synthetic, oracle g; mechanism only)

- **Setup.** Two shared populations, nothing missing.
  - Population 1 makes up 0.5 of the source and 0.75 of the target, and g is 3x for population 1.
- **Readout.** The share of mass that comes from population 1:

| | Share from population 1 |
|---|---|
| baseline | 0.634 |
| A | 0.756 |
| B | 0.758 |
| C | 0.758 |

- **Rejection.** Baseline, A, B and C reject nothing, or close to nothing.
- **D** is the failure case described above.
- **Not evidence.** The g here is the truth.

## Evaluation plan (protocol readouts only; nothing selected by a result)

1. **Splatter L5** (all shared; target proportions 40/25/15/12/8 against a source of 20 each) is a pure growth scenario.
   - Run A-D with an oracle g (the true group ratio) and with a noisy oracle, at the frozen calibration.
   - Read out all-shared false rejection and the existing L5 F1.
   - This tests the mechanism only. Splatter has no proliferation genes, so a signature g cannot be tested there.
2. **Time-course applications with a real dt:** Schiebinger (WOT's own data), Watermelon, França, zebrafish, LTL331, LARRY.
   - Each uses its existing readouts.
   - Expected change: fewer cycling cells rejected.
3. **CRISPR lineage units** (user 2026-12-03, dt = 1). KP-Tracer + Quinn, 113 units, keys l5best (`ranknm256-midrank|none|scale|cos|pca50`) and logcpm_pca (`logcpm|none|noscale|sqeuc|pca30`).
   - Readout: the existing same-clade overlap (`10_score_arms.py`) and the clade-flow figures (`20_cot_clade_flow.py`), with each arm root as an `--arm`.
   - Runner: `growth_worker.py`, `growth_workers.slurm`, `submit_growth.sh`.

A-D and the baseline are all reported. No version is chosen by a result.

## TACC runner (`growth_worker.py`)

- It imports `realdata_benchmark/v3_grid/worker.py` and runs its `main()`, with `run_row` replaced. Worklist, claims, slots and markers are unchanged.
- It loads `cancer_metastasis/02_run_pair.py` privately and replaces the name `ConfidenceOT` in that module only. The calibration (`confidenceot.calibration`) is untouched, so every arm uses the production rejection cost.
- **Mode abc**, root `baseline/`.
  - The production fit is unchanged; compare it with the 2026-11-23 rna rows as a sanity check.
  - On the same M4-E cost, A, B and C are fitted and written to `A/`, `B/` and `C/` in the `rows/<unit>/<key>/<config>/` layout that the scorers read.
  - C's gate equals the production gate; this was checked locally.
- **Mode d**, root `D/`.
  - Scores are regressed out of the corrected joint coordinates. The within-side null recalibrates the new cost.
  - Every fit takes g.
- The cell order of 02_run_pair is checked against the unit's order. If it differs, the arm is discarded and the row fails.
- Per row, `growth_cells.csv.gz` holds every cell's scores, rates and g. `growth.json` holds the matched gene counts.
- Local mechanics test, one Splatter N = 200 row with placeholder gene sets: both modes ran.

## Open decisions (user)

- dt per time-course application.
- Whether to run the Splatter L5 oracle check first.

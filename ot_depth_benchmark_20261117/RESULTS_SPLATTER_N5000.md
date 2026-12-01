# Splatter N = 5,000: S1 / S2 / S2b and the external methods (results 2026-11-30)

## What was run

- **S1 / S2 / S2b at N = 5,000 per side** (user request 2026-11-23): the PLAN.md design unchanged (S1 native, S2 conflict /
  aligned / global arms on L0_matched, S2b the same arms on L1-L5, A4, A5; f ∈ {1, 0.5, 0.25, 0.1}), cost families C1-C4,
  seven solvers (independent, exact OT, entropic balanced OT, entropic UOT, partial OT m 0.8, ConfidenceOT M4-E with the
  UOT and the balanced backbone). Units: the paired Splatter N = 5,000 root, replicates 1-3 (N = 200: 1-8). TACC job
  1176013_[0-5], environment `confidenceot_20261123`, repository 8526258 (partial OT iteration cap, PLAN post-hoc
  2026-11-27). 1,536 / 1,536 rows SUCCESS, 10,752 fits, all status ok.
- **External methods on the 60 v3 units** (PLAN section "External OT methods"): 590 / 600 rows SUCCESS (jobs 1164779,
  1164780, 1176012). Missing: 10 `cinemaot_tutorial` rows, all on `populations_disjoint` pairs; they ran past the 6 h
  (1164779) and 4 h (1176012) limits twice without finishing, while the other 50 tutorial rows took 12-24 s. The
  package's Sinkhorn-Knopp is capped at 1,000 iterations, so the time is most likely spent in the PLAN's declared
  log-domain substitution (POT epsilon scaling, `numItermax` 100,000, regularisation 1e-5 x confounders, 5,000 x 5,000),
  which starts only when the package returns NaN; not yet confirmed.

Script `summarize_n5000.py`; tables in `results/ot_depth_benchmark_20261117/n5000_tacc_20261130/tables/`. Metrics are
the PLAN's (section "Splatter metrics" and the external Scoring list); means over replicates. N = 200 columns are the local
results' means of the same metric (different simulations, so means only). ConfidenceOT's full coupling carries uniform
mass on rejected rows, so it is read by `false_asserted_share` on the retained x retained block with its rejected
fractions (RESULTS_SPLATTER.md, "ConfidenceOT readout").

## S1: same population, different depth (L1_depth all_shared, target depth about 0.52x)

| Cost | correct_mass exact / entropic bal. / UOT / partial (N = 200) | depth_corr_count_within exact / entropic / UOT / partial (N = 200) |
|---|---|---|
| C1 | 0.983 / 0.942 / 0.952 / 0.999 (0.886 / 0.708 / 0.720 / 0.960) | 0.328 / 0.088 / 0.087 / 0.316 (0.140 / 0.063 / 0.063 / 0.119) |
| C2 | 0.988 / 0.965 / 0.969 / 1.000 (0.911 / 0.681 / 0.684 / 0.984) | 0.287 / 0.052 / 0.050 / 0.254 (0.163 / 0.067 / 0.051 / 0.194) |
| C3 | 0.988 / 0.978 / 0.987 / 1.000 (0.928 / 0.874 / 0.901 / 0.999) | 0.079 / 0.012 / 0.012 / 0.058 (0.066 / 0.030 / 0.031 / 0.080) |
| C4 | 0.988 / 0.984 / 0.993 / 1.000 (0.926 / 0.872 / 0.901 / 1.000) | 0.422 / 0.090 / 0.089 / 0.388 (0.223 / 0.088 / 0.089 / 0.245) |

Independent coupling: correct 0.200, depth correlation 0; η² of depth by group ≤ 0.001.

- Group assignment is better at N = 5,000 than at N = 200 for every solver and cost.
- Within the correct group, the coupling prefers depth-similar partners. Exact and partial OT do this at 0.16-0.59 over the
  eight all_shared levels on C1 / C2 / C4, about twice their N = 200 value. Entropic solvers stay at 0.03-0.22. C3 is the
  lowest for every solver (≤ 0.15).
- depth_gap_ratio is 0.997-1.000 everywhere: the global side shift dominates |Δ log10 nCount|, so this metric does not
  separate solvers here.

## S2 / S2b: biology vs depth in conflict

L0_matched conflict arm (target Group1/2 thinned by f), Group1/2 source mass to the correct group / to wrong
depth-similar groups (independent 0.2 / 0.6):

| Cost, f = 0.1 | Exact | Entropic bal. | UOT | Partial | N = 200 UOT |
|---|---|---|---|---|---|
| C1 | 0.979 / 0.014 | 0.944 / 0.021 | 0.944 / 0.025 | 0.989 / 0.011 | 0.755 / 0.108 |
| C2 | 0.987 / 0.013 | 0.951 / 0.042 | 0.718 / 0.278 | 0.982 / 0.018 | 0.081 / 0.918 |
| C3 | 0.992 / 0.005 | 0.960 / 0.017 | 0.962 / 0.016 | 1.000 / 0.000 | 0.906 / 0.040 |
| C4 | 0.988 / 0.011 | 0.946 / 0.021 | 0.932 / 0.037 | 0.996 / 0.004 | 0.854 / 0.064 |

- The N = 200 C2 + UOT collapse (0.08 correct) is much weaker at N = 5,000 but not gone. In S2b conflict at f = 0.1,
  C2 UOT gets 0.39-0.61 correct at L1-L5 / A4 / A5, against 0.60-0.79 for entropic balanced OT (N = 200: 0.01-0.29 vs
  0.48-0.53).
- C1 at S2b conflict f = 0.1: UOT 0.78-0.91, entropic balanced 0.84-0.93, exact 0.96-0.99. C3: UOT 0.85-0.93, balanced
  0.86-0.94.
- Aligned arm f = 0.1: C2 UOT 0.69-0.82 vs balanced 0.76-0.91 (N = 200: 0.18-0.50 vs 0.63-0.66); C1 / C3 / C4 balanced
  and UOT within 0.06 of each other.
- ConfidenceOT in the L0 conflict arm, f = 0.1: the gate rejects the Group1/2 cells instead of matching them wrongly.
  - Rejected shared source / target: C4 0.39 / 0.40 (2 of 5 groups), C1 0.20 / 0.17, C3 0.12 / 0.16, C2 0 / 0.05.
  - False asserted share on the retained block: 0.001-0.004 on C1 / C4, 0.011-0.016 on C3, 0.04-0.10 on C2.
  - The full-coupling correct share (C4 0.29) is the rejected cells' uniform rows. It is not a matching to depth-similar
    groups.
- ConfidenceOT in the global arm (whole target thinned, f = 0.1) at L1-L5 / A4 / A5, rejected source:
  - C1: 0.90-1.00, asserted mass ≤ 0.007. This is the depth-driven reject-all reported at N = 200, and it persists at
    N = 5,000.
  - C2: 0.00-0.86, with false asserted share 0.45-0.61.
  - C3 / C4: 0-1 depending on the replicate.

## S1: unmatched populations

- UOT transports 0.53-0.65 of an unmatched population's marginal mass at every level and cost (N = 200 similar).
- Partial OT transports 0.00-0.10 at L0-L3 (except C2 emerged at L2 / L3: 0.24-0.26), rising to 0.17-0.70 at L5 / A5.
- ConfidenceOT gate (UOT backbone), rejected fraction unmatched / shared:
  - population_lost, C1: 0.99-1.00 / 0.00-0.05 at every level (N = 200: 0.27-0.84 / ≤ 0.06).
  - population_lost, C3 / C4: 1.00 / up to 0.29-0.30 at L5.
  - population_lost, C2: 0.38-1.00 (N = 200: 0.00-0.01).
  - population_emerged, C1: 0.91-0.99 / 0.00-0.21 (L5 0.21).
  - population_emerged, C4: 1.00 / up to 0.44 (L5).
  - population_emerged, C3 at L5: rejects nothing on the target side.
  - The balanced backbone gives the same pattern; at L5 it rejects more shared cells.
- Gate depth dependence among shared cells (Spearman log nCount vs rejected, UOT backbone): source −0.44 to 0.05, target
  −0.47 to −0.01. Shallow target cells are rejected more on every cost: C1 −0.05 to −0.32, C3 −0.01 to −0.20, C4 −0.12 to
  −0.47.

## External methods (60 v3 units, each with its authors' preprocessing)

Couplings, Case 1 (all shared) over L1-L5:

| Method | correct_mass | depth_corr_count_within |
|---|---|---|
| wot | 0.86-1.00 | 0.00-0.02 |
| moscot_bal | 0.74-1.00 | 0.52-0.72 |
| moscot_unbal | 0.99-1.00 | 0.49-0.69 |
| moscot_temporal | 0.74-1.00 | 0.59-0.77 |
| cinemaot_tutorial (50 / 60 rows) | 0.64-0.94 | 0.07-0.46 |
| cinemaot_default | 0.22-0.29 (independent 0.20) | 0.00-0.09 |

Unmatched signal (AUROC of 1 − relative row / column mass; Case 2, L1-L5):

| Method | source unmatched | target unmatched | relative mass unmatched / shared |
|---|---|---|---|
| wot | 0.86-1.00 | 0.62-1.00 | source 0.43-0.66 / 1.09-1.14; target 0.99-1.00 / 1.00 |
| moscot_unbal | 0.98-1.00 | 0.74-0.97 | 0.12-0.53 / 1.04-1.22 |
| cinemaotw (weights) | 0.94-0.98 | not defined | |
| moscot_bal / temporal, cinemaot | 0.09-0.68 | 0.40-0.51 | 1 / 1 (balanced marginals) |

WOT's target-side AUROC comes from column masses within 1% of the marginal (growth acts on rows only).

Maps (CellOT, OT-CFM, SB-CFM), each source cell read by its nearest target cell:
- Correct-group share: the no-transport baseline already reaches 0.90-1.00 at L1-L5. At L5 the maps fall below it
  (CellOT 0.80, OT-CFM 0.79, SB-CFM 0.76).
- Depth correlation of the nearest target cell: for OT-CFM / SB-CFM it equals the mean-shift baseline (0.68-0.93), so it
  belongs to their sqrt-PCA5 space, not to the map. CellOT: 0.08-0.15, the same as its baselines.
- CellOT training converged on every unit (autoencoder loss 0.61 → 0.11, CellOT evaluation MMD 0.48 → 0.008).
- No CINEMA-OT row needed the log-domain substitution among the 110 finished unweighted rows.

## Not done yet

- The 10 missing `cinemaot_tutorial` disjoint rows (cause above, not confirmed).
- ConfidenceOT's coupling metrics from the saved v3-grid couplings on the same 60 units (PLAN External methods, Scoring,
  last item). Its gate readout is in RESULTS_BOT_UOT_GRID.md.
- Figures (one panel per file).

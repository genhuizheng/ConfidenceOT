# Splatter N = 5,000: S1 / S2 / S2b and the external methods (results 2026-11-30)

ConfidenceOT has two versions, reported separately throughout and never merged:
- **ConfidenceOT-BOT**: balanced-OT backbone. Solver key `confidenceot_bot`; v3 grid `v3_grid_bot_20261118`.
- **ConfidenceOT-UOT**: unbalanced-OT backbone. Solver key `confidenceot`; v3 grid `v3_grid_20261104`.

Their gate-free counterparts are **BOT** (entropic balanced OT, `sinkhorn`) and **UOT** (entropic KL-UOT, `uot`).
**Exact BOT** (`emd`, ε = 0) is the reference. Where earlier text in this study says only "ConfidenceOT", it meant the
UOT variant.

## Figure 2 summary (ConfidenceOT presentation)

Splatter, 5,000 cells per side, 60 units (L1-L5 x 4 scenarios x 3 simulations), main configuration C1. The main version
is ConfidenceOT-UOT; ConfidenceOT-BOT is shown beside it.
- **Rejection F1** (unmatched population, cell level):
  - ConfidenceOT-UOT 0.902 mean over L1-L5 (0.94-0.98 at L1-L4, 0.68 at L5 with imbalance);
  - ConfidenceOT-BOT 0.894 (0.94-0.98, 0.63);
  - reject-all reference 0.24-0.33.
  - Plain BOT / UOT and external couplings (WOT, moscot, CINEMA-OT) make no rejection decision: F1 = 0.
- **Matching on retained cells:**
  - 0.93-0.97 at every level with a population unmatched (balanced OT ≤ 0.80, UOT 0.74-0.82);
  - false asserted mass 0 on disjoint populations, where every external coupling links different groups.
- **Depth:**
  - within-group depth correlation on retained cells 0.05-0.10 (moscot 0.49-0.77, exact BOT 0.27);
  - wrong depth-similar matching under a depth-biology conflict is rejected rather than asserted (false asserted share
    ≤ 0.004 on C1).
- **Cost of rejection:** false rejection of shared cells is ≤ 0.04 at L1-L4 but 0.15-0.27 at L5. A uniformly ten-fold
  shallower target is rejected almost entirely (C1, both versions).

Panels:
- `G_case2_f1_eff_C1` (F1);
- `F1_matching_retained_population_lost_C1` (matching);
- `E1` / `E2` / `E3` (external);
- `D3_gate_global_f0.1_COT-UOT` (the failure mode).

## All methods x scenarios x L0-L5 (user 2026-11-30)

Full numerical tables: `tables/COMPARE_ALL.md` (`compare_all_methods_n5000.py`). Covered: exact BOT, BOT, UOT,
ConfidenceOT-BOT, ConfidenceOT-UOT (C1, L0-L5) and WOT, moscot x 3, CINEMA-OT x 2, CINEMA-OTW (authors' settings, L1-L5;
L0 not run). The categories are kept apart:
- A, matching quality: correct share on the method's support, transported mass, wrong-group mass;
- B, rejection F1: only for methods with a rejection output; the others are "no rejection output", not F1 = 0.

Convergence and validity flags are secondary:
- moscot balanced / temporal: not converged on 13 rows each, all finite. Population-level marginal deviation median
  0.2%, max 4.7%.
- CINEMA-OT tutorial: 10 disjoint rows are a numerical failure (the package solver returned NaN). In finished rows its
  population-level marginal deviation is median 5%, max 29%.
- No NaN / Inf anywhere else.

## Primary metric: Rejection F1, and the main version (user 2026-11-30)

The core metric is the protocol's Case 2 Rejection F1 (effective readout, `summarize_local.py`). It is shown with its
fixed companions: Case 1 FRR, Case 3 unmatched recall and false asserted mass, and the reference F1 of rejecting every
cell. Gate-free solvers (exact BOT, BOT, UOT, external couplings) output no rejection and have no F1. Their unmatched
signal is the threshold-free AUROC of the external-method scoring. Source: the two v3 grids, 60 units, C1
(`tables/F1_PRIMARY_C1C3C4.tsv`, `F1_PRIMARY_mean_L1L5.tsv`; panels `G_*`).

| Level | ConfidenceOT-UOT F1 / Case 1 FRR | ConfidenceOT-BOT F1 / Case 1 FRR | reject-all F1 |
|---|---|---|---|
| L1 | 0.963 / 0.018 | 0.964 / 0.018 | 0.334 |
| L2 | 0.958 / 0.019 | 0.958 / 0.018 | 0.333 |
| L3 | 0.979 / 0.002 | 0.980 / 0.002 | 0.333 |
| L4 | 0.936 / 0.026 | 0.941 / 0.019 | 0.333 |
| L5 | 0.675 / 0.146 | 0.627 / 0.211 | 0.238 |
| mean L1-L5 | 0.902 / 0.042 | 0.894 / 0.054 | |

Case 3 recall is 0.975-1.000 and false asserted mass 0 for both versions at every level.

**Main version: ConfidenceOT-UOT. ConfidenceOT-BOT is shown next to it.**
- The decision follows the primary metric on the main configuration C1:
  - mean F1 0.902 vs 0.894;
  - worst-level F1 0.675 vs 0.627.
- ConfidenceOT-BOT is ahead by ≤ 0.005 only without population imbalance (L1-L4). Over the 296 configurations it has
  the higher F1 in 70-90% of them at L1-L4 (median +0.002-0.003), but in 13% at L5 (median −0.024).
- On C3 / C4, ConfidenceOT-BOT has the higher mean F1 (0.844 vs 0.838; 0.842 vs 0.826), while ConfidenceOT-UOT keeps
  the higher worst-level F1 (0.391 vs 0.376; 0.451 vs 0.445).
- On the 60 units, ConfidenceOT-UOT has:
  - lower false rejection (source 0.016 vs 0.034 when all populations are shared);
  - less false asserted mass (0.023-0.035 vs 0.033-0.050);
  - a mass-based unmatched signal (AUROC source 0.91, target 0.82). A balanced plan moves every cell's full mass, so
    ConfidenceOT-BOT has none: the AUROC is not applicable.

Supporting metrics (defined before these runs, read for both versions):
- matching accuracy on the retained support;
- false asserted mass (the disjoint readout);
- rejection recall / false rejection.
Against the gate-free methods on the same units these favour both versions: for example, retained-support accuracy
0.95-0.96 vs 0.74-0.81 when a population is absent (C1). Every metric is reported whatever its direction; the costs
are in "Limitations".

## Audit: what exists for each version (2026-11-30)

Implementation (`otdb_common.solve_all` / `confidenceot_fit`):
- Both variants run the same M4-E fit with the within-side split null, acceptance 0.99, ε 0.1, λ 1.
- They differ only in `backbone` ("balanced" vs "uot"), and the generator state is copied so both draw the same
  calibration subsample and nulls.
- BOT is POT `sinkhorn_log` at the same ε.
- UOT is the repository's log-domain KL-UOT with every cell open, i.e. the ConfidenceOT-UOT backbone without the gate.

Outputs (`tables/AUDIT_solver_inventory.tsv`; fits with status ok):

| Output | Exact BOT | BOT | UOT | ConfidenceOT-BOT | ConfidenceOT-UOT |
|---|---|---|---|---|---|
| N = 5,000 S1, C1-C4 (8 levels x 4 cases x 3 replicates) | 96 / cost | 96 | 96 | 96 | 96 |
| N = 5,000 S2 + S2b, C1-C4 (8 levels x 3 arms x 4 f x 3 replicates) | 288 / cost | 288 | 288 | 288 | 288 |
| N = 200 S1, C1-C4 (x 8 replicates) | 256 / cost | 256 | 256 | 256 (splatter_cotbot) | 256 |
| N = 200 S2 (96) and S2b (672), C1-C4 | all | all | all | all (splatter_cotbot) | all |
| v3 grid, 296 configurations x 60 units | not run | not run | not run | 2,220 / 2,220 rows | 2,220 / 2,220 rows |
| External comparison, 60 units, C1 | from N = 5,000 S1 (same units) | same | same | job 1184081 (saved couplings) | job 1184081 |

Checks:
- The v3 BOT grid records `backbone: balanced` with transported mass 1.000. The UOT grid has transported mass 0.746 and
  no backbone column (older code, UOT default).
- On the same units, the C1 gates of the N = 5,000 S1 run equal the v3 grid's C1 gates exactly (max |difference| 0,
  15 units x 2 sides each, all-shared and disjoint, both variants). The N = 5,000 S1 / S2 / S2b fits and the v3 grid are
  the same fits for C1.

What was requested and run (user 2026-11-18):
- A BOT version of ConfidenceOT next to the UOT version, run on Splatter N = 5,000 over the full v3 grid. Both grids are
  complete: 60 units, 2,220 rows, 17,760 configuration fits each.
- The external OT methods, each with its authors' preprocessing.
- The gate-free solvers (exact BOT, BOT, UOT, partial) on C1-C4 in S1 / S2 / S2b, at both sizes.

Not part of any design (nothing launched):
- Gate-free BOT / UOT / exact BOT on the 292 grid configurations other than C1 / C3 / C4. The v3 grid worker fits
  ConfidenceOT (M4-E / M4-R) only. C2 is the standard scanpy path, not a grid configuration.
- Retained-block within-group depth correlation of both variants at N = 5,000 and N = 200. It needs the coupling, which
  these runs did not keep. The all-pair value on the retained block (`asserted_depth_corr_count`) exists, and so does the
  gate's depth–rejection correlation. For C1 on the 60 units it comes from the v3 couplings (job 1184081).
- Group1/2-specific shares on the retained block for both variants in S2 / S2b. The stored transitions are full-coupling
  values. The all-group retained-block accuracy (1 − false_asserted_share) exists.

## What was run

- **S1 / S2 / S2b at N = 5,000 per side** (user request 2026-11-23):
  - Design: PLAN.md unchanged. S1 native; S2 conflict / aligned / global arms on L0_matched; S2b the same arms on L1-L5,
    A4, A5; f ∈ {1, 0.5, 0.25, 0.1}.
  - Methods: cost families C1-C4 x seven solvers (independent, exact BOT, BOT, UOT, partial OT m 0.8, ConfidenceOT-BOT,
    ConfidenceOT-UOT, all M4-E).
  - Units: the paired Splatter N = 5,000 root, replicates 1-3 (N = 200: 1-8).
  - Run: TACC job 1176013_[0-5], 1,536 / 1,536 rows SUCCESS, 10,752 fits, all ok.
- **External methods on the 60 v3 units**: 590 / 600 rows SUCCESS. The 10 missing `cinemaot_tutorial` rows are all
  `populations_disjoint` pairs (diagnosis below).

Scripts: `summarize_n5000.py` (tables), `fig_n5000.py` (figures), `score_confidenceot_ext.py` (both variants on the 60
units), `diagnose_cinemaot.py`. Means over replicates. N = 200 values are the local results' means of the same metric
(different simulations, so means only).

## Metrics and their denominators

Matching quality and rejection coverage are kept apart. Each metric has its own denominator (`summarize_n5000.five_way`).

| Metric | Gate-free solvers (exact BOT, BOT, UOT) | ConfidenceOT-BOT / -UOT |
|---|---|---|
| Matching accuracy on the retained support | correct-group mass / transported mass. Every cell is retained, so the support is the whole coupling | correct-group mass / asserted mass on retained x retained = 1 − false_asserted_share. The uniform mass on rejected rows is never counted |
| Retained / rejected cell fraction | 1 / 0 by construction | cells kept / rejected by the gate, per side |
| Rejection recall | not defined (no rejection) | rejected cells of absent populations / cells of absent populations |
| False rejection | not defined | rejected cells of shared populations / cells of shared populations |
| Total transported mass | balanced 1; UOT = the mass coverage of its relaxed marginals, not a rejection | BOT variant 1; UOT variant < 1 |
| Mass coverage of a population | transported share of its marginal mass (UOT < 1; balanced 1) | not given: rejected rows carry uniform mass |
| False asserted mass | wrong-group mass of the whole coupling | wrong-group mass on retained x retained (0 when nothing is asserted); the disjoint readout |
| Depth sensitivity | log nCount correlation over the support; within correct-group pairs | the same over retained x retained (all pairs); plus the Spearman of log nCount with rejection among shared cells |

Matching accuracy is undefined on populations_disjoint, where no correct partner exists. There the readout is false
asserted mass. In S2 the all-pair depth correlation is not read, because depth tracks the thinned groups by construction.

## Five-way comparison (N = 5,000; `tables/FIVE_WAY_N5000.tsv`, `FIVE_WAY_COMPACT_N5000.tsv`)

Mean over the eight levels (range in `FIVE_WAY_COMPACT`). Matching accuracy on the retained support:

| Scenario, cost | Exact BOT | BOT | UOT | ConfidenceOT-BOT | ConfidenceOT-UOT |
|---|---|---|---|---|---|
| all shared, C1 | 0.921 | 0.880 | 0.912 | 0.940 | 0.944 |
| all shared, C3 | 0.926 | 0.908 | 0.943 | 0.974 | 0.978 |
| all shared, C4 | 0.927 | 0.910 | 0.944 | 0.979 | 0.982 |
| all shared, C2 | 0.926 | 0.836 | 0.852 | 0.862 | 0.866 |
| population lost, C1 | 0.767 | 0.735 | 0.790 | 0.952 | 0.957 |
| population emerged, C1 | 0.785 | 0.750 | 0.806 | 0.948 | 0.952 |
| conflict f = 0.1, C1 | 0.918 | 0.871 | 0.908 | 0.988 | 0.993 |
| conflict f = 0.1, C2 | 0.852 | 0.656 | 0.648 | 0.681 | 0.664 |
| global f = 0.1, C1 | 0.912 | 0.660 | 0.670 | 0.993 | 0.993 |

Rejection coverage of the two variants (cells; the side with the absent population):

| Scenario, cost | ConfidenceOT-BOT recall / false rej. | ConfidenceOT-UOT recall / false rej. |
|---|---|---|
| lost, C1 | 0.995 / 0.017 | 0.995 / 0.014 |
| lost, C3 / C4 | 1.000 / 0.08-0.09 | 1.000 / 0.08 |
| lost, C2 | 0.718 / 0.020 | 0.681 / 0.015 |
| emerged, C1 | 0.962 / 0.071 | 0.966 / 0.062 |
| emerged, C4 | 1.000 / 0.109 | 1.000 / 0.134 |
| all shared, C1, false rejection source / target | 0.033 / 0.076 | 0.014 / 0.068 |
| conflict f = 0.1, C1, false rejection source / target | 0.318 / 0.357 | 0.344 / 0.378 |
| global f = 0.1, C1, false rejection source | 0.849 | 0.842 |

Reading:
- Matching quality on C1 / C3 / C4, against each variant's own gate-free backbone (ConfidenceOT-BOT vs BOT,
  ConfidenceOT-UOT vs UOT):
  - level means: 0.03-0.33 higher on the retained support;
  - single levels: 0.00-0.41 higher;
  - the gain comes from removing cells without a credible partner. It is large when a population is absent (C1:
    0.95-0.96 vs 0.74-0.81). It is largest in the global arm, where the retained support is small (C1 retains 15% of
    the source).
- The variants are close to each other in retained-support accuracy on C1 / C3 / C4: within 0.01 in level means and
  within 0.04 at any single level.
- Accuracy is undefined where a variant retains nothing on one side, and those levels are left out of the means:
  - global arm f = 0.1: C1 L3-L5, C3 L3, C4 L1 / L4;
  - C3 L5 population_emerged: both variants reject the whole source.
  - The pattern is the same for both variants.
- Where the variants differ, it is in coverage, mainly at L5. ConfidenceOT-BOT rejects more shared cells: lost source
  C1 0.068 vs 0.051, C3 0.327 vs 0.285, C4 0.367 vs 0.304; emerged target C1 0.249 vs 0.210. Its recall of emerged
  populations is lower at L5 (C1 0.873 vs 0.905).
- On C4 emerged, ConfidenceOT-UOT rejects more shared target cells than ConfidenceOT-BOT (0.134 vs 0.109 mean, 0.436 vs
  0.372 at L5).
- The cost of that quality is coverage. Under the conflict and global arms both variants reject a large part of the
  shared populations; that is the failure side (section "Rejection").
- On C2 neither variant fixes the matching (0.66-0.87). On C2 disjoint pairs ConfidenceOT-BOT asserts more wrong mass
  than ConfidenceOT-UOT (0.65 vs 0.42; exact BOT and BOT 1.0, UOT 0.63). On C1 / C3 / C4 both assert 0.
- Transported mass:
  - UOT: 0.69-0.77, the same for shared and unmatched populations up to a factor (unmatched 0.56-0.59 vs shared
    0.71-0.79 of their marginals). Its relaxation is not a selective rejection.
  - ConfidenceOT-UOT: 0.70-0.81.
  - ConfidenceOT-BOT: 1 by construction. Its rejected rows hold uniform mass, which is not read.
- Depth sensitivity:
  - On the retained support, both variants follow their entropic backbones: C1 0.075 vs 0.076; C4 0.17 vs 0.18.
  - Exact BOT is far higher (C1 0.27, C4 0.54).
  - The gate rejects shallow shared cells more. Spearman on the target side: ConfidenceOT-BOT −0.04 to −0.40,
    ConfidenceOT-UOT −0.01 to −0.47.

N = 200 counterpart: `FIVE_WAY_N200.tsv` / `FIVE_WAY_COMPACT_N200.tsv`. At N = 200 the lost-population recall on C1 is
0.26-0.80 for ConfidenceOT-BOT and 0.27-0.84 for ConfidenceOT-UOT.

## S1: same population, different depth (L1_depth all_shared, target depth about 0.52x)

| Cost | correct mass exact BOT / BOT / UOT / partial (N = 200) | within-group depth corr. exact BOT / BOT / UOT / partial (N = 200) |
|---|---|---|
| C1 | 0.983 / 0.942 / 0.952 / 0.999 (0.886 / 0.708 / 0.720 / 0.960) | 0.328 / 0.088 / 0.087 / 0.316 (0.140 / 0.063 / 0.063 / 0.119) |
| C2 | 0.988 / 0.965 / 0.969 / 1.000 (0.911 / 0.681 / 0.684 / 0.984) | 0.287 / 0.052 / 0.050 / 0.254 (0.163 / 0.067 / 0.051 / 0.194) |
| C3 | 0.988 / 0.978 / 0.987 / 1.000 (0.928 / 0.874 / 0.901 / 0.999) | 0.079 / 0.012 / 0.012 / 0.058 (0.066 / 0.030 / 0.031 / 0.080) |
| C4 | 0.988 / 0.984 / 0.993 / 1.000 (0.926 / 0.872 / 0.901 / 1.000) | 0.422 / 0.090 / 0.089 / 0.388 (0.223 / 0.088 / 0.089 / 0.245) |

Independent coupling: correct 0.200, depth correlation 0; η² of depth by group ≤ 0.001.

- Retained-support accuracy at L1 C1: ConfidenceOT-BOT 0.959, ConfidenceOT-UOT 0.964.
- Gates at L1 C1: they retain all source cells and 0.965 / 0.963 of the target cells.
- Group assignment is better at N = 5,000 than at N = 200 for every solver and cost.
- Within the correct group, exact BOT and partial OT prefer depth-similar partners: 0.16-0.59 over the eight levels on
  C1 / C2 / C4, about twice their N = 200 value. Entropic solvers stay at 0.03-0.22. C3 is the lowest for every solver
  (≤ 0.15).
- depth_gap_ratio is 0.997-1.000 everywhere: the global side shift dominates |Δ log10 nCount|, so it does not separate
  solvers.

## S2 / S2b: biology vs depth in conflict

Gate-free solvers, L0_matched conflict arm (target Group1/2 thinned by f). Group1/2 source mass to the correct group /
to wrong depth-similar groups (independent 0.2 / 0.6):

| Cost, f = 0.1 | Exact BOT | BOT | UOT | Partial | N = 200 UOT |
|---|---|---|---|---|---|
| C1 | 0.979 / 0.014 | 0.944 / 0.021 | 0.944 / 0.025 | 0.989 / 0.011 | 0.755 / 0.108 |
| C2 | 0.987 / 0.013 | 0.951 / 0.042 | 0.718 / 0.278 | 0.982 / 0.018 | 0.081 / 0.918 |
| C3 | 0.992 / 0.005 | 0.960 / 0.017 | 0.962 / 0.016 | 1.000 / 0.000 | 0.906 / 0.040 |
| C4 | 0.988 / 0.011 | 0.946 / 0.021 | 0.932 / 0.037 | 0.996 / 0.004 | 0.854 / 0.064 |

- The N = 200 C2 + UOT collapse (0.08 correct) is much weaker at N = 5,000 but not gone. In S2b conflict f = 0.1, C2 UOT
  gets 0.39-0.61, against 0.60-0.79 for BOT (N = 200: 0.01-0.29 vs 0.48-0.53).
- C1 at S2b conflict f = 0.1: UOT 0.78-0.91, BOT 0.84-0.93, exact BOT 0.96-0.99. C3: UOT 0.85-0.93, BOT 0.86-0.94.
- Aligned arm f = 0.1: C2 UOT 0.69-0.82 vs BOT 0.76-0.91 (N = 200: 0.18-0.50 vs 0.63-0.66).

Both ConfidenceOT variants in the L0 conflict arm at f = 0.1: the gate rejects the Group1/2 cells instead of matching
them wrongly.

| Cost | ConfidenceOT-BOT rejected shared src / tgt | false asserted share | ConfidenceOT-UOT rejected shared src / tgt | false asserted share |
|---|---|---|---|---|
| C1 | 0.165 / 0.156 | 0.004 | 0.202 / 0.172 | 0.003 |
| C2 | 0.000 / 0.040 | 0.044 | 0.000 / 0.045 | 0.098 |
| C3 | 0.071 / 0.129 | 0.016 | 0.116 / 0.160 | 0.011 |
| C4 | 0.394 / 0.400 | 0.001 | 0.392 / 0.400 | 0.001 |

The full-coupling correct share of either variant (C4 0.29-0.33) is the rejected cells' uniform rows, not a matching to
depth-similar groups.

Global arm (whole target thinned, f = 0.1), L1-L5 / A4 / A5, rejected source:
- C1: ConfidenceOT-BOT 0.90-1.00, ConfidenceOT-UOT 0.90-1.00 (asserted mass ≤ 0.008 for both). This depth-driven
  reject-all, reported at N = 200, persists at N = 5,000 in both variants.
- C2: ConfidenceOT-BOT 0.00-0.78 (false asserted share 0.45-0.63), ConfidenceOT-UOT 0.00-0.86 (0.45-0.61).
- C3 / C4: 0-1 depending on the replicate, in both variants.

## S1: unmatched populations

- Gate-free solvers:
  - UOT transports 0.53-0.65 of an unmatched population's marginal mass at every level and cost.
  - Partial OT transports 0.00-0.10 at L0-L3 (except C2 emerged at L2 / L3: 0.24-0.26), rising to 0.17-0.70 at L5 / A5.
  - Balanced plans transport all of it by construction.
- Rejected fraction of the absent population / of the shared cells on the same side (range over levels):

| Case, cost | ConfidenceOT-BOT | ConfidenceOT-UOT |
|---|---|---|
| lost (source), C1 | 0.99-1.00 / 0.00-0.07 | 0.99-1.00 / 0.00-0.05 |
| lost, C2 | 0.44-1.00 / 0.00-0.12 | 0.38-1.00 / 0.00-0.07 |
| lost, C3 | 1.00 / 0.00-0.33 | 1.00 / 0.00-0.29 |
| lost, C4 | 1.00 / 0.00-0.37 | 1.00 / 0.00-0.30 |
| emerged (target), C1 | 0.87-0.99 / 0.00-0.25 | 0.91-0.99 / 0.00-0.21 |
| emerged, C2 | 0.46-1.00 / 0.01-0.29 | 0.47-1.00 / 0.01-0.28 |
| emerged, C3 | 0.00-1.00 / 0.00-0.09 | 0.00-1.00 / 0.00-0.11 |
| emerged, C4 | 1.00 / 0.00-0.37 | 1.00 / 0.01-0.44 |

The highest false rejection is at L5 in every row. In C3 L5 population_emerged, both variants reject every source cell
and no target cell. This one-sided reject-all leaves the retained block empty: target recall 0, source false rejection
1.00.

## External methods (60 v3 units, each with its authors' preprocessing)

Couplings, Case 1 (all shared) over L1-L5:

| Method | correct mass | within-group depth corr. |
|---|---|---|
| wot | 0.86-1.00 | 0.00-0.02 |
| moscot_bal | 0.74-1.00 | 0.52-0.72 |
| moscot_unbal | 0.99-1.00 | 0.49-0.69 |
| moscot_temporal | 0.74-1.00 | 0.59-0.77 |
| cinemaot_tutorial (50 / 60 rows) | 0.64-0.94 | 0.07-0.46 |
| cinemaot_default | 0.22-0.29 (independent 0.20) | 0.00-0.09 |

ConfidenceOT-BOT and ConfidenceOT-UOT on these units (C1): section "ConfidenceOT on the 60 units" (job 1184081). The
gate-free BOT / UOT / exact BOT on the same units at C1 are the N = 5,000 S1 rows of L1-L5 above.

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
- Depth correlation: for OT-CFM / SB-CFM it equals the mean-shift baseline (0.68-0.93), so it belongs to their sqrt-PCA5
  space, not to the map. CellOT: 0.08-0.15, the same as its baselines.
- CellOT training converged on every unit (autoencoder loss 0.61 → 0.11, evaluation MMD 0.48 → 0.008).

## Balanced vs unbalanced OT and population imbalance (S1 native, all shared)

- Under matched proportions (L0-L4, A4), UOT and BOT differ by ≤ 0.014 in correct mass on every cost. Under imbalance
  (L5, A5), UOT is higher by 0.10-0.12 on C1 / C3 / C4 and by 0.05-0.06 on C2.
- Exact BOT sits at the ceiling a balanced plan can reach.
  - The ceiling is Σ_g min(a_g, b_g), the largest same-group mass when every cell's mass must move: 0.98-0.99 under
    matched proportions, 0.75 at L5 / A5.
  - Exact BOT reaches 0.98-0.99 and 0.74 there, for every cost. Its L5 deficit is mass conservation, not depth.
- At L5 / A5, partial OT (m 0.8) reaches 0.92-0.93 by leaving excess mass untransported, and UOT reaches 0.70-0.85.
- The ConfidenceOT variants keep 0.91-0.94 (C1) on the retained support at L5 / A5. ConfidenceOT-BOT does it with more
  rejected shared cells than ConfidenceOT-UOT (section "Five-way comparison").
- S2 / S2b at f = 0.1, BOT minus UOT in the Group1/2 correct share over L0-L5 / A4 / A5:
  - conflict: C2 0.07-0.40, C4 0.01-0.12, C1 0.00-0.06, C3 −0.00-0.03;
  - aligned: C2 0.01-0.13, C4 0.00-0.05, C1 / C3 within ±0.02;
  - global: within ±0.01.

## ConfidenceOT and the external methods on the 60 units (C1, both variants)

Job 1184081, `score_confidenceot_ext.py`: 120 / 120 scored (60 units x 2 versions), 0 errors. It reads the saved v3
couplings and gates. Per-level tables are in `tables/EXT_BY_LEVEL.md`; Rejection F1 is in `tables/F1_BY_SCENARIO.md`.

| Readout (mean over units) | ConfidenceOT-UOT | ConfidenceOT-BOT |
|---|---|---|
| Total transported mass | 0.74-0.75 | 1.00 |
| Retained cells, source / target (all shared) | 0.984 / 0.931 | 0.966 / 0.927 |
| Matching accuracy, retained x retained (all shared / source / target unmatched) | 0.949 / 0.958 / 0.950 | 0.944 / 0.955 / 0.946 |
| Rejection recall (source unmatched / target unmatched) | 0.996 / 0.958 | 0.996 / 0.951 |
| False rejection of shared cells (all shared: source / target) | 0.016 / 0.069 | 0.034 / 0.073 |
| False asserted mass (all shared / disjoint) | 0.035 / 0.000 | 0.050 / 0.000 |
| Within-group depth correlation on retained x retained | 0.068 | 0.068 |
| Mass AUROC for unmatched cells (source / target) | 0.908 / 0.819 | not applicable (balanced plan) |

The full-coupling correct share (uniform mass on rejected rows included) is 0.72-0.89. It is listed only to show that
effect and is not read as matching.

External comparison, per level (`EXT_BY_LEVEL.md`):
- Matching accuracy when every population is shared, L1-L4: moscot (0.99-1.00) and WOT (0.97-1.00) are above both
  ConfidenceOT versions (0.93-0.96).
- At L5 (imbalance), moscot balanced / temporal fall to 0.744, the balanced-plan ceiling, and WOT to 0.858. moscot
  unbalanced keeps 0.992. ConfidenceOT-UOT / -BOT give 0.932 / 0.938.
- When a population is unmatched, both ConfidenceOT versions are at 0.93-0.97 at every level. moscot unbalanced is at
  0.90-0.98. The balanced methods (moscot balanced / temporal) are capped near 0.80 and fall to 0.69-0.77 at L5; WOT is
  at 0.79-0.91.
- Within-group depth correlation: moscot 0.49-0.77 vs ConfidenceOT 0.05-0.10, WOT 0.00-0.02, CINEMA-OT tutorial
  0.07-0.46.
- Threshold-free unmatched signal (AUROC):
  - source side: moscot unbalanced 0.98-1.00, WOT 0.86-1.00, CINEMA-OTW 0.94-0.98, ConfidenceOT-UOT 0.75-0.99;
  - target side: WOT 0.62-1.00, moscot unbalanced 0.74-0.97, ConfidenceOT-UOT 0.65-0.92;
  - not applicable to balanced plans (moscot balanced / temporal, CINEMA-OT, ConfidenceOT-BOT): every row carries
    its full mass, and the AUROCs computed earlier (0.4-0.7) only ranked solver residue.
  - AUROC ranks cells but makes no decision. Only the two ConfidenceOT versions output a rejection, so only they have
    an F1 above 0.
- Disjoint populations: every external coupling links different groups with all of its transported mass. moscot
  unbalanced does so with 0.18-0.22 of the uniform mass. Both ConfidenceOT versions assert 0.

Validity of the external comparison:
- No external output contains NaN. Every coupling metric is finite in all rows; the remaining NaNs are AUROCs undefined
  for that case.
- Iteration caps (user 2026-11-30): a result at the cap is a result. moscot reports `converged = False` on 12 of 15
  all-shared units for balanced and for temporal (L1-L4, at the authors' ε 1e-3), and on 1 target-unmatched unit each.
  These rows are used as they are, with flags. On the all-shared units at L1-L4, 22 of the 24 non-converged
  balanced / temporal rows have a correct share (0.991-1.000) above the balanced ceiling of 0.988. That is impossible
  for a plan that meets its marginals; their population marginals deviate by up to 4.7%. They are flagged and excluded
  from "best" (`COMPARE_ALL.md`).
- CINEMA-OT default stays near the independent coupling (correct 0.22-0.29). With the same number of confounders as the
  tutorial setting, its 10x larger smoothness flattens the plan: a property of the package default. The tutorial setting
  is the informative CINEMA-OT arm.
- Map methods (CellOT, OT-CFM, SB-CFM): their nearest-target readout is at its ceiling (no-transport baseline
  0.90-1.00), so they separate only at L5.
- 10 CINEMA-OT tutorial disjoint rows are missing (next section).

## CINEMA-OT tutorial: the 10 missing disjoint rows (job 1184081, `diagnose_cinemaot.py`)

All 15 tutorial disjoint units were replayed with the benchmark's inputs and settings (thres 0.5, smoothness 1e-5, 1
thread).
- The 10 missing rows are exactly the units where the package's linear-domain Sinkhorn-Knopp returns NaN (NaN share 1.0),
  so run_cinemaot's declared fallback starts. The 5 finished rows got a finite package matrix (no fallback).
- NaN here does not come from kernel underflow:
  - at N = 5,000 no kernel row is all zero, and 0.2-4.8% of exp(−d²/e) entries are 0 (e = 1e-5 x 18-19 confounders);
  - at N = 200 the cause was underflow (99.8% zeros, 51 of 68 rows empty).
- The fallback (POT `sinkhorn_epsilon_scaling`, reg = e, stopThr 1e-7, numItermax 100,000, 100 inner iterations) stays
  finite in every outer iteration. Its marginal error falls to ~1e-33 while the annealed regularisation is still large.
  Once it nears e, the error stays at 8.2-10.9 x 10⁻⁴ and never reaches 1e-7. Every outer iteration uses its 100 inner
  iterations, at 2.2-4.9 s each. Reaching the 100,000-iteration cap would take 2.6-5.6 days per unit, which is why the
  rows hit the 6 h and 4 h limits.
- So this is non-convergence at a strict tolerance with a very large cap, not a NaN result. Under the iteration-cap rule
  above, the rows can be completed by running the same fallback with a smaller iteration cap and taking its finite
  result. That would be a new fit of 10 rows and needs the user's approval.

## Figures (one panel per file; PNG, PDF, SVG; `fig_n5000.py`)

`results/ot_depth_benchmark_20261117/n5000_tacc_20261130/figures/`. Means over replicates, error bars SEM.

Method names and markers:
- Exact BOT, BOT (entropic), UOT (entropic), partial OT: circles.
- ConfidenceOT-BOT: diamonds, dashed lines. ConfidenceOT-UOT: diamonds, solid lines.
- `legend_solvers` and `legend_five_way` hold the keys, the dashed independent-coupling line and the dotted
  balanced-plan ceiling.

ConfidenceOT matching is always read on retained x retained. The earlier UOT-only gate panels are kept in
`figures/discarded_uot_only_gate_panels_20261130/`.

| Panel | Shows |
|---|---|
| A1_size_matching_all_shared | Matching accuracy on the retained support, N = 200 (x) vs N = 5,000 (y), one point per level x cost x method, S1 all shared; both ConfidenceOT variants as separate points |
| A2_size_within_depth_corr | The same for the within-group depth correlation (gate-free solvers; the variants' within-group value is not stored) |
| A3_size_conflict_correct | Group1/2 correct share in the S2 / S2b conflict arm, N = 200 vs N = 5,000, gate-free solvers |
| B1_native_bal_vs_uot_{C1..C4} | Correct mass by level: exact BOT, BOT, UOT, partial; dotted: balanced-plan ceiling (under the exact BOT line) |
| B2_{conflict,aligned}_f0.1_bal_vs_uot_{C1..C4} | Group1/2 correct share by level, BOT vs UOT |
| B3_native_uot_minus_balanced | UOT minus BOT correct mass by level and cost |
| C_accuracy_vs_depth_corr_{C1..C4} | Matching accuracy vs depth correlation on the retained support, all shared, one point per level x method (five methods and partial) |
| D1_gate_population_{lost_source,emerged_target}_{COT-BOT,COT-UOT} | Rejected fraction of the absent (truth 1) and shared (truth 0) cells by level and cost, one file per variant |
| D2_gate_all_shared_{COT-BOT,COT-UOT} | Rejected fraction when every population is shared (truth 0) |
| D3_gate_global_f0.1_{COT-BOT,COT-UOT} | Rejected source fraction when the whole target is thinned to 0.1 (truth 0) |
| D4_gate_conflict_L0_{source,target}_{COT-BOT,COT-UOT} | Rejected fraction of shared cells in the conflict arm by f (truth 0) |
| D5_gate_conflict_false_asserted | False asserted share on retained x retained in the conflict arm by f; solid ConfidenceOT-UOT, dashed ConfidenceOT-BOT |
| F1_matching_retained_{all_shared,population_lost,population_emerged,conflict_f0.1}_{C1..C4} | Matching accuracy on the retained support by level, five methods |
| F2_rejection_{population_lost,population_emerged}_{C1..C4} | Rejection recall (filled diamonds) and false rejection (open circles) by level, ConfidenceOT-BOT (dashed) vs -UOT (solid) |
| F3_retained_fraction_all_shared_{C1..C4} | Retained cell fraction by level, five methods (gate-free = 1) |
| F4_transported_mass_all_shared_{C1..C4} | Total transported mass by level, five methods |
| E1-E4_ext_* | External methods, ConfidenceOT-UOT (C1, red) and ConfidenceOT-BOT (C1, pink) on the 60 units: Case 1 matching accuracy (variants on the retained support), within-group depth correlation, unmatched AUROC source / target; dots = levels L1-L5, open circle = L5, grey bar = range |
| E5_ext_confidenceot_rejection | Rejection recall (truth 1) and false rejection (truth 0) of ConfidenceOT-UOT and -BOT (C1) on the 60 units |

## Comparison tables (`n5000_tacc_20261130/tables/`)

- `FIVE_WAY_N5000.tsv`, `FIVE_WAY_N200.tsv`: exact BOT, BOT, UOT, ConfidenceOT-BOT, ConfidenceOT-UOT per stage x level x
  case / arm x f x cost, with the metrics of section "Metrics and their denominators".
- `FIVE_WAY_COMPACT_{N5000,N200}.tsv`: per scenario x cost x method x metric, mean and min-max over levels.
- `AUDIT_solver_inventory.tsv`: fits per output x stage x cost x solver.
- `COMPARISON_solvers_N5000.tsv`: seven solvers x four costs, including partial OT; both variants as separate rows.
- `COMPARISON_external_methods.tsv`: external methods and both ConfidenceOT variants on the 60 units.
- `COMPARISON_map_methods_with_baselines.tsv`.
- Per-level detail: `S1_metrics_mean_N5000(_vs_N200).tsv`, `S2_S2b_*`, `EXT_metrics_mean.tsv`.

No table ranks methods or combines metrics.

## Limitations

**Sample size changes the results, not only their precision.**
- From N = 200 to N = 5,000 (same design, different simulations):
  - correct matching rises for every solver and cost (C1 UOT at L1 0.72 → 0.95);
  - the C2 + UOT collapse weakens (0.08 → 0.72 at L0);
  - lost-population recall on C1 goes from 0.26-0.80 to 0.99-1.00 for ConfidenceOT-BOT and from 0.27-0.84 to 0.99-1.00
    for ConfidenceOT-UOT.
- The within-group depth correlation of exact BOT and partial OT roughly doubles: a larger pool offers more biologically
  equivalent partners of different depth.
- N = 200 conclusions about collapse and gate weakness are therefore partly small-sample effects.
- N = 5,000 has 3 replicates (N = 200: 8).

**Population imbalance limits balanced plans structurally.**
- When proportions differ (L5, A5), a plan that moves all mass cannot exceed Σ_g min(a_g, b_g) correct mass (0.75 here).
  Exact BOT reaches exactly that.
- UOT and partial OT recover part of the gap (0.70-0.85, 0.92-0.93).
- Imbalance is also where both ConfidenceOT variants reject most shared cells. ConfidenceOT-BOT rejects more of them
  than ConfidenceOT-UOT (L5 lost source C3 0.33 vs 0.29, C4 0.37 vs 0.30; emerged target C1 0.25 vs 0.21). The
  exception is C4 emerged (0.37 vs 0.44).

**Cost / preprocessing effects and solver effects are different things.**
- On the same units, the solver range within one cost and the cost range within one solver are of the same order:
  - correct mass: median 0.06 (max 0.28) vs 0.03 (max 0.15);
  - within-group depth correlation: median 0.24 (max 0.39) vs 0.26 (max 0.57).
- The C2 failure under UOT is an interaction. Neither ConfidenceOT variant repairs C2 (retained-support accuracy
  0.66-0.87).
- External methods bring their own preprocessing and solver, so their differences cannot be attributed to either.

**Depth correlation is not biological mismatch.**
- The within-group correlation is measured on correct-group pairs: a preference among equivalent partners, not an error.
- Exact BOT and partial OT reach 0.99-1.00 correct mass with 0.3-0.6 depth correlation (panels C); moscot reaches ≥ 0.99
  with 0.49-0.77.
- Harm is read from wrong-group mass. In the conflict arm at f = 0.1 over L0-L5 / A4 / A5, the Group1/2 mass sent to
  wrong depth-similar groups is:
  - exact BOT and partial: ≤ 0.03 on C1 / C3 / C4;
  - BOT: ≤ 0.12;
  - UOT: ≤ 0.22 on C1 / C3 / C4, and 0.28-0.60 on C2.
- Both ConfidenceOT variants follow their entropic backbones in depth correlation on the retained support.

**Rejection prevents some wrong matches but also rejects truly shared populations (both variants).**
- Success:
  - absent populations are rejected at 0.99-1.00 on C1 / C3 / C4 by both variants;
  - in the conflict arm both reject the conflicted groups instead of matching them wrongly (false asserted share
    0.001-0.016 on C1 / C3 / C4).
- Failure:
  - those rejected cells belong to shared populations (C4: 40% of each side, both variants);
  - in the global arm both reject 90-100% of a fully shared source on C1;
  - at L5, false rejection reaches 0.21-0.37 (ConfidenceOT-BOT) and 0.21-0.44 (ConfidenceOT-UOT);
  - shallow shared cells are rejected more (target Spearman to −0.40 BOT, −0.47 UOT);
  - on C2 recall is 0.38-1.00.
- Raw gate values are reported. The protocol's effective readout differs only when one side retains nothing.

**Scope.**
- Splatter only; depth is simulated (library size, dropout, binomial thinning).
- M4-E only.
- Gate-free solvers were not run over the 296 grid configurations.
- C1 is fixed by the task. No benchmark row was rerun.

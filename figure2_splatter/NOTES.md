# Figure 2 redesign: definitions, data availability, limitations (2026-12-01)

## Which cell-level outputs exist (checked)

| Output | Size | Levels | Methods with per-cell couplings |
|---|---|---|---|
| v3 grid on TACC (`v3_grid_20261104`, `v3_grid_bot_20261118`, C1 dir) | N = 5,000 | L1-L5, all 4 cases, 3 simulations | ConfidenceOT-UOT and ConfidenceOT-BOT (M4-E coupling + cell_confidence with margins) |
| N = 5,000 S1 / S2 / S2b (`splatter_n5000` rows) | N = 5,000 | L0-L5 | none: metrics, gates and group x group transitions only |
| External methods (`splatter_ext` rows) | N = 5,000 | L1-L5 | none: metrics and group x group transitions only |
| `splatter/couplings_s1_INVALID_pairid_collision` | N = 200 | L0, L1 valid | exact BOT, BOT, UOT, partial OT, ConfidenceOT-UOT (C1, C2); L2-L5 / A4 / A5 overwritten by the pair_id collision |
| `splatter/couplings_s2` | N = 200 | S2 on L0 | the same solvers (not used here) |
| `splatter_best`, `splatter_cotbot`, `splatter_s2b` | N = 200 | — | none kept |

The L0 / L1 files of the INVALID folder were verified: correct_mass recomputed from each coupling equals METRICS_s1.tsv
to 5 decimals for every solver checked (L0 / L1 x all_shared / population_lost x replicates 1, 5 x 4 solvers).

Consequences:
- A cell-level comparison of the gate-free solvers with ConfidenceOT is only possible at N = 200, L0-L1. Panel f keeps
  N = 200 in its own sub-panel and says so.
- Native methods cannot be evaluated at the cell level. Their group x group transitions are never turned into cell-level
  values.

## Population-correspondence F1

- The PLAN's F1 is the Rejection F1: cell-level rejection decisions, population ground truth, side-specific. It is not a
  matching F1 and is undefined when nothing must be rejected.
- No common matching F1 exists in the protocol. Renaming the correct-group share as F1 would be wrong: it has no
  false-negative side.
- A cell-level population-correspondence F1 was defined for panel f (user request 2026-12-01, a new metric):
  - query cells: those of the side holding the unmatched population (source for all_shared);
  - a query cell is assigned when it is retained by the gate (every cell for gate-free solvers) and its coupling row
    over the other side's retained cells is non-zero;
  - prediction: the group of its top-1 partner (largest coupling entry);
  - TP = assigned cells predicted in their own population (only possible for shared populations);
  - FP = assigned cells predicted in a wrong population, including every assigned cell of a population without a
    counterpart;
  - FN = cells of shared populations without a correct assignment (rejected, or assigned to a wrong population);
  - precision = TP / (TP + FP); recall = TP / (cells of shared populations); F1 = 2PR / (P + R).
  - Soft coupling → prediction: top-1 partner; no threshold.
  - UOT's untransported mass is not a rejection.
  - It needs per-cell couplings, so it is available only for ConfidenceOT at N = 5,000 and for the internal solvers at
    N = 200 (L0, L1). It is not computed for the native methods.
- Panels b-d therefore use the established matching metric under its own name: correct-group share of the matched mass
  on each method's support. Transported mass is given in the source data.

## Accuracy-coverage curves (panel f, N = 5,000)

- Order: retained cells first, then by signed_rejection_margin (decision cost minus rejection cost), most confident
  first.
- Curves stop at the actual gate: the M4-E coupling rows of rejected cells carry uniform mass and are not matches, so
  extending the curve past the gate would be meaningless.
- Mean curve over the 15 units of a scenario at coverage points reached by >= 90% of them; the operating point is the
  per-unit gate (mean ± SD).

## Limitations

- Mixed sizes in panel f are explicit:
  - N = 5,000 for ConfidenceOT curves, with mass-level gate-free references;
  - N = 200 for the per-cell correspondence of gate-free solvers.
  - At N = 200 the gate is weak and partial OT has the higher correspondence F1. The N = 200 result does not show a
    ConfidenceOT advantage beyond precision.
- 3 simulations per level at N = 5,000. The L5 SDs are large (rejection F1 SD 0.07-0.15).
- The native methods differ in preprocessing and solver, so b-d cannot attribute their differences to either.
- moscot unbalanced matches with high correct-group share by transporting little mass (0.25-0.57).
- moscot balanced / temporal L1-L4 all-shared fits stopped at the iteration cap with marginals off by up to 4.7%; their
  bars are flagged.
- CINEMA-OT tutorial did not finish on 10 of 15 disjoint units under the authors' tutorial settings. The package
  Sinkhorn returned NaN; the declared fallback (POT epsilon-scaling Sinkhorn, tolerance 1e-7, cap 100,000) plateaus at
  a marginal error of 8-11 x 10^-4, and its cap would take 2.6-5.6 days per unit (RESULTS_SPLATTER_N5000.md, job
  1184081). The settings were not changed and the rows were not rerun with a smaller cap (user 2026-12-16). CINEMA-OT
  default finished all 15. Disjoint results are shown in panel e as matched mass (correct-group share is undefined
  there); the unfinished units are marked "did not finish".
- L5 combines batch, perturbation and unequal proportions. Its drop is driven by population imbalance (balanced-plan
  ceiling 0.75; emerged G5 is 8% of the target), not by more depth noise.
- The disjoint-case F1 in g uses the protocol's effective readout; raw target-side recall is lower (0.25-0.52 at C1).
- Global depth shift (g, bottom right): both versions reject most shared source cells. This is a real failure mode.
- Splatter only; depth is simulated.

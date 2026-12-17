# Figure 2. Splatter benchmark (5,000 cells per side): matching and rejection of OT methods

Splatter simulations with known population truth: five groups, 10,000 genes, 5,000 cells per side, 3 independent
simulations per level; technical levels cumulative from L0 (no technical difference) to L5 (unequal target proportions).
All values are mean ± SD over the 3 simulations unless stated.

Two kinds of comparison are kept apart:
- Same-cost controlled comparison: exact balanced OT (Exact BOT, ε = 0), entropic balanced OT (BOT), entropic
  unbalanced OT (UOT) and ConfidenceOT with a balanced backbone (ConfidenceOT-BOT) or an unbalanced backbone
  (ConfidenceOT-UOT, the main version). All on the main representation C1 (`ranknm256-midrank|none|scale|cos|pca50`),
  ε = 0.1.
- Native pipelines: WOT, moscot (balanced, temporal, unbalanced), CINEMA-OT (tutorial and default settings), each with
  its authors' preprocessing and settings; run on L1-L5 only (L0 not run).

**a**, Benchmark design (schematic). Red rings mark cells without a counterpart on the other side (the positives of the
rejection F1). L1 target library size halved; L2 + Splatter dropout on both sides; L3 + batch effect; L4 + Group 1
perturbed on the target (993 of 10,000 genes); L5 + target proportions 40 / 25 / 15 / 12 / 8% (source 20% each).

**b-d**, Correct-group share of the matched mass:
- coupling methods: same-group mass / transported mass of the whole coupling;
- ConfidenceOT: retained x retained cells; the uniform mass on rejected rows is not counted.
- b all populations shared, c Group 5 lost from the target, d Group 5 emerged in the target.
- Dashed line: independent coupling (0.2).
- This is a matching-quality metric on each method's own support, not an F1. Methods transport different amounts of
  mass (UOT ~0.73-0.76, moscot unbalanced 0.25-0.57, ConfidenceOT-UOT ~0.73-0.77 of the uniform total; balanced plans
  1; `source_data/b_c_d_correct_group_share.tsv`).
- Cross-hatched bars: moscot balanced / temporal fits flagged not converged whose correct-group share exceeds the
  ceiling a balanced plan can reach (Σ_g min(a_g, b_g) = 0.988 at L1-L4); their marginals were not met (population-level
  deviation up to 4.7%).
- Balanced plans are capped near 0.8 when a population is unmatched (c, d), and at 0.74-0.75 at L5 when proportions
  differ. This is mass conservation, not depth.
- No common population-correspondence F1 can be computed for all 11 methods: per-cell couplings were not kept for the
  gate-free and native methods at N = 5,000 (see NOTES.md).

**e**, No population shared (Case 3): matched mass of every method, as a fraction of the uniform total. No correct
partner population exists, so every unit of matched mass joins different populations; 0 is ideal. Correct-group share
is undefined here, which is why this case is not in b-d.
- Balanced plans (exact BOT, BOT, WOT, moscot balanced / temporal, CINEMA-OT) must transport the whole mass: 1.00 by
  construction.
- UOT 0.63-0.64 and moscot unbalanced 0.18-0.22: less mass, all of it wrong.
- ConfidenceOT-UOT and ConfidenceOT-BOT (values written above the axis; `METRICS_n5000.tsv` asserted_mass, all of it
  between different populations):
  - L0-L2: below 0.001 but not zero (mean 0.00014-0.00023, largest 0.00054). A few source cells (0.1-0.2%) stay retained
    and meet retained target cells.
  - L3-L5: exactly 0. Every source cell is rejected, but no target cell is (target rejected fraction 0.000). The empty
    retained x retained block comes from the source side alone: the one-sided reject-all.
  - Target-side rejected fraction: 0.99 at L0, 0.32 at L1 (one of three simulations 0.95, two near 0), 0.95 at L2 and 0
    at L3-L5. This is why raw target-side recall is low although the effective-readout F1 in g is near 1.
- CINEMA-OT tutorial (the authors' tutorial settings) did not finish on 10 of 15 units. On those units the package
  Sinkhorn returned NaN, and the declared fallback solver did not converge: its marginal error stays at 8-11 x 10^-4
  against a tolerance of 1e-7, and reaching its 100,000-iteration cap would take 2.6-5.6 days per unit. The settings
  were not changed. Bars are means of the finished fits (L1 1, L2 2, L3 1, L4 1 of 3); at L5 no fit finished ("did not
  finish"). CINEMA-OT default finished all 15.
- `source_data/e_disjoint_matched_mass.tsv` (with the number of fits per bar).

**f**, Cell-level matching.
- Left / middle (N = 5,000, L1-L5, 15 units per curve): accuracy-coverage curves of ConfidenceOT-UOT (solid) and
  ConfidenceOT-BOT (dashed).
  - Cells of the side holding the unmatched population are added in order of gate confidence (signed rejection margin).
  - y: correct-group share of their matched mass over the other side's retained cells; x: fraction of the side's cells
    kept.
  - Curves stop at the gate: rejected cells carry uniform mass and are not matches.
  - Diamonds with error bars: the gate's operating point (mean ± SD over the 15 units).
  - Dashed vertical line: the shared fraction of the side (0.8); a gate that kept every shared cell and no unmatched
    cell would sit there.
  - Circles at coverage 1: gate-free solvers at the same units and cost (exact BOT, BOT, UOT), whose per-cell couplings
    were not kept. Their value is the same metric over the whole coupling (computed at fit time, mass level).
  - At the gate, ConfidenceOT-UOT keeps 0.787 of source cells with the lost population (0.775 of target cells with the
    emerged population). Correct-group share of matched mass: 0.958 (0.950). Top-1 partner population correct for
    0.996 (0.980) of kept cells.
  - Gate-free solvers: 0.74-0.81.
- Right (N = 200, L0 and L1 only, 8 simulations x 2 levels): cell-level population correspondence, defined for this
  figure.
  - A cell is assigned when it is retained by the gate and has a non-zero coupling row (every cell for exact BOT, BOT
    and UOT; UOT's soft mass loss is not a rejection; partial OT leaves rows exactly zero).
  - Predicted partner population: the group of its top-1 partner. Precision = correctly assigned / assigned cells;
    recall = correctly assigned / cells of shared populations.
  - Filled: population lost (source cells); open: population emerged (target cells).
  - Only N = 200 keeps the gate-free per-cell couplings, and only at L0 / L1 (the L2-L5 files collided). ConfidenceOT-BOT
    couplings were not kept at N = 200.
  - At N = 200 the gate is weak: ConfidenceOT-UOT precision 0.84 vs 0.75-0.77 for the gate-free solvers, recall equal
    (0.95-0.96). Partial OT reaches the highest correspondence F1 (0.91 vs 0.89-0.90 for ConfidenceOT-UOT).
  - At N = 5,000 the same correspondence F1 of ConfidenceOT-UOT is 0.988 (population lost) and 0.949 (emerged);
    ConfidenceOT-BOT 0.986 / 0.944 (`source_data/e_cell_gate_n5000.tsv`).

**g**, Rejection by the two ConfidenceOT versions (source side blue, target side orange; solid ConfidenceOT-UOT, dashed
ConfidenceOT-BOT).
- Top left: rejection F1 for the population without a counterpart (cell-level decisions, population ground truth,
  PLAN definition with effective readout), on the side holding it.
- Top right: false rejection rate when every population is shared (F1 undefined there).
- Bottom left: F1 when no population is shared. The effective readout counts the other side's retained cells as
  unmatched once one side is wholly rejected, so F1 is near 1 although raw target-side recall is 0.25-0.52 at C1.
- Bottom right: fraction of shared cells rejected when the whole target is thinned to 10% of its counts (S2b global arm,
  f = 0.1). From L1 on (target depth then ~1/20 of the source), both versions reject 0.90-1.00 of the source although
  every cell has a counterpart; from L3 the whole source is rejected and the target keeps its cells, which then have no
  partner.
- Gate-free OT and the native methods output no rejection decision; UOT mass loss is not read as rejection.

Source data: `figure2_splatter/out/source_data/`. Code: `figure2_splatter/fig2_splatter.py`, `cell_level_n200.py`,
`tacc/score_cell_level_cot.py` (TACC job 1186980). Definitions and availability: `NOTES.md`.

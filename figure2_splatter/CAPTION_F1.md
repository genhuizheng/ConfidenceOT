# Figure 2 (F1 version, draft 2026-12-17): caption

Figure: `figure2_splatter/out_f1_20261217/Figure2_F1/`, made by `fig2_f1.py`. Source tables are in
`out_f1_20261217/source_data/`, listed in `CHANGELOG_F1_20261217.md`.

**Figure 2 | ConfidenceOT on a Splatter benchmark with known truth: rejection of unmatched populations and population
correspondence across eleven technical levels.**

**a**, Benchmark design.
- Data: five populations (G1-G5), 10,000 genes, 5,000 cells per side, 3 independent simulations per level.
- Cases:
  - Case 1: every population shared.
  - Case 2: one population present on only one side. Either it is lost from the target (source unmatched) or it
    emerged in the target (target unmatched).
  - Case 3: no population shared.
- Technical levels are cumulative:
  - L0: no technical difference.
  - L1: target depth × 0.5.
  - L2: + dropout.
  - L3: + batch effect.
  - L4: + Group 1 perturbed on the target.
  - L5: + target proportions 40 / 25 / 15 / 12 / 8%.
  - L6: + the source or the target keeps 75, 50 or 25% of its L5 cells, sampled within each population and nested
    across fractions. These are six levels, labelled S (source keeps) or T (target keeps) with the fraction.
- Method key for c-f:
  - Same-cost methods share one representation (C1, ε = 0.1).
  - Native pipelines use their authors' preprocessing.
  - ConfidenceOT-BOT and ConfidenceOT-UOT are the two versions of the method. They are reported separately and never
    merged.

**b**, Case 2 Rejection F1, the primary metric.
- Readout per case:
  - Source population lost: F1 of the source-side rejection.
  - Target population emerged: F1 of the target-side rejection.
- Definition: per fit, precision = rejected cells that should be rejected / rejected cells; recall = the same count /
  cells that should be rejected. Effective readout: when the other side retains no cell, this side's retained cells
  count as unmatched.
- Layout: top row ConfidenceOT-UOT (solid, filled markers); bottom row ConfidenceOT-BOT (dashed, open markers).
- Cost families:
  - C1, the main configuration (red): `ranknm256-midrank`, scaled, cosine, PCA 50.
  - C2: log1p, 2,000 HVG, scaled, PCA 50, squared Euclidean.
  - C3: `ranknm512-expected`, cosine, PCA 30.
  - C4: logCPM, cosine, PCA 30.
- All use acceptance 0.99 and the frozen v3 calibration.
- Points: mean ± s.d. over 3 simulations. F1 was defined in every fit shown.
- Dashed line: reject-all F1, 2p / (1 + p), where p is the share of the side's cells in the population without a
  counterpart. It is 0.33 when that population is 20% of the side, and 0.14 for the emerged population at L5-L6 (8% of
  the target).
- Exact BOT, BOT, UOT (entropic) and the native pipelines output no rejection decision, so their Rejection F1 is not
  applicable.

**c-e**, Correct-group share of the matched mass: the share of each method's transported mass that joins a cell to a
cell of the same population.
- c: every population shared. d: source population lost. e: target population emerged.
- Bars: mean ± s.d. over 3 simulations. Dashed line: independent coupling (0.2).
- Hatched bars mark fits whose marginals were not met. Two cases:
  - A plan above the balanced ceiling: moscot balanced 13 fits and moscot temporal 15 fits in c, at L0-L4.
  - A CINEMA-OT tutorial plan whose total mass is far from 1.

**f**, No population shared: matched mass. Every match joins different populations, so lower is better.
- Bars above 1.05 are clipped, with the mean written in the bar.
- Labels:
  - "0" and "<0.001": the value of a bar too small to see.
  - "plan mass ≈ 0": the plan is empty, not a rejection (CINEMA-OT tutorial fallback at its iteration cap; see below).

**CINEMA-OT tutorial settings.** The package Sinkhorn returned NaN on some units. Our declared fallback (POT
`sinkhorn_epsilon_scaling`) ran at the POT default cap of 100 outer × 100 inner iterations.
- Reaching the cap is reported as a result: 33 of 38 fallback fits reached it, and those plans have total mass near 0.
- On the two L0 tutorial disjoint units, the package's own plan sums to about 3,000 ("mean 1999" in f).
- All of these fits are hatched and counted as "marginals not met".
- CINEMA-OT default finished every unit.

## What the figure shows (for review; numbers from the source tables)

**b, C1, ConfidenceOT-UOT.**
- Source lost: F1 is 1.00 at L1-L3, 0.95 at L4 and 0.91 at L5.
  - L6, target keeps 0.75 / 0.5 / 0.25: 0.91 / 0.87 / 0.87.
  - L6, source keeps the same fractions: 0.92 / 0.52 / 0.34. The last value is the reject-all level (0.33).
- Target emerged: F1 is 0.92-0.96 at L1-L4 and 0.44 at L5.
  - L6, target keeps 0.75 / 0.5 / 0.25: 0.41 / 0.36 / 0.21.
  - L6, source keeps: 0.14-0.16, the reject-all level (0.14).
- ConfidenceOT-BOT follows UOT within 0.07 at every level.

**b, other cost families.**
- C3 is highest for the emerged population at L1-L3 (0.98-0.99).
- C2 is highest when the source keeps 0.5 or 0.25 of its cells: 0.81 / 0.77 for source lost, 0.24-0.25 for target
  emerged.
- No cost family is best at every level.

**c-e.**
- ConfidenceOT (both versions) keeps 0.92-1.00 at every level except T 0.25, where it is 0.84-0.90.
- moscot unbalanced is 0.89-1.00 throughout.
- The balanced gate-free plans stay near their ceilings (0.74-0.80), with lower values at L5-L6.

**f.**
- ConfidenceOT matches at most 0.001 of the mass at every level.
- moscot unbalanced matches 0.18-0.22, UOT (entropic) 0.63, and the balanced methods 1.

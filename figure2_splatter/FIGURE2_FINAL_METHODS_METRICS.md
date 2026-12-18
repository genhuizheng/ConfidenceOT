# Figure 2 (final): fits, methods and metrics, for review

Draft, 2026-12-17. Nothing here changes a fit; it records what each method fitted and how each metric is computed from
it. Items marked **[check]** are decisions for the user.

## 1. Data and units

- Splatter, paired simulation:
  - 5 groups (Group1-Group5) and 10,000 genes;
  - 5,000 cells per side from L0 to L5;
  - 3 simulations (replicates) per level;
  - generator `realdata_benchmark/splatter_n5000/20_generate_n5000.R`.
- Group labels:
  - The same Splatter run generates both sides, so `Group k` on the source and `Group k` on the target are the same
    population.
  - The ground-truth correspondence is therefore the identity on the group IDs. No relabelling is needed.
  - L4 perturbs Group1 on the target only; it is still Group1's counterpart.
- Cases, each a separate simulated unit with its own seed:

  | Case | Source groups | Target groups | Unmatched |
  |---|---|---|---|
  | Case 1, all shared | G1-G5 | G1-G5 | none |
  | Case 2, source lost | G1-G5 | G1-G4 | source G5 |
  | Case 2, target emerged | G1-G4 | G1-G5 | target G5 |
  | Case 3, none shared | G1-G2 | G3-G5 | every cell, both sides |

- Technical levels (cumulative):
  - L0: none.
  - L1: target depth × 0.5.
  - L2: + dropout on both sides.
  - L3: + batch effect.
  - L4: + Group1 perturbed on the target (10% of genes).
  - L5: + target proportions 40/25/15/12/8%.
  - L6: L5 + one side keeps 75, 50 or 25% of its cells, giving 6 arms (source keeps / target keeps).
- Fits per method: 12 conditions × 4 cases × 3 simulations = 144.

## 2. Methods and how each was fitted

All fits are the stored benchmark fits. The refits (section 4) reproduce them with the same code, inputs and seed, and
are checked against the stored metrics.

### Controlled cost (same representation and cost for every method)

- Representation C1 = `ranknm256-midrank | none | scale | cos | pca50`:
  - rank-256 midrank encoding, all genes, scaled, PCA 50, L2-normalised coordinates;
  - cost = squared Euclidean / median pair cost (`otdb_common.coordinates`, `cost_matrix`);
  - seed 20260925 + unit index.
- Marginals: a_i = 1/n and b_j = 1/m (each side sums to 1).

| Method | Solver | Settings | Gate |
|---|---|---|---|
| Exact BOT | `ot.emd` | ε = 0, numItermax 1e7 | none |
| BOT (entropic) | `ot.sinkhorn`, log domain | ε 0.1, 20,000 iterations, stopThr 1e-9 | none |
| UOT (entropic) | KL-UOT, log domain (`confidenceot._cpu_uot`, every cell open) | ε 0.1, λ 1, 100,000 iterations, tol 1e-4 | none |
| ConfidenceOT-UOT (main) | ConfidenceOT, UOT backbone | M4-E; within-side split null (10 nulls on 2,000-cell subsamples); acceptance 0.99; rejection-budget caps 0.95; ε 0.1, λ 1; rejection cost c calibrated per unit | binary, both sides |
| ConfidenceOT-BOT | ConfidenceOT, balanced backbone | as above, `backbone="balanced"` | binary, both sides |

- ConfidenceOT's coupling:
  - Pairs where both cells are retained are priced at the cell-to-cell cost.
  - Every pair with a rejected cell is priced at the constant rejection cost c (`np.where(gate, cost, c)` in
    `_cpu_uot.py` / `_cpu_balanced.py`).
  - That second part is the rejection channel, not cell-to-cell transport.

### Native pipelines (authors' preprocessing and settings, `run_external.py`)

| Method | Preprocessing | Settings | Input marginals → common scale |
|---|---|---|---|
| moscot balanced | log CP10k, PCA 50, `SinkhornProblem` | ε 1e-3, τ_a = τ_b = 1, scale_cost mean | uniform 1/n, 1/m (moscot default, normalised to 1): already common |
| moscot temporal | log CP10k, `TemporalProblem` (no proliferation key) | ε 1e-3, τ 1, scale_cost mean | uniform 1/n, 1/m: already common |
| moscot unbalanced | log CP10k, PCA 50, `SinkhornProblem` | ε 1e-2, τ_a = τ_b = 0.95 | uniform 1/n, 1/m: already common (plan total 0.17-0.73, never above 1) |
| CINEMA-OT tutorial | package `cinemaot_unweighted` | thres 0.5, smoothness 1e-5, eps 1e-3, dim 20 | `setr = 1/n`, `setc = 1/m`: already common. Its stopping tolerance is 1e-3 absolute per row/column, larger than one cell's marginal (2e-4) |
| CINEMA-OT default | as tutorial | thres 0.15, smoothness 1e-4 | as tutorial |
| WOT | paper downsampling to 15,000 UMI, log CP10k, HVG (seurat, min_disp 1), local PCA 30 | ε 0.05, λ1 1, λ2 50, growth_iters 3 | map = R / J with row target G_i (learned growth, initial 1 per cell): about 1 unit per source cell. Fixed conversion to the common scale: **π / n** (n = source cells) **[check]** |

- CINEMA-OT fallback:
  - When the package returns NaN, the same objective is solved in POT's log-domain ε-scaling.
  - Marginals 1/n and 1/m; iteration cap 100, POT default.
- Not in Figure 2:
  - CINEMA-OTW: per-cell weights only, no coupling.
  - CellOT, OT-CFM, SB-CFM: maps, no coupling.

## 3. Metrics

### Metric 1: Rejection F1

- Positives: cells of a population with no counterpart on the other side.
- Read side:
  - source side for source lost;
  - target side for target emerged;
  - both sides in Case 3 (Supplementary).
- F1 = 2TP / (2TP + FP + FN), which equals 2PR / (P + R).
  - TP = 0 with positives present gives F1 = 0.
  - N/A only when the read side has no positive.
- Precision is N/A when nothing is rejected. It is reported in the table, not plotted.

| Method | Rejection decision |
|---|---|
| ConfidenceOT-UOT / -BOT | Its binary S1 gate, raw. The stored F1 table's "effective readout" (count this side as all rejected when the other side is wholly rejected) is **not** used. |
| UOT (entropic), moscot unbalanced | Per-cell normalised mass r_i = (Σ_j π_ij) / a_i = n · row sum; target r_j = m · column sum. Reject when r < 0.5. One cutoff for every method, level and side; never tuned. Refit job 1246630. |
| Balanced plans (Exact BOT, BOT, moscot balanced / temporal, CINEMA-OT ×2) | A balanced plan that meets its marginals has r = 1 for every cell, so nothing is rejected: F1 = 0. Per-cell masses of the native balanced plans were not stored, so this rests on the marginal constraint. **[check]** |
| WOT | N/A: no per-cell masses stored, and the earlier rule does not apply the cutoff to a growth-scaled map. **[check]** |

### Metric 2: Correct-group Mass Recovery

- Shared groups S = groups present on both sides.
- For each shared group g:
  - available masses A_g = Σ_{i in g} a_i and B_g = Σ_{j in g} b_j (input marginals, common scale);
  - capacity m*_g = min(A_g, B_g);
  - correct mass C_g = Σ_{i in g, j in g} π_ij, on the common scale.
- Recovery = Σ_{g in S} min(C_g, m*_g) / Σ_{g in S} m*_g.
  - The numerator is capped per group, so one group's excess cannot make up for another.
  - The denominator is fixed by the input marginals and the truth. It is never the method's transported mass.
- N/A when S is empty or the capacity is 0. Case 3 is always N/A and has no Recovery panel.
- 0 when nothing is transported between matching groups.
- Not a precision measure: excess or wrong-group transport elsewhere is not penalised.

| Method | π used for C_g | Source of C_g |
|---|---|---|
| Exact BOT, BOT, UOT | whole coupling | `TRANSITIONS_n5000.tsv` (S1, C1) |
| ConfidenceOT-UOT / -BOT | retained × retained block only; the rejection-cost mass is excluded **[check]** | refit job 1246645 (S1 couplings were not stored); `group_mass.tsv` (block and full both written) |
| moscot ×3, CINEMA-OT ×2 | whole coupling | `splatter_ext/rows/*/transitions.tsv` |
| WOT | whole map / n | `splatter_ext/rows/*/transitions.tsv` |

- A_g and B_g come from the independent coupling a ⊗ b of the same unit (`TRANSITIONS_n5000.tsv`, solver
  `independent`).
- The tables keep the raw C_g, m*_g, credited min(C_g, m*_g) and uncapped C_g / m*_g for every fit and group.

## 4. What is stored, and what is recomputed

| Quantity | Status |
|---|---|
| ConfidenceOT gates (S1, C1) | stored: `METRICS_n5000.tsv` rejected fractions; per-cell gates for the panel g units |
| Group × group mass, internal plans and native methods | stored |
| Per-cell masses for UOT, moscot unbalanced | refit job **1246630** (pending): `cell_mass_cutoff_20261217`, 288 fits, check vs stored metrics |
| ConfidenceOT retained-block group mass, both backbones | refit job **1246645** (pending): `cot_group_mass_20261217`, 144 units, check vs stored S1 metrics (transported / asserted mass, false asserted share, rejected fractions) |
| Grid couplings | not used: they exist for UOT at every level but for BOT only at L0 and L6 |

## 5. Fits not used (both metrics), reported as "not converged", never as 0

- Rule: the solver reported non-convergence (moscot flag), or the plan failed its own marginal check (COMPARE_ALL flag
  "marginals not met"). **[check]**
- Excluded fits:
  - moscot balanced: 21;
  - moscot temporal: 23;
  - CINEMA-OT tutorial: 35, of which 32 are fallbacks at the iteration cap with plan mass about 1e-7 (marginal error
    1.0), 2 are package plans summing to 2,975 and 3,020, and 1 is above the balanced ceiling;
  - CINEMA-OT default: 1.
- Internal UOT and ConfidenceOT have no stored convergence status. The iteration cap counts as a result (earlier user
  rule).

## 6. Figure 2 layout

- a: design.
- b, c: F1, source lost (source side) and target emerged (target side).
- d, e, f: Correct-group Mass Recovery for all shared, source lost and target emerged.
- g: cell level, L5 simulation 1, both directions:
  - stored S1 gates and UMAP of the C1 coordinates;
  - the same units as before, chosen by the median-F1 rule.
- x axis: L0-L5 and L6. L6 averages its 6 arms within each simulation **[check]**. Mean ± s.d. over 3 simulations,
  categorical, with no connecting lines.
- Supplementary:
  - every one of the 12 conditions for both metrics;
  - Case 3 F1 for both sides, with Recovery N/A;
  - C1-C4 sensitivity of the ConfidenceOT-UOT gate F1.

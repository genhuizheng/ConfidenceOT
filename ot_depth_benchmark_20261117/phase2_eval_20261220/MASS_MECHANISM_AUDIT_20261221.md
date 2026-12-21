# Why ConfidenceOT loses effective matching mass: code audit, decomposition and local pilot (2026-12-21)

This is theory and audit only. No algorithm, metric or benchmark result was changed.

## 1. What M4-E / M4-R optimise (code: `src/confidenceot/_cpu_uot.py`, `_cpu_balanced.py`)

Joint objective over the plan pi >= 0 and binary gates delta (source) and eta (target):

    F(pi, delta, eta) = sum_ij pi_ij * Chat_ij  +  eps * KL(pi | a x b)  +  lambda_a * KL(pi 1 | a)  +  lambda_b * KL(pi^T 1 | b)
    Chat_ij = C_ij          if delta_i = eta_j = 1
            = c             otherwise                  (filtered_cost, _cpu_uot.py:358-371)

- **pi step.** KL-UOT on Chat for fixed gates (`solve_fixed_bidirectional_uot`, :374-414). The BOT backbone is the same with exact marginals (`solve_fixed_bidirectional_balanced_ot`, `_cpu_balanced.py:134-170`).
- **M4-E gate step** (exact Gauss-Seidel, :749-756 and :786-793). `delta_i = 1 iff sum_j pi_ij eta_j (C_ij - c) < 0`, within the budget bounds. Then `eta` is updated with the new delta.
- **M4-R.** The same gate step on counterfactual scores at the current potentials, with no monotone guarantee.

Rejection is therefore a **price on pairs**. A rejected cell keeps its marginal (exactly in BOT, KL-penalised in UOT), and that mass is still transported to real cells at the flat cost c.

## 2. Decomposition of the 216 Phase 2 fits (`out_v1/massf1_diag_full`, full couplings)

- Fits: ConfidenceOT-UOT and -BOT x Case 1 / lost / emerged x 12 settings x 3 replicates.
- Every part sums exactly to FN_m or FP_m.
- The table shows the case means **without the 6 empty effective couplings** (the rep102 gate failures, reported separately in section 6).

| | Case 1 BOT | Case 1 UOT | lost BOT | lost UOT | emerged BOT | emerged UOT |
|---|---|---|---|---|---|---|
| FN: gate false rejection | 0.063 | 0.038 | 0.035 | 0.027 | 0.067 | 0.051 |
| FN: UOT marginal relaxation | 0.000 | 0.194 | 0.000 | 0.167 | 0.000 | 0.179 |
| FN: retained mass sent to rejected cells | 0.064 | 0.023 | 0.082 | 0.050 | 0.064 | 0.021 |
| FN: cross-group | 0.030 | 0.024 | 0.020 | 0.015 | 0.022 | 0.018 |
| FP: off-diagonal | 0.041 | 0.034 | 0.027 | 0.021 | 0.030 | 0.025 |
| Mass precision | 0.944 | 0.941 | 0.956 | 0.956 | 0.954 | 0.952 |
| Mass recall | 0.801 | 0.665 | 0.805 | 0.641 | 0.801 | 0.654 |
| Mass-F1 | 0.863 | 0.778 | 0.860 | 0.757 | 0.867 | 0.774 |

Forced versus unforced loss of block mass (105 open fits per backbone):
- For any plan with exact marginals, the mass between retained and rejected cells is at least |R_S - R_T|. In BOT this forced part averages 0.111. It is excess on the larger side, so it does not by itself lower TP_m.
- The unforced part is min(R_S, R_T) - M_eff: mass that the smaller retained side could have kept inside the block.
  - BOT: 0.080. It correlates with BOT's "sent to rejected cells" FN term at r = 0.96.
  - UOT: 0.230, made up of relaxation plus leak.

## 3. Local pilot (N = 200 per side, replicate 1; mechanism only, not a benchmark result)

Script: `pilot_mass_mechanism_20261221.py`; output: `results/.../pilot_mass_mechanism_20261221/PILOT_mass_mechanism.tsv`.

**Design.**
- The production fit is run unchanged.
- The coordinates, cost (cosine / stored scale), c, eps and the final gates are then fixed, and only the transport step is re-solved with confidenceot's own solvers.
- The re-solve reproduces the stored coupling to at most 1.6e-7.

**MNN gate at N = 200.** The gate is closed in 6 of 9 units: L5 for all cases, and L6 with the target keeping 0.5. There nearly every cell is rejected and M_eff is 0.03-0.07. That is the gate-failure regime, not the mechanism studied here.

Gate-open units (L6, source keeps 0.5; Case 1 / lost / emerged):

| variant | total transported | M_eff | precision | recall | Mass-F1 |
|---|---|---|---|---|---|
| original UOT (lambda = 1) | 0.68 | 0.67-0.68 | 0.61-0.66 | 0.62-0.64 | 0.63-0.65 |
| lambda x 10 | 0.96 | 0.94-0.96 | 0.56-0.61 | 0.82-0.83 | 0.67-0.71 |
| lambda x 100 | 0.996 | 0.98-1.00 | 0.56-0.61 | 0.84-0.85 | 0.67-0.71 |
| retained-block UOT | 0.67-0.68 | 0.67-0.68 | 0.61-0.66 | 0.62-0.65 | 0.63-0.65 |
| retained-block BOT (marginals scaled to min(R_S, R_T) before solving) | 0.98-1.00 | 0.98-1.00 | 0.55-0.61 | 0.85 | 0.67-0.71 |

What the pilot shows:
- Relaxation is set by lambda. Raising lambda restores the mass, recall rises, precision falls and Mass-F1 rises.
- The rejection channel cannot be measured in these open units, because few cells are rejected there (M_eff is about equal to the total).
- In the closed-gate units the retained-block variants raise M_eff from about 0.04 to 0.13-0.19, so the channel dominates there.

## 4. Answers

**Q1. Why can rejected cells take retained cells' mass?**
- Gating does not remove mass. Rejected cells keep their marginals, and every pair that touches a rejected cell costs the same c.
- So the pi step has no preference for pairing rejected cells with rejected cells rather than with retained cells. For a retained target j, the share it receives from rejected sources is proportional to `sum_{i rej} a_i e^{u_i} e^{-c/eps}`, against `e^{-C_ij/eps}` from retained sources.
- With eps = 0.1 and gaps c - C_ij of a few tenths of the median-scaled cost, `e^{-(c-C)/eps}` is about 0.05-0.1. That share is not negligible, and it is amplified by the large potentials of rejected cells, which must place their mass somewhere.

**Q2. Must ConfidenceOT-BOT move mass between retained and rejected cells under exact marginals?**
- Only the amount |R_S - R_T| is forced.
- The rest of the observed leak (0.080) is not forced. At eps -> 0, with C_ij < c on compatible pairs, the LP would keep min(R_S, R_T) inside the block and pair the excess with rejected cells.
- The leak comes from the flat c together with entropic smoothing.
- This is why BOT's Mass-F1 is low without any relaxation. Its recall loss is gate false rejection (0.035-0.067), plus the unforced leak (0.064-0.082), plus cross-group loss (0.02-0.03).

**Q3. Is c structurally limited?**
- **Yes, structurally.**
  - c is a price on real pairs, not a sink, so rejected mass must flow through real cells.
  - The price is flat: retained-rejected and rejected-rejected pairs cost the same.
  - c has two jobs: it is the gate boundary (calibrated to 0.99 within-side acceptance) and it is the transport price. Tuning it for one changes the other.
- **The UOT relaxation is a parameter effect, not structural.** The KL-UOT scaling is `u = (a / K v)^{lambda/(lambda+eps)}`, so a cell's transported fraction is about exp(-f_i / lambda), with f_i its dual potential (about its transport cost). With lambda = 1 against a median-scaled cost this gives the observed row sums of 0.67-0.81. Raising lambda removes it (pilot).

**Q4. Can rejection and effective matching be separated inside the same joint optimisation, with no post-selection refit?**
Yes. Replace "pairs touching a rejected cell cost c" with explicit rejection mass (dustbins / slacks) and a support constraint:

> **Correction (same day, `DUSTBIN_THEORY_20261221.md`).** The statements above that "the gate step keeps its current form" and that the leak to the dustbin scales as e^{-(c-C)/eps} are wrong:
> - With explicit slacks, the exact gate update has a different coefficient. It also needs kappa > alpha, otherwise all-accepted is optimal.
> - The exact re-acceptance has an absorbing state.
> - With a linear slack price, slack appears only at a capped dual potential.
>
> See that document, sections 2-5.

    min  sum_ij pi_ij C_ij + c_S sum_i s_i + c_T sum_j t_j + eps H(pi)
    s.t. sum_j pi_ij + s_i = a_i,   sum_i pi_ij + t_j = b_j,   pi, s, t >= 0
         pi_ij = 0 unless delta_i = eta_j = 1      (support constraint)
         delta_i = 0  =>  s_i = a_i ;  eta_j = 0  =>  t_j = b_j

- **pi step.** Balanced entropic OT on the trusted block, augmented with one dummy row and one dummy column: costs c_T and c_S, capacities sum b and sum a, dummy-dummy cost 0. This is the standard partial-OT / dustbin construction.
- **Gate step.** Keeps its current form: accept i iff `sum_j pi_ij (C_ij - c_S) < 0`. But a rejected cell's mass now goes to the dustbin, never to a real cell.
- This is one objective: the exact variant keeps monotone block descent, and M_eff = sum pi_ij directly.
- The UOT version keeps KL penalties only as an alternative to the dustbin. It is not needed for feasibility.

**Q5. Feasibility and avoiding wrong matches when R_S != R_T.**
- **Feasibility.** The dustbins absorb any excess, so the problem is always feasible.
- **Avoiding wrong matches.** A pair (i, j) is used only if C_ij < c_S + c_T, the two dustbin prices it saves. Setting c_S = c_T = c / 2 reuses the calibrated boundary: a pair is matched iff C_ij < c, the rule the gate already applies.
- **Avoiding unnecessary loss.** Compatible pairs (C_ij < c) beat the dustbin at the LP optimum. With eps > 0 the leak to the dustbin scales as e^{-(c - C_ij)/eps}, so it is controlled by eps (or eps-scaling), not by marginal relaxation.
- **Imbalance.** Group-level imbalance (L5) and R_S != R_T go to the dustbin, not to rejected cells or to wrong groups (when C_cross > c).
- This is a proposal only. It has not been implemented or tested.

## 5. Gate failures (separate mechanism, not relaxation)

**N = 5000.** In rep102, the MNN gate stays closed (`open` False) in four Case 2 units: emerged L6 S0.25, T0.5 and T0.25, and lost L6 T0.25.
- Three of them give an empty effective coupling, so Mass-F1 is 0 for UOT and BOT alike. The lost T0.25 unit gives 0.006.
- They are the whole reason the L6 means drop. They come from the gate step (no MNN correction leads to near-total rejection), not from the pi step.

**N = 200 pilot.** The gate is closed in 6 of 9 units, with the same outcome.

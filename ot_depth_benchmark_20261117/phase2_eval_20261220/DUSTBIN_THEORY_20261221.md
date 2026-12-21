# Gated dustbin formulation for ConfidenceOT: derivation and analysis (2026-12-21, theory only)

No code is implemented and nothing in production is changed. This corrects one statement in `MASS_MECHANISM_AUDIT_20261221.md` (Q4): the original gate update can **not** be carried over unchanged (section 3).

## 1. Model G: objective and feasible set

Notation:
- Source cells i = 1..n with mass a_i > 0; target cells j = 1..m with mass b_j > 0; cost C_ij >= 0.
- Binary gates: delta in {0,1}^n (source) and eta in {0,1}^m (target).
- Plan pi >= 0, source slack s >= 0, target slack t >= 0.

Feasible set:

    (F1)  sum_j pi_ij + s_i = delta_i a_i              (an accepted source places its mass on targets or in its slack;
    (F2)  sum_i pi_ij + t_j = eta_j b_j                 a rejected one has row sum 0)
    (F3)  pi, s, t >= 0
    (F4)  L_S <= sum_i delta_i <= U_S,  L_T <= sum_j eta_j <= U_T      (the existing rejection-budget bounds)

The support constraint "pi_ij = 0 unless delta_i = eta_j = 1" is **implied** by F1-F3: if delta_i = 0, the row sums to 0 and pi >= 0.

Objective:

    F(pi, s, t, delta, eta) = sum_ij pi_ij C_ij
                            + kappa_S sum_i s_i + kappa_T sum_j t_j                          (unmatched mass of accepted cells)
                            + alpha_S sum_i (1 - delta_i) a_i + alpha_T sum_j (1 - eta_j) b_j (rejection price, whole cell)
                            + eps sum_ij [ pi_ij log(pi_ij / (a_i b_j)) - pi_ij + a_i b_j ]   (entropy relative to a x b)

There are two different prices:
- alpha: what a cell pays to leave the matching entirely;
- kappa: what an accepted cell pays per unit of mass that it does not match.

The problem is always feasible: pi = 0 with s = delta * a and t = eta * b satisfies F1-F3.

## 2. Q1: does the binary gate keep an independent role? (degeneracy)

Fix every variable except cell i.
- Rejecting i costs alpha_S a_i.
- Accepting i and sending all of its mass to its slack (pi_i. = 0, s_i = a_i) costs kappa_S a_i. This is always feasible, and it changes nothing else.

**Proposition 1.** If kappa_S <= alpha_S, accepting source i is never worse than rejecting it, whatever the other variables are. All-accepted is then a global optimum of the joint problem, the gates are redundant, and Model G reduces exactly to penalized partial OT (section 6). The same holds for targets.

So the gate has an independent role only if **kappa > alpha** (strictly): unmatched mass of an accepted cell costs more per unit than removing the whole cell. The dual form of the gate coefficient in section 3 reaches the same conclusion.

**All-rejected is not a degeneracy.** Accepting a source-target pair with C_ij < alpha_S + alpha_T lowers F. The budget floors L_S and L_T stay as now.

**Interpretation of kappa > alpha.** "An accepted cell is expected to be matched." A cell that cannot place its mass at an average cost below about alpha is rejected as a whole cell. It is not half-matched.

## 3. Q2: deriving the gate update

**pi step** (gates fixed). The problem is convex in (pi, s, t), with a unique minimizer.

Dual over the accepted cells:

    max_{f, g}  sum_i a_i f_i + sum_j b_j g_j - eps sum_ij a_i b_j exp((f_i + g_j - C_ij) / eps)
    s.t.        f_i <= kappa_S,  g_j <= kappa_T

Primal recovery:

    pi_ij = a_i b_j exp((f_i + g_j - C_ij) / eps)
    s_i > 0  only if  f_i = kappa_S          (complementary slackness)

Coordinate ascent is "capped Sinkhorn":

    f_i <- min(kappa_S, -eps log sum_j b_j exp((g_j - C_ij) / eps))

The g update is symmetric. Consequences:
- Slack appears only when a cell's soft-min cost reaches its cap. This is threshold behaviour, not the per-cell fractional loss exp(-f_i/lambda) of KL-UOT, which caused the 0.17-0.19 relaxation loss.
- This corrects the "e^{-(c-C)/eps} leak to the dustbin" in the audit: with a linear slack price there is no smooth leak to the dustbin.

**M4-E gate step.** An exact block minimisation over (delta_i, row i), with every other row and the target gates fixed.

*Rejecting an accepted source i.* Its row goes to 0. The accepted targets it served absorb that mass in their slack (F2), which costs kappa_T per unit. Write r_i = sum_j pi_ij. Using the pi-step optimality,

    eps * pi_ij (log(pi_ij / (a_i b_j)) - 1) = pi_ij (f_i + g_j - C_ij) - eps pi_ij

The change in objective is

    Delta_i = F(reject i) - F(keep) = a_i (alpha_S - f_i) + sum_j pi_ij (kappa_T - g_j) + eps r_i

    reject i  iff  Delta_i < 0
    equivalently  a_i (f_i - alpha_S) > sum_j pi_ij (kappa_T - g_j) + eps r_i      (the right side is >= 0, since g_j <= kappa_T)

The new rule compares the source's dual price f_i (its marginal cost of being matched) with its rejection price alpha_S. It also charges the slack that the freed targets must now pay, plus an entropic term eps r_i.

Because f_i <= kappa_S, if kappa_S <= alpha_S then Delta_i > 0 always and no cell is ever rejected. This is Proposition 1 again.

It is **not** the original coefficient `sum_j pi_ij eta_j (C_ij - c)` (`_cpu_uot.py:749-756`). The original assumes the plan is held fixed while the pair prices switch from C to c. In Model G the plan cannot be held fixed when a cell is rejected (F1 forces its row to 0), and the freed target mass has to go somewhere.

*Rejecting several sources at once.* With the plan otherwise fixed, the changes add up exactly. The target slacks are linear in pi and the entropy is separable by entry, so the combined change is sum_i Delta_i. A simultaneous rejection step, including a budget-constrained top-k selection, is therefore an exact minimiser over the rejection moves.

*Re-accepting a rejected source i* (plan rows of the other sources fixed). Its new row can only use the free target capacity t_j. The best response solves

    min_{0 <= pi_ij <= t_j, sum_j pi_ij <= a_i}
        sum_j pi_ij (C_ij - kappa_T) + eps sum_j [pi_ij log(pi_ij / (a_i b_j)) - pi_ij] + kappa_S (a_i - sum_j pi_ij)

The solution is closed form: pi_ij = min(t_j, a_i b_j exp((f - (C_ij - kappa_T)) / eps)), with the row potential f <= kappa_S set by water-filling. Accept i if this value is below alpha_S a_i.

Two acceptances that compete for the same t_j do not add up, so acceptances must be applied sequentially, updating t after each.

*Target gate step.* Symmetric, using the plan as modified by the source step (Gauss-Seidel order, as in the current code).

**M4-R.** The analogue uses counterfactual scores at the current potentials. For a source i:

    phi_i = -eps log sum_j b_j exp((g_j - C_ij) / eps)       (soft-min cost of buying target mass at the current prices g)

Accept or keep i if min(kappa_S, phi_i) < alpha_S, roughly. This ignores the capacity limits, so, as with the current M4-R, it has no monotone guarantee.

## 4. Q3: can monotone descent of M4-E still be proven?

Yes, if the steps are ordered as follows:
- **(a) pi step.** Exact convex minimisation over (pi, s, t) with the gates fixed: F does not increase.
- **(b) Rejection moves.** Applied simultaneously. Exact under additivity (section 3), so F does not increase, including the top-k selection under the budget bounds.
- **(c) Re-acceptance moves.** Applied one cell at a time, each with its exact best response into the free capacity: F does not increase.
- **(d) Target step.** The same moves on the target side.

F is bounded below and there are finitely many gate configurations. With "keep the old gate on ties" and only strictly improving flips, the gates stop changing after finitely many outer iterations. The result is a block-coordinate (partial) minimum, not a global one.

Caveats:
- The descent holds up to the Sinkhorn tolerance in (a), as it does now.
- A forced acceptance from the budget floor is a minimiser within the constrained feasible set, so it does not break descent.

## 5. Q4: letting rejected cells re-enter without an absorbing state

**The exact update has an absorbing state.** The best response of a rejected cell can only use free target capacity t. When the pi step saturates the targets (t about 0, typical when kappa_T is large), the best re-entry value is kappa_S a_i > alpha_S a_i. Since kappa > alpha is required (section 2), the cell can never return.

**The original model avoids this.** Rejected cells keep their mass in the plan, paired at the flat cost c, so their gate coefficient is always defined and they can be re-accepted. That same mechanism is the "retained mass sent to rejected cells" leak measured in the audit (BOT 0.064-0.082). Re-entry and the leak are two sides of one design choice.

Options for Model G:
- **(i) Dual-price re-entry (M4-R style).** Propose re-entry when phi_i < alpha_S. There is no absorbing state, but no monotone guarantee either.
- **(ii) Safeguarded re-entry (proposed).**
  - Propose by phi_i, then re-solve the pi step with the flipped gates.
  - Keep the flips only if F decreases; otherwise halve the proposed set and retry (backtracking).
  - Each accepted change lowers F, so descent holds and termination is finite. Rejected cells are re-evaluated every round through phi, so there is no absorbing state.
  - Cost: extra pi solves for proposal batches.
- **(iii) Ghost access.** Let rejected cells keep a dual price without mass. This is (i) in another form.

## 6. Q5: Model G versus penalized partial OT, and what remains specific to ConfidenceOT

**Penalized (dustbin) partial OT (P-POT):**

    min  <C, pi> + kappa_S (sum a - sum pi) + kappa_T (sum b - sum pi) + eps Omega(pi)
    s.t. pi 1 <= a,  pi^T 1 <= b

- It is convex, and its rejection is per unit of mass: a cell can be half matched.
- It is the outlier-robust OT of the TV-relaxed form.
- Model G with every gate fixed at 1, or with kappa <= alpha (Proposition 1), is exactly P-POT.

**What Model G adds only when kappa > alpha:**
1. A cell-level binary decision coupled to the transport in one objective, a mixed-integer problem rather than a convex one. Accepted cells are expected to be matched, so a cell is in or out, never fractional.
2. A rejection price set statistically. alpha comes from the existing within-side null calibration (0.99 acceptance); P-POT has no principled price.
3. Bidirectional gating with budget bounds and an exact descent scheme (section 4).

If kappa <= alpha, ConfidenceOT collapses to P-POT plus rounding, and none of points 1-3 is distinct. In mass terms, the matching inside the accepted support **is** P-POT. The distinct part is the gate, its calibration and the kappa > alpha semantics.

**Relation to the current model.**
- In the current filtered-cost M4, a retained cell's mass sent to any rejected partner costs c, which is the price paid for rejected mass. The current model therefore behaves like a dustbin model whose dustbin is made of real rejected cells, with kappa = alpha = c.
- That explains the leak.
- The gate is not degenerate there, because rejection also re-prices the rejected cell's existing pairs from C to c.

**Window for the prices.** In L5, part of a shared group's mass has no capacity on the other side. That mass should go to the slack, not to another group. This holds if kappa_S + kappa_T < C_cross (cross-group cost), while kappa > alpha keeps the gate. The window is

    alpha < kappa < C_cross / 2     (symmetric prices)

It is non-empty only if alpha < C_cross / 2. This can be checked against the stored cost distributions before any implementation.

## 7. A local pilot to consider next (not run)

Outside production code, on the local N = 200 gate-open units (the closed-gate units reported separately), implement Model G with capped Sinkhorn, and:
- check Proposition 1 numerically (kappa <= alpha gives all-accepted);
- check the descent of the exact scheme, and the absorbing state with versus without safeguarded re-entry;
- compare Rejection F1, Mass precision / recall / F1 and transported mass with the current M4-E on the same units, fixed cost and calibrated c;
- scan kappa over the window of section 6.

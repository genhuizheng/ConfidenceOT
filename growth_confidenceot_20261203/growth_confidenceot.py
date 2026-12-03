"""Growth-aware ConfidenceOT: four ways (A-D) to put a WOT-style growth rate into a ConfidenceOT fit.

Standalone wrapper around the existing public API (confidenceot.ConfidenceOT, confidenceot._cpu_uot.
refit_post_selection_uot). It does not modify src/; see DESIGN.md in this folder for the reasoning, the
calibration consequences and the evaluation plan.

Growth (Schiebinger et al., Cell 2019, "Optimal-transport analysis of single-cell gene expression identifies
developmental trajectories in reprogramming"):
    g_i = exp((beta_i - delta_i) * dt),   a~_i = a_i * g_i
beta_i / delta_i: proliferation / apoptosis rates mapped from per-cell signature scores by a logistic curve.

    A  prior     growth in the source marginal, fixed from signatures; gate and pairing both see it.
    B  learned   A, then g updated from the fitted row mass of retained cells, a fixed number of rounds.
    C  post-gate gate fitted with uniform marginals (production gate, unchanged); growth only in the refit of the
                 coupling on the retained endpoints.
    D  geometry  proliferation / apoptosis programmes regressed out of the embedding the cost is built from, and
                 the growth put into the marginal (A on the new cost). The cost changes, so it needs its own
                 calibration (DESIGN.md).

The solver renormalises weights to sum 1 (confidenceot.cuda._weights, _cpu_uot._marginal), so only relative growth
between source cells enters; overall population growth does not.

Smoke test (synthetic data, CPU):  python -I growth_confidenceot.py
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Sequence

import numpy as np

from confidenceot import ConfidenceOT
from confidenceot._cpu_uot import refit_post_selection_uot


# ---------------------------------------------------------------- growth rate
@dataclass(frozen=True)
class RateCurve:
    """WOT's generalised logistic (Notebook-2, gen_logistic): rate_min + (rate_max - rate_min) / (1 + exp(-k (s - center))),
    k = 4 / width."""
    rate_min: float
    rate_max: float
    center: float
    width: float

    def __call__(self, score: np.ndarray) -> np.ndarray:
        if not (self.rate_max >= self.rate_min >= 0 and self.width > 0):
            raise ValueError("need rate_max >= rate_min >= 0 and width > 0")
        k = 4.0 / self.width
        return self.rate_min + (self.rate_max - self.rate_min) / (1.0 + np.exp(-k * (np.asarray(score, float) - self.center)))


# WOT defaults, read 2026-12-03 from broadinstitute/wot master, notebooks/Notebook-2-compute-transport-maps.ipynb
# (beta(): max 1.7, min 0.3, center 0.25, width 0.5; delta(): max 1.7, min 0.3, center 0.1, width 0.2). The notebook
# says they were set for its reprogramming data (doubling every 9 to 60 hours); used unchanged here (user 2026-12-03).
WOT_BIRTH = RateCurve(rate_min=0.3, rate_max=1.7, center=0.25, width=0.5)
WOT_DEATH = RateCurve(rate_min=0.3, rate_max=1.7, center=0.1, width=0.2)


def signature_score(log_expr: np.ndarray, genes: Sequence[str], gene_set: Sequence[str], max_z: float = 5.0,
                    min_genes: int = 5) -> np.ndarray:
    """WOT's mean_z_score (wot/gene_set_scores.py): z-score each gene of the set over the cells passed in, set a zero
    standard deviation's z to 0, clip at +-max_z, average over the set's genes. Pass source and target together so
    both sides share one scale. Gene symbols are matched case-insensitively (WOT's lists are mouse symbols; the Quinn
    data are human). Fewer than min_genes present is an error, reported, not patched."""
    X = np.asarray(log_expr, float)
    want = {str(g).upper() for g in gene_set}
    idx = [i for i, g in enumerate(genes) if str(g).upper() in want]
    if len(idx) < min_genes:
        raise ValueError(f"only {len(idx)} genes of the set are present")
    sub = X[:, idx]
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (sub - sub.mean(axis=0)) / sub.std(axis=0)
    z[~np.isfinite(z)] = 0.0
    return np.clip(z, -max_z, max_z).mean(axis=1)


def growth_weights(prolif_score: np.ndarray, apop_score: np.ndarray, dt: float,
                   birth: RateCurve, death: RateCurve) -> np.ndarray:
    """g_i = exp((beta_i - delta_i) dt) for the source cells. dt in the units the rate curves are per."""
    if not (np.isfinite(dt) and dt > 0):
        raise ValueError("dt must be a positive time; snapshot pairs (no dt) are not growth units")
    return np.exp((birth(prolif_score) - death(apop_score)) * float(dt))


# ---------------------------------------------------------------- results
@dataclass
class GrowthFit:
    approach: str
    coupling: np.ndarray            # n_source x n_target, zero outside the retained block for C
    source_gate: np.ndarray
    target_gate: np.ndarray
    source_growth: np.ndarray       # the g the final fit used (normalised to mean 1 over the source)
    history: list = field(default_factory=list)   # B: g per round; C: the stage-1 result


def _norm(g: np.ndarray) -> np.ndarray:
    g = np.asarray(g, float)
    if g.ndim != 1 or not np.all(np.isfinite(g)) or np.any(g <= 0):
        raise ValueError("growth must be positive and finite")
    return g / g.mean()


# ---------------------------------------------------------------- A: prior growth in the marginal
def fit_A(model: ConfidenceOT, cost: np.ndarray, g: np.ndarray) -> GrowthFit:
    g = _norm(g)
    r = model.fit(cost, source_weights=g)
    return GrowthFit("A_prior", r.coupling, r.source_gate, r.target_gate, g)


# ---------------------------------------------------------------- B: learned growth (WOT-style refinement)
def fit_B(model: ConfidenceOT, cost: np.ndarray, g0: np.ndarray, rounds: int = 2, shrink: float = 1.0) -> GrowthFit:
    """WOT's growth iterations (OTModel growth_iters = 3: g0 -> fit -> g1 -> fit -> g2 -> final fit). After each fit,
    for retained source cells,
        g_hat_i = g_i * row_mass_i / a~_i      (the growth the coupling itself implies, WOT's g1)
        g_new   = g0 ** (1 - shrink) * g_hat ** shrink     (shrink 1 = WOT: the inferred growth is the next input)
    rejected source cells keep g0 (WOT has no gate). rounds and shrink are fixed in advance, never chosen by a result.
    """
    if rounds < 1 or not 0 < shrink <= 1:
        raise ValueError("rounds >= 1 and 0 < shrink <= 1")
    g0 = _norm(g0); g = g0.copy(); hist = [g.copy()]
    r = None
    for _ in range(rounds):
        r = model.fit(cost, source_weights=g)
        a = g / g.sum()
        row = r.coupling.sum(axis=1)
        ghat = g0.copy()
        keep = r.source_gate & (row > 0)
        ghat[keep] = g[keep] * row[keep] / a[keep]
        ghat = _norm(ghat)
        g = _norm(g0 ** (1 - shrink) * ghat ** shrink)
        hist.append(g.copy())
    r = model.fit(cost, source_weights=g)
    return GrowthFit("B_learned", r.coupling, r.source_gate, r.target_gate, g, hist)


# ---------------------------------------------------------------- C: growth only after the gate
def fit_C(model: ConfidenceOT, cost: np.ndarray, g: np.ndarray) -> GrowthFit:
    """Stage 1 is the production fit (uniform marginals), so its gates are exactly today's gates.
    Stage 2 refits ordinary KL-UOT on the retained endpoints with the growth marginal (CPU, dense)."""
    g = _norm(g)
    r1 = model.fit(cost)
    r2 = refit_post_selection_uot(cost, r1.source_gate, r1.target_gate, epsilon=model.epsilon,
                                  lambda_a=model.lambda_a, lambda_b=model.lambda_b, source_weights=g,
                                  threshold=model.tolerance, max_iterations=model.max_iterations)
    P = np.zeros(cost.shape)
    P[np.ix_(r2.source_indices, r2.target_indices)] = r2.uot_result.coupling
    return GrowthFit("C_post_gate", P, r1.source_gate, r1.target_gate, g, [r1])


# ---------------------------------------------------------------- D: proliferation moved from geometry to mass
def regress_out(embedding: np.ndarray, scores: np.ndarray) -> np.ndarray:
    """Residual of the joint (source + target) embedding after least squares on the per-cell scores
    (proliferation, apoptosis; intercept included). No cell is removed. Build the cost from the residual with the
    production recipe (e.g. cosine), then calibrate that cost with the frozen protocol before fit_D."""
    X = np.asarray(embedding, float); S = np.column_stack([np.ones(len(X)), np.asarray(scores, float)])
    beta, *_ = np.linalg.lstsq(S, X, rcond=None)
    return X - S @ beta


def fit_D(model: ConfidenceOT, cost_residual: np.ndarray, g: np.ndarray) -> GrowthFit:
    out = fit_A(model, cost_residual, g)
    out.approach = "D_geometry_to_mass"
    return out


# ---------------------------------------------------------------- smoke test
def _smoke() -> None:
    rng = np.random.default_rng(0)
    # two shared populations; population 1 grows (target has 3x its share), nothing is missing
    src = np.r_[rng.normal(0, 1, (60, 5)), rng.normal(4, 1, (60, 5))]
    tgt = np.r_[rng.normal(0, 1, (40, 5)), rng.normal(4, 1, (120, 5))]
    cost = ((src[:, None, :] - tgt[None, :, :]) ** 2).sum(-1); cost /= np.median(cost)
    g = np.r_[np.ones(60), np.full(60, 3.0)]                      # oracle growth for the smoke test only
    m = ConfidenceOT(backbone="uot", variant="exact", rejection_cost=0.5, epsilon=0.05, device="cpu",
                     warn_on_terminal=False)
    base = m.fit(cost)
    print(f"baseline  : source rejected {1 - base.source_gate.mean():.3f}, target rejected {1 - base.target_gate.mean():.3f}, "
          f"mass from pop1 {base.coupling[60:].sum() / base.coupling.sum():.3f}")
    for f in (fit_A(m, cost, g), fit_B(m, cost, g), fit_C(m, cost, g)):
        print(f"{f.approach:10s}: source rejected {1 - f.source_gate.mean():.3f}, target rejected {1 - f.target_gate.mean():.3f}, "
              f"mass from pop1 {f.coupling[60:].sum() / f.coupling.sum():.3f}")
    emb = np.r_[src, tgt]; sc = np.r_[g, np.ones(len(tgt))][:, None]
    res = regress_out(emb, sc)
    cr = ((res[:120, None, :] - res[None, 120:, :]) ** 2).sum(-1); cr /= np.median(cr)
    f = fit_D(m, cr, g)
    print(f"{f.approach:10s}: source rejected {1 - f.source_gate.mean():.3f}, target rejected {1 - f.target_gate.mean():.3f}")


if __name__ == "__main__":
    _smoke()

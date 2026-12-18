"""Correct-group Mass Recovery: the eight cases of the user's specification (2026-12-17)."""
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ot_depth_benchmark_20261117"))
from mass_recovery import correct_group_mass_recovery as cgmr  # noqa: E402


def uniform(n):
    return np.full(n, 1.0 / n)


def diag_plan(gs, gt, a, b, scale=1.0):
    """Within-group product coupling with full capacity per group, times `scale`."""
    P = np.zeros((len(gs), len(gt)))
    for g in set(gs) & set(gt):
        i, j = np.flatnonzero(gs == g), np.flatnonzero(gt == g)
        cap = min(a[i].sum(), b[j].sum())
        P[np.ix_(i, j)] = cap * np.outer(a[i] / a[i].sum(), b[j] / b[j].sum())
    return P * scale


G2 = np.array(["G1"] * 4 + ["G2"] * 4)


def test_perfect_matching():
    a = b = uniform(8)
    r, _ = cgmr(diag_plan(G2, G2, a, b), G2, G2, a, b)
    assert r == pytest.approx(1.0)


def test_half_recovered():
    a = b = uniform(8)
    r, _ = cgmr(diag_plan(G2, G2, a, b, 0.5), G2, G2, a, b)
    assert r == pytest.approx(0.5)


def test_low_but_pure_transport_is_low():
    a = b = uniform(8)
    r, _ = cgmr(diag_plan(G2, G2, a, b, 1e-3), G2, G2, a, b)
    assert r == pytest.approx(1e-3)


def test_cross_group_gets_no_credit():
    a = b = uniform(8)
    P = np.zeros((8, 8)); P[:4, 4:] = 1 / 32; P[4:, :4] = 1 / 32
    r, tab = cgmr(P, G2, G2, a, b)
    assert r == 0.0 and (tab.credited == 0).all()


def test_overtransport_is_capped_per_group():
    a = b = uniform(8)
    P = diag_plan(G2, G2, a, b)
    P[:4, :4] *= 3.0                           # G1 carries 3x its capacity, G2 exact
    P[4:, 4:] *= 0.0                           # G2 recovers nothing
    r, tab = cgmr(P, G2, G2, a, b)
    assert r == pytest.approx(0.5)             # G1 credited at its capacity only; no compensation for G2
    g1 = tab.set_index("source_group").loc["G1"]
    assert g1.correct_mass == pytest.approx(1.5) and g1.credited == pytest.approx(0.5)


def test_unmatched_group_excluded_from_denominator():
    gs = np.array(["G1"] * 4 + ["G2"] * 4 + ["G3"] * 4); gt = G2
    a, b = uniform(12), uniform(8)
    r, tab = cgmr(diag_plan(gs, gt, a, b), gs, gt, a, b)
    assert set(tab.source_group) == {"G1", "G2"}
    assert tab.capacity.sum() == pytest.approx(2 / 3)   # min(1/3, 1/2) per shared group
    assert r == pytest.approx(1.0)


def test_no_shared_groups_is_nan():
    gs = np.array(["G1"] * 4); gt = np.array(["G3"] * 4)
    r, tab = cgmr(np.full((4, 4), 1 / 16), gs, gt, uniform(4), uniform(4))
    assert np.isnan(r) and len(tab) == 0


def test_zero_mass_with_shared_groups_is_zero():
    a = b = uniform(8)
    r, _ = cgmr(np.zeros((8, 8)), G2, G2, a, b)
    assert r == 0.0


def test_sparse_and_blockwise_equal_dense():
    rng = np.random.default_rng(0)
    gs = rng.choice(["G1", "G2", "G3"], 300); gt = rng.choice(["G1", "G2"], 200)
    P = rng.random((300, 200)) * (rng.random((300, 200)) < 0.1) / 3000
    a, b = uniform(300), uniform(200)
    r_dense, t_dense = cgmr(P, gs, gt, a, b)
    r_sparse, t_sparse = cgmr(sparse.csr_matrix(P), gs, gt, a, b)
    assert r_dense == pytest.approx(r_sparse)
    assert np.allclose(t_dense.correct_mass, t_sparse.correct_mass)

"""Correct-group Mass Recovery (user 2026-12-17).

    recovery = sum_{g in S} min(C_g, m*_g) / sum_{g in S} m*_g

S = ground-truth groups present on both sides (through `correspondence`, source group -> target group; identity on the
labels when None); A_g = sum of the source input marginal over group g, B_g = the same on the target, m*_g = min(A_g, B_g);
C_g = coupling mass between source cells of g and target cells of its counterpart. The coupling and the marginals must be
on one mass scale; the coupling is never rescaled here and the denominator never uses the transported mass.
Returns NaN when S is empty or the total capacity is 0. The cap applies to the credited mass only.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def _onehot(labels, groups):
    idx = {g: k for k, g in enumerate(groups)}
    from scipy import sparse
    rows = np.arange(len(labels))
    cols = np.array([idx[x] for x in labels])
    return sparse.csr_matrix((np.ones(len(labels)), (rows, cols)), shape=(len(labels), len(groups)))


def group_mass_matrix(P, gs, gt, block_rows: int = 4096) -> pd.DataFrame:
    """Group x group mass of a dense or sparse coupling, in row blocks (no copy of the full coupling)."""
    from scipy import sparse
    gs, gt = np.asarray(gs).astype(str), np.asarray(gt).astype(str)
    S, T = sorted(set(gs)), sorted(set(gt))
    Ot = _onehot(gt, T)
    M = np.zeros((len(S), len(T)))
    for lo in range(0, len(gs), block_rows):
        R = P[lo:lo + block_rows] @ Ot                  # block rows x target groups
        R = R.toarray() if sparse.issparse(R) else np.asarray(R, float)
        M += np.asarray(_onehot(gs[lo:lo + block_rows], S).T @ R)
    return pd.DataFrame(M, index=S, columns=T)


def recovery_from_group_mass(M: pd.DataFrame, A: pd.Series, B: pd.Series, correspondence: dict | None = None):
    """M: group x group coupling mass (rows source groups, columns target groups); A / B: input marginal mass per
    source / target group, on the same scale. Returns (recovery, per-group table)."""
    A = A[A > 0]; B = B[B > 0]
    corr = correspondence if correspondence is not None else {g: g for g in A.index}
    rows = []
    for gsrc, gtgt in corr.items():
        if gsrc not in A.index or gtgt not in B.index:
            continue
        cap = float(min(A[gsrc], B[gtgt]))
        c = float(M.loc[gsrc, gtgt]) if (gsrc in M.index and gtgt in M.columns) else 0.0
        rows.append({"source_group": gsrc, "target_group": gtgt, "A_g": float(A[gsrc]), "B_g": float(B[gtgt]),
                     "capacity": cap, "correct_mass": c, "credited": min(c, cap),
                     "uncapped_ratio": c / cap if cap > 0 else np.nan})
    tab = pd.DataFrame(rows, columns=["source_group", "target_group", "A_g", "B_g", "capacity", "correct_mass", "credited",
                                      "uncapped_ratio"])
    den = tab.capacity.sum()
    rec = float(tab.credited.sum() / den) if len(tab) and den > 0 else np.nan
    return rec, tab


def correct_group_mass_recovery(P, gs, gt, a, b, correspondence: dict | None = None):
    """P: coupling (n x m, dense or scipy sparse) on the scale of a (n) and b (m); gs / gt: ground-truth groups."""
    gs, gt = np.asarray(gs).astype(str), np.asarray(gt).astype(str)
    a, b = np.asarray(a, float), np.asarray(b, float)
    assert P.shape == (len(gs), len(gt)) == (len(a), len(b))
    M = group_mass_matrix(P, gs, gt)
    A = pd.Series(a).groupby(gs).sum(); B = pd.Series(b).groupby(gt).sum()
    return recovery_from_group_mass(M, A, B, correspondence)

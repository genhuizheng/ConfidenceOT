"""Unified L0-L6 benchmark metrics (user 2026-12-18): Rejection F1 (cell level) and Correct-group Mass Recovery (mass level).
One implementation for every method; nothing here fits, tunes or reads a threshold from the truth.

Rejection decision per cell (user 2026-12-18, revised)
  ConfidenceOT M4-E / M4-R (gated=True): the effective coupling is pi_eff = delta_i eta_j pi_ij with the final binary
  gates delta (source), eta (target). PRIMARY = effective labels:
      both sides keep >= 1 cell  ->  each side's native gate (`rejected`, == ~retained);
      either side keeps no cell  ->  pi_eff = 0, every cell on BOTH sides is effectively rejected.
  One rule for every case; it never looks at the truth or the case. The native-gate F1 is kept as a diagnostic column.
  Methods without a native gate (gated=False: UOT, partial OT, balanced and native plans): no mass thresholding beyond
      r_i = (sum_j pi_ij) / a_i  (source),  r_j = (sum_i pi_ij) / b_j  (target);  rejected  <=>  r < 0.5.

Rejection F1 (positives = cells that should be rejected, i.e. ground-truth unmatched):
      F1 = 2 TP / (2 TP + FP + FN);  undefined (NaN) on a side with no positive.

Correct-group Mass Recovery (S = ground-truth shared groups; a_i = 1/n, b_j = 1/m for every method):
      A_g = sum_{i in g} a_i,  B_g = sum_{j in g} b_j,  m*_g = min(A_g, B_g),  m_g = sum_{i in g, j in g} pi_ij
      CMR = sum_{g in S} min(m_g, m*_g) / sum_{g in S} m*_g        (mass_recovery.recovery_from_group_mass)
  The denominator is the should-retain mass from the marginals and the truth, never the transported mass; cross-group
  and unmatched-group mass is not credited; each group is capped separately; continuous mass (no 0.5 cutoff).
  ConfidenceOT: pi restricted to retained x retained (the rejection channel is excluded).
  Undefined (NaN) when S is empty or sum m*_g = 0.

Primary readouts per case (everything else is diagnostic):
  Case 1 all shared        F1 N/A               CMR
  Case 2 source lost       F1 source            CMR
  Case 2 target emerged    F1 target            CMR
  Case 3 disjoint          F1 source and target CMR N/A
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from mass_recovery import group_mass_matrix, recovery_from_group_mass

CUTOFF = 0.5
CASE = {"Case1_all_shared": "all_shared", "Case2_source_unmatched": "population_lost",
        "Case2_target_unmatched": "population_emerged", "Case3_none_shared": "populations_disjoint",
        "all_shared": "all_shared", "population_lost": "population_lost", "population_emerged": "population_emerged",
        "populations_disjoint": "populations_disjoint"}
PRIMARY_F1 = {"all_shared": (), "population_lost": ("source",), "population_emerged": ("target",),
              "populations_disjoint": ("source", "target")}
PRIMARY_CMR = {"all_shared": True, "population_lost": True, "population_emerged": True, "populations_disjoint": False}


def case_key(case: str) -> str:
    return CASE[str(case)]


def mass_rejection(P, side: str) -> tuple[np.ndarray, np.ndarray]:
    """Relative transported mass r and the cutoff decision for one side of a coupling with a_i = 1/n, b_j = 1/m."""
    P = np.asarray(P, float)
    r = P.sum(1) * P.shape[0] if side == "source" else P.sum(0) * P.shape[1]
    return r, r < CUTOFF


def rejection_counts(rejected, should_reject) -> dict:
    """TP / FP / FN / TN and F1 for one side; precision, recall and FRR are diagnostics only."""
    rej = np.asarray(rejected, bool); pos = np.asarray(should_reject, bool)
    assert rej.shape == pos.shape
    tp, fp = int((rej & pos).sum()), int((rej & ~pos).sum())
    fn, tn = int((~rej & pos).sum()), int((~rej & ~pos).sum())
    npos, nneg = tp + fn, fp + tn
    return {"cells": int(len(pos)), "positives": npos, "rejected": int(rej.sum()), "tp": tp, "fp": fp, "fn": fn, "tn": tn,
            "f1": 2 * tp / (2 * tp + fp + fn) if npos else np.nan,
            "precision": tp / (tp + fp) if tp + fp else np.nan, "recall": tp / npos if npos else np.nan,
            "frr": fp / nneg if nneg else np.nan}


def shared_groups(gs, gt, rs=None, rt=None) -> list[str]:
    """Groups present on both sides; when should_reject is given, checks that they are exactly the non-rejectable ones."""
    gs, gt = np.asarray(gs).astype(str), np.asarray(gt).astype(str)
    S = sorted(set(gs) & set(gt))
    if rs is not None:
        assert set(gs[~np.asarray(rs, bool)]) | set(gt[~np.asarray(rt, bool)]) == set(S), "truth/group mismatch"
        assert not (set(gs[np.asarray(rs, bool)]) | set(gt[np.asarray(rt, bool)])) & set(S), "truth/group mismatch"
    return S


def capacities(gs, gt) -> tuple[pd.Series, pd.Series]:
    """A_g, B_g with a_i = 1/n, b_j = 1/m."""
    gs, gt = np.asarray(gs).astype(str), np.asarray(gt).astype(str)
    return (pd.Series(1.0 / len(gs), index=range(len(gs))).groupby(gs).sum(),
            pd.Series(1.0 / len(gt), index=range(len(gt))).groupby(gt).sum())


def cmr(M: pd.DataFrame, A: pd.Series, B: pd.Series, S) -> tuple[dict, pd.DataFrame]:
    """M: source-group x target-group mass on the common scale (ConfidenceOT: retained x retained block only)."""
    corr = {g: g for g in S}
    rec, tab = recovery_from_group_mass(M, A, B, corr)
    num, den = float(tab.credited.sum()) if len(tab) else 0.0, float(tab.capacity.sum()) if len(tab) else 0.0
    return {"cmr": rec, "cmr_numerator": num, "cmr_denominator": den,
            "cmr_uncapped_correct_mass": float(tab.correct_mass.sum()) if len(tab) else 0.0}, tab


def effective_labels(rej_s, rej_t) -> tuple[np.ndarray, np.ndarray, bool]:
    """ConfidenceOT effective rejection: if either side retains nothing the effective coupling is 0 and every cell on
    both sides is effectively rejected; otherwise the native gates."""
    rej_s, rej_t = np.asarray(rej_s, bool), np.asarray(rej_t, bool)
    empty = bool(rej_s.all() or rej_t.all())
    if empty:
        return np.ones_like(rej_s), np.ones_like(rej_t), True
    return rej_s, rej_t, False


def evaluate(case: str, src: pd.DataFrame, tgt: pd.DataFrame, M: pd.DataFrame | None, key: dict,
             gated: bool = False) -> tuple[list[dict], pd.DataFrame]:
    """src / tgt: one row per cell with columns group, should_reject, rejected (the method's own per-cell decision:
    native gate for ConfidenceOT, r < 0.5 otherwise); gated=True applies the ConfidenceOT effective rule.
    M: group mass (ConfidenceOT: retained x retained block; None when not available).
    Returns long rows (metric x side) and the per-group CMR table."""
    c = case_key(case)
    rows = []
    nat_s, nat_t = src.rejected.to_numpy(bool), tgt.rejected.to_numpy(bool)
    if gated:
        eff_s, eff_t, empty = effective_labels(nat_s, nat_t)
        rule = "effective (pi_eff = 0 -> both sides rejected)" if empty else "effective (= native gates)"
    else:
        eff_s, eff_t, empty, rule = nat_s, nat_t, False, "r < 0.5"
    for side, d, lab, nat in (("source", src, eff_s, nat_s), ("target", tgt, eff_t, nat_t)):
        pos = d.should_reject.to_numpy(bool)
        k = rejection_counts(lab, pos)
        n = rejection_counts(nat, pos)
        primary = side in PRIMARY_F1[c]
        st = ("ok" if k["positives"] else "undefined (no positives)") if primary else "N/A (case)"
        rows.append(key | {"metric": "F1", "side": side, "primary": primary, "status": st, "f1_rule": rule,
                           "effective_coupling_empty": empty, "value": k["f1"] if primary else np.nan} | k
                    | {"f1_effective": k["f1"] if gated else np.nan, "f1_native": n["f1"],
                       "tp_native": n["tp"], "fp_native": n["fp"], "fn_native": n["fn"], "rejected_native": n["rejected"]})
    gs, gt = src.group.astype(str).to_numpy(), tgt.group.astype(str).to_numpy()
    S = shared_groups(gs, gt, src.should_reject.to_numpy(bool), tgt.should_reject.to_numpy(bool))
    A, B = capacities(gs, gt)
    if M is None:
        rows.append(key | {"metric": "CMR", "side": "coupling", "primary": PRIMARY_CMR[c], "status": "no group mass",
                           "value": np.nan})
        return rows, pd.DataFrame()
    r, tab = cmr(M, A, B, S)
    if not PRIMARY_CMR[c]:
        st, val = "N/A (case)", np.nan
    else:
        st, val = ("ok" if np.isfinite(r["cmr"]) else "undefined (no should-retain mass)"), r["cmr"]
    rows.append(key | {"metric": "CMR", "side": "coupling", "primary": PRIMARY_CMR[c], "status": st, "value": val} | r
                | {"transported_mass_common_scale": float(M.values.sum()), "effective_coupling_empty": empty})
    return rows, tab.assign(**key)


def block_group_mass(P, gs, gt, keep_s, keep_t) -> pd.DataFrame:
    """ConfidenceOT retained x retained group mass (rejection channel excluded)."""
    P = np.asarray(P, float) * np.outer(np.asarray(keep_s, bool), np.asarray(keep_t, bool))
    return group_mass_matrix(P, gs, gt)

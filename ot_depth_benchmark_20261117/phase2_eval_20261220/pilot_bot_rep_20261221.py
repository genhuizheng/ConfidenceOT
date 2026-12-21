"""LOCAL PILOT (user 2026-12-21): find a representative N = 200 unit (MNN gate open, ConfidenceOT-BOT rejection
substantial and accurate) and, if one exists, compare on the same base cost:
  A  standard BOT (all cells)               B  ConfidenceOT-BOT (production M4-E, unchanged)
  C  A with B's final gate mask (no refit)  D  B's final gates fixed, ONE balanced solve on the retained block only;
     the two retained masses differ, so both block marginals are the retained cells' a_i / b_j scaled down to the common
     total min(R_S, R_T) before solving (user's instruction); never renormalised to 1; frozen metrics unchanged.
Diagnostic only; nothing in production, the metrics or any hyperparameter is changed.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_bot_rep_20261221.py

Candidates: local Splatter N = 200, replicate 1, Case 2 population_lost, levels L1-L4 (L0, L5 and L6 S0.25 were run
already in pilot_bot_mass_20261221 and none is representative). Representative: MNN gate open and source-side Rejection
F1 >= 0.8. Also reported per representative unit: c against the base-cost quantiles of correct-group, wrong-group and
unmatched pairs, and where the mass of the retained shared source cells goes in A and in B (same retained target group,
other retained group, rejected targets).
Writes OUT/PILOT_bot_rep.tsv (all candidates and experiments) and OUT/PILOT_bot_rep_cost.tsv.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pilot_bot_mass_20261221 as pb  # noqa: E402
import pilot_mass_mechanism_20261221 as pm  # noqa: E402

ROOT = pm.ROOT
OUT = ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_bot_mass_20261221"
LEVELS = ("L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb")


def main():
    os.environ["DIAG_SCRATCH"] = str(OUT / "_scratch"); os.environ["V3_BACKBONE"] = "balanced"
    os.chdir(ROOT)
    import wfull_min_rerun as wm
    from confidenceot._cpu_balanced import solve_fixed_bidirectional_balanced_ot
    res, costrows = [], []
    for lv in LEVELS:
        man = pd.read_csv(pb.LOCAL / lv / "manifest.csv")
        i = int(np.flatnonzero(man.biological_case.to_numpy() == "population_lost")[0]); r0 = man.iloc[i]
        row = {"level": lv, "replicate": 1, "pair_id": r0.pair_id, "biological_case": "population_lost",
               "case": pm.CASE_KEY["population_lost"], "manifest": str(pb.LOCAL / lv / "manifest.csv"), "index": i,
               "config_id": pm.SELECTED, "truth": str(pb.LOCAL / lv / str(r0.pair_id) / "truth" / "population_truth.tsv"),
               "out": str(OUT / "fits" / f"{lv}__population_lost")}
        wm.run_task(row, 4)
        fd = Path(row["out"]); rec = json.loads((fd / "record.json").read_text()); run = json.loads((fd / "run.json").read_text())
        cc = pd.read_csv(fd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
        cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
        tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
        trs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))]; trt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))]
        gs, gt = trs.group.to_numpy(), trt.group.to_numpy()
        pos_s, pos_t = trs.should_reject.astype(bool).to_numpy(), trt.should_reject.astype(bool).to_numpy()
        shared = sorted(set(gs[~pos_s]) & set(gt[~pos_t]))
        g_s, g_t = cs_.retained.astype(bool).to_numpy(), ct_.retained.astype(bool).to_numpy()
        empty = not g_s.any() or not g_t.any()
        ret_s, ret_t = (np.zeros_like(g_s), np.zeros_like(g_t)) if empty else (g_s, g_t)
        f1 = pb.rejection_f1(~ret_s, pos_s)
        XE, Yf, cos, is_open = pm.coordinates(row)
        key = {"level": lv, "case": "population_lost", "mnn_gate_open": is_open, "source_rejected": int((~g_s).sum()),
               "target_rejected": int((~g_t).sum()), "source_should_reject": int(pos_s.sum()), "rejection_f1_source": f1}
        representative = bool(is_open and not empty and f1 >= 0.8)
        key["representative"] = representative
        if not representative:
            res.append(key | {"experiment": "(screen only)"}); print(lv, "screened: not representative", key, flush=True)
            continue
        X, Y = XE.copy(), Yf.copy()
        if cos:
            X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
        C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
        assert abs(float(np.median(C)) - float(run["cost_median"])) < 1e-6 * max(1.0, abs(run["cost_median"]))
        fa = rec["fit_args"]; eps = float(fa[fa.index("--epsilon") + 1]); c = float(run["rejection_cost"])
        n, m = C.shape
        PB = np.load(fd / "coupling_m4e.npz")["coupling"].astype(np.float64)
        PA = solve_fixed_bidirectional_balanced_ot(C, np.ones(n, bool), np.ones(m, bool), rejection_cost=c, epsilon=eps,
                                                   max_iterations=200_000).coupling
        Cb = C[np.ix_(ret_s, ret_t)]
        tot = min(ret_s.sum() / n, ret_t.sum() / m)
        wa = np.full(Cb.shape[0], 1 / n) * tot / (ret_s.sum() / n); wb = np.full(Cb.shape[1], 1 / m) * tot / (ret_t.sum() / m)
        PD = np.zeros_like(C)
        PD[np.ix_(ret_s, ret_t)] = solve_fixed_bidirectional_balanced_ot(
            Cb, np.ones(Cb.shape[0], bool), np.ones(Cb.shape[1], bool), rejection_cost=c, epsilon=eps,
            source_weights=wa, target_weights=wb, normalize_weights=False, max_iterations=200_000).coupling
        rA_s, rA_t = PA.sum(1) * n < 0.5, PA.sum(0) * m < 0.5
        res.append(key | {"experiment": "A standard BOT"} | pb.readout(PA, ret_s, ret_t, gs, gt, pos_s, pos_t, shared,
                                                                        "population_lost", False, rA_s, rA_t))
        for name, P in (("B ConfidenceOT-BOT (M4-E)", PB), ("C A + B's final mask", PA),
                        ("D retained-block BOT (marginals to min(R_S, R_T))", PD)):
            res.append(key | {"experiment": name} | pb.readout(P, ret_s, ret_t, gs, gt, pos_s, pos_t, shared,
                                                                "population_lost", True, ~ret_s, ~ret_t))
        # cost structure and where the retained shared source mass goes
        same = gs[:, None] == gt[None, :]
        unm = pos_s[:, None] | pos_t[None, :]
        qs = lambda M: np.quantile(C[M], [0.1, 0.5, 0.9]) if M.any() else [np.nan] * 3  # noqa: E731
        q_ok, q_wrong, q_unm = qs(same & ~unm), qs(~same & ~unm), qs(unm)
        rows_sh = ret_s & ~pos_s
        dest = {}
        for nm, P in (("A", PA), ("B", PB)):
            Pr = P[rows_sh]
            dest[nm] = {"to_same_group_retained": float(Pr[:, ret_t & np.isin(gt, shared)][same[rows_sh][:, ret_t & np.isin(gt, shared)]].sum()),
                        "to_other_group_retained": float((Pr[:, ret_t] * ~same[rows_sh][:, ret_t]).sum()),
                        "to_rejected_targets": float(Pr[:, ~ret_t].sum())}
        costrows.append({"level": lv, "rejection_cost_c": c,
                         "C_correct_q10": q_ok[0], "C_correct_q50": q_ok[1], "C_correct_q90": q_ok[2],
                         "C_wrong_shared_q10": q_wrong[0], "C_wrong_shared_q50": q_wrong[1], "C_wrong_shared_q90": q_wrong[2],
                         "C_unmatched_q10": q_unm[0], "C_unmatched_q50": q_unm[1], "C_unmatched_q90": q_unm[2],
                         "frac_wrong_pairs_below_c": float((C[~same & ~unm] < c).mean()),
                         "frac_correct_pairs_below_c": float((C[same & ~unm] < c).mean()),
                         **{f"{k}_{nm}": v for nm, d in dest.items() for k, v in d.items()}})
        print(lv, "representative: A-D done", flush=True)
    pd.DataFrame(res).to_csv(OUT / "PILOT_bot_rep.tsv", sep="\t", index=False)
    pd.DataFrame(costrows).to_csv(OUT / "PILOT_bot_rep_cost.tsv", sep="\t", index=False)
    pd.set_option("display.width", 260)
    t = pd.DataFrame(res)
    cols = [c_ for c_ in ["level", "mnn_gate_open", "source_rejected", "source_should_reject", "target_rejected",
                          "rejection_f1_source", "experiment", "mass_f1", "mass_precision", "mass_recall", "correct_mass_TP_m",
                          "matchable_mass_M_star", "total_transported", "effective_retained_mass_M_eff", "M_RR", "M_RJ",
                          "M_JR", "M_JJ"] if c_ in t]
    print(t[cols].round(3).to_string())
    if costrows:
        print(pd.DataFrame(costrows).round(3).T.to_string())


if __name__ == "__main__":
    main()

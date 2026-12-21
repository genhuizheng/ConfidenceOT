"""LOCAL PILOT (user 2026-12-21): original M4-E vs original M4-R (ConfidenceOT-BOT), same base cost, N = 200.
Read-only on the production fits of pilot_bot_mass_20261221.py; no production code, metric or hyperparameter changes.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_bot_m4r_20261221.py [--out DIR]

Per unit (the 9 units of pilot_bot_mass_20261221: L0, L5, L6 source keeps 0.25 x Case 1 / lost / emerged):
  the base cost C rebuilt as in pilot_bot_mass_20261221; ConfidenceOT's own CPU solver
  (confidence_filtered_bidirectional_balanced_ot) is called with the arguments api.ConfidenceOT._fit_cpu passes for the
  production model (backbone balanced, rejection_cost and epsilon of the fit, rejection budget 0.95 per side, budget not
  enforced, no bounds, tolerance 1e-4, the library defaults otherwise), once with variant "exact" (M4-E) and once with
  "reversible" (M4-R), so that the gate histories are available.
Checks: the in-process M4-E reproduces the stored coupling and gates, the in-process M4-R reproduces the stored M4-R
gates, and the final coupling equals a fixed-gate solve with the final gates.
Readouts (frozen definitions; effective rule): Rejection F1 (Case 2 read side), Case 1 FRR (both sides, mean),
Mass-F1 / precision / recall, TP_m, M*, total, M_eff, blocks M_RR / M_RJ / M_JR / M_JJ under each method's own final
gates; outer iterations, outer converged, cycle detected; re-entry = cells rejected at some outer iteration and
accepted at a later one.
Units with the MNN gate closed (no correction) are flagged mnn_gate_open = False; units whose effective coupling is
empty are flagged.
Writes OUT/PILOT_m4e_m4r.tsv.
"""
from __future__ import annotations

import argparse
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


def reentry(history) -> int:
    """Cells rejected at some outer iteration and accepted at a later one."""
    H = np.asarray(history, dtype=bool)
    if H.shape[0] < 2:
        return 0
    seen_rej = np.zeros(H.shape[1], bool); back = np.zeros(H.shape[1], bool)
    for g in H:
        back |= seen_rej & g
        seen_rej |= ~g
    return int(back.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/"
                                         "pilot_bot_mass_20261221"))
    a = ap.parse_args()
    out = Path(a.out)
    os.chdir(ROOT)
    from confidenceot.api import ConfidenceOT
    from confidenceot._cpu_balanced import (confidence_filtered_bidirectional_balanced_ot as fit_bal,
                                            solve_fixed_bidirectional_balanced_ot)
    res = []
    for row in pb.units(out):
        fd = Path(row["out"]); assert (fd / "DONE").exists(), fd
        rec = json.loads((fd / "record.json").read_text()); run = json.loads((fd / "run.json").read_text())
        cc_all = pd.read_csv(fd / "cell_confidence.csv.gz")
        tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
        XE, Yf, cos, is_open = pm.coordinates(row)
        X, Y = XE.copy(), Yf.copy()
        if cos:
            X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
        C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
        fa = rec["fit_args"]; eps = float(fa[fa.index("--epsilon") + 1]); c = float(run["rejection_cost"])
        PB = np.load(fd / "coupling_m4e.npz")["coupling"].astype(np.float64)
        for method, variant in (("M4-E", "exact"), ("M4-R", "reversible")):
            model = ConfidenceOT(backbone="balanced", variant=variant, rejection_cost=c, epsilon=eps,
                                 source_rejection_budget=float(run["source_rejection_budget_cap"]),
                                 target_rejection_budget=float(run["target_rejection_budget_cap"]),
                                 enforce_rejection_budget=False, tolerance=float(fa[fa.index("--tolerance") + 1]),
                                 device="cpu")
            kw = model._solver_kwargs()
            r = fit_bal(C, rejection_cost=c, epsilon=eps, variant=variant, source_weights=None, target_weights=None,
                        initial_source_gate=None, initial_target_gate=None,
                        source_rejection_budget=kw["source_rejection_budget"],
                        target_rejection_budget=kw["target_rejection_budget"], enforce_budget=kw["enforce_budget"],
                        source_rejection_bounds=kw["source_rejection_bounds"],
                        target_rejection_bounds=kw["target_rejection_bounds"], tau_s=kw["tau"],
                        threshold=kw["threshold"], max_iterations=kw["max_iterations"],
                        max_outer_iterations=kw["max_outer_iterations"])
            cc = cc_all[cc_all.method == method]
            cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
            st_s, st_t = cs_.retained.astype(bool).to_numpy(), ct_.retained.astype(bool).to_numpy()
            g_s, g_t = np.asarray(r.source_gate, bool), np.asarray(r.target_gate, bool)
            trs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))]
            trt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))]
            gs, gt = trs.group.to_numpy(), trt.group.to_numpy()
            pos_s, pos_t = trs.should_reject.astype(bool).to_numpy(), trt.should_reject.astype(bool).to_numpy()
            shared = sorted(set(gs[~pos_s]) & set(gt[~pos_t]))
            empty = not g_s.any() or not g_t.any()
            ret_s, ret_t = (np.zeros_like(g_s), np.zeros_like(g_t)) if empty else (g_s, g_t)
            P = np.asarray(r.coupling, float)
            Pfix = solve_fixed_bidirectional_balanced_ot(C, g_s, g_t, rejection_cost=c, epsilon=eps,
                                                         max_iterations=200_000).coupling
            ro = pb.readout(P, ret_s, ret_t, gs, gt, pos_s, pos_t, shared, row["biological_case"], True, ~ret_s, ~ret_t)
            frr = np.nan
            if row["biological_case"] == "all_shared":
                frr = float(np.mean([(~ret_s).mean(), (~ret_t).mean()]))
            res.append({"level": row["level"], "case": row["biological_case"], "method": f"ConfidenceOT-BOT {method}",
                        "mnn_gate_open": is_open, "effective_coupling_empty": empty,
                        "source_rejected": int((~g_s).sum()), "target_rejected": int((~g_t).sum()),
                        "case1_frr": frr, **ro,
                        "outer_iterations": len(r.source_gate_history) - 1, "outer_converged": bool(r.outer_converged),
                        "cycle_detected": bool(r.cycle_detected),
                        "reentered_source": reentry(r.source_gate_history),
                        "reentered_target": reentry(r.target_gate_history),
                        "final_vs_fixed_gate_maxabs": float(np.abs(P - Pfix).max()),
                        "gates_equal_stored": bool((g_s == st_s).all() and (g_t == st_t).all()),
                        "coupling_vs_stored_maxabs": float(np.abs(P - PB).max()) if method == "M4-E" else np.nan})
        print(row["level"], row["biological_case"], "done", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(out / "PILOT_m4e_m4r.tsv", sep="\t", index=False)
    pd.set_option("display.width", 260)
    print(t[["level", "case", "method", "mnn_gate_open", "source_rejected", "target_rejected", "rejection_f1",
             "case1_frr", "mass_f1", "mass_precision", "mass_recall", "M_RR", "M_RJ", "M_JR", "M_JJ"]].round(3).to_string())
    print(t[["level", "case", "method", "outer_iterations", "outer_converged", "cycle_detected", "reentered_source",
             "reentered_target", "final_vs_fixed_gate_maxabs", "gates_equal_stored", "coupling_vs_stored_maxabs"]].to_string())


if __name__ == "__main__":
    main()

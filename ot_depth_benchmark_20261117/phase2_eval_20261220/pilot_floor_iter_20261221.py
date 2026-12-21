"""LOCAL PILOT (user 2026-12-21): cost floor inside the full iterative ConfidenceOT-BOT. N = 200, BOT only.
An experimental wrapper; production code, preprocessing, MNN gate, calibrated c, budgets and metrics are unchanged.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_floor_iter_20261221.py

Units: the 9 local units of pilot_bot_mass_20261221 (N = 200, replicate 1; L0, L5, L6 S0.25 x Case 1 / lost / emerged),
with the base cost C, calibrated c, eps, budgets and tolerance of each ConfidenceOT-BOT production fit.
Methods:
  1 Standard BOT on C, every cell (solve_fixed_bidirectional_balanced_ot with all gates 1)
  2 Original M4-E, 3 Original M4-R: the library (confidence_filtered_bidirectional_balanced_ot), as production calls it
  4 Cost-floor M4-E, 5 Cost-floor M4-R: wrapper() below = the library outer loop line for line (Gauss-Seidel order,
    warm start, budget-constrained constrained_gate_update, tau = 0, cycle detection, final re-solve when the gates
    changed), with ONE change: each transport solve uses
        Ctilde = delta_i eta_j C_ij + (1 - delta_i eta_j) max(C_ij, c)
    The gate coefficients keep the library formulas on the original C and the calibrated c (M4-E:
    sum_j pi_ij eta_j (C_ij - c); M4-R: partner_mass_i (cf_i - c), cf from the current potentials and C). This is an
    experimental rule; no monotone descent is claimed.
Check: wrapper() with the ORIGINAL filtered cost reproduces methods 2 and 3 (gates equal, coupling max |diff|).
Readouts (frozen definitions; ConfidenceOT effective block; Standard BOT whole coupling, rejection by r < 0.5):
Case 1 FRR, Case 2 Rejection F1, Mass-F1 / precision / recall, TP_m, M*, total, M_RR / M_RJ / M_JR / M_JJ,
avoidable RR loss min(R_S, R_T) - M_RR, outer iterations, converged, cycle, gate flips per outer iteration, re-entries.
Writes results/.../pilot_bot_mass_20261221/PILOT_floor_iter.tsv.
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
import pilot_bot_m4r_20261221 as pr  # noqa: E402
import pilot_mass_mechanism_20261221 as pm  # noqa: E402

ROOT = pm.ROOT
OUT = ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_bot_mass_20261221"


def wrapper(C, c, eps, variant, floor, kw):
    from confidenceot._cpu_balanced import (_counterfactual_losses, _partner_losses,
                                            solve_fixed_bidirectional_balanced_ot)
    from confidenceot._cpu_uot import (bounded_gate_counts, constrained_gate_update, resolve_rejection_bounds,
                                       _rejection_budget)
    n, m = C.shape
    s_int = resolve_rejection_bounds(kw["source_rejection_bounds"], legacy_budget=_rejection_budget(
        kw["source_rejection_budget"], name="s"), enforce_legacy_budget=kw["enforce_budget"], name="s")
    t_int = resolve_rejection_bounds(kw["target_rejection_bounds"], legacy_budget=_rejection_budget(
        kw["target_rejection_budget"], name="t"), enforce_legacy_budget=kw["enforce_budget"], name="t")
    s_min, s_max = bounded_gate_counts(n, s_int); t_min, t_max = bounded_gate_counts(m, t_int)
    sg, tg = np.ones(n, bool), np.ones(m, bool)
    hist_s, hist_t, flips = [sg.copy()], [tg.copy()], []
    seen = {(sg.tobytes(), tg.tobytes()): 0}
    warm = None; converged = cycle = False; result = None; solved = (sg.copy(), tg.copy())

    def solve(sg_, tg_, warm_):
        if floor:
            trusted = sg_[:, None] & tg_[None, :]
            Ct = np.where(trusted, C, np.maximum(C, c))
            return solve_fixed_bidirectional_balanced_ot(Ct, np.ones(n, bool), np.ones(m, bool), rejection_cost=c,
                                                        epsilon=eps, threshold=kw["threshold"],
                                                        max_iterations=kw["max_iterations"], warm_start=warm_)
        return solve_fixed_bidirectional_balanced_ot(C, sg_, tg_, rejection_cost=c, epsilon=eps,
                                                    threshold=kw["threshold"], max_iterations=kw["max_iterations"],
                                                    warm_start=warm_)

    outer = 0
    for outer in range(kw["max_outer_iterations"]):
        solved = (sg.copy(), tg.copy())
        result = solve(sg, tg, warm)
        if not result.converged:
            raise RuntimeError(f"inner solve failed at outer {outer}")
        _, _, s_pm, _ = _partner_losses(result.coupling, C, sg, tg)
        s_cf, t_cf = _counterfactual_losses(result, C)
        prev_s, prev_t = sg.copy(), tg.copy()
        s_coef = (np.sum(result.coupling * tg[None, :] * (C - c), axis=1) if variant == "exact" else s_pm * (s_cf - c))
        sg = constrained_gate_update(s_coef, sg, min_accepted=s_min, max_accepted=s_max, tau_s=kw["tau"],
                                     tolerance_scale=s_pm).gate
        _, _, _, t_pm = _partner_losses(result.coupling, C, sg, tg)
        t_coef = (np.sum(result.coupling * sg[:, None] * (C - c), axis=0) if variant == "exact" else t_pm * (t_cf - c))
        tg = constrained_gate_update(t_coef, tg, min_accepted=t_min, max_accepted=t_max, tau_s=kw["tau"],
                                     tolerance_scale=t_pm).gate
        hist_s.append(sg.copy()); hist_t.append(tg.copy())
        flips.append(int((sg != prev_s).sum() + (tg != prev_t).sum()))
        if np.array_equal(sg, prev_s) and np.array_equal(tg, prev_t):
            converged = True; break
        key = (sg.tobytes(), tg.tobytes())
        if key in seen:
            cycle = True
        else:
            seen[key] = outer + 1
        warm = (result.log_source_scaling.copy(), result.log_target_scaling.copy())
    if not (np.array_equal(solved[0], sg) and np.array_equal(solved[1], tg)):
        result = solve(sg, tg, (result.log_source_scaling, result.log_target_scaling))
    return {"coupling": np.asarray(result.coupling, float), "source_gate": sg, "target_gate": tg,
            "hist_s": hist_s, "hist_t": hist_t, "flips": flips, "outer": outer + 1, "converged": converged,
            "cycle": cycle}


def main():
    os.chdir(ROOT)
    from confidenceot.api import ConfidenceOT
    from confidenceot._cpu_balanced import (confidence_filtered_bidirectional_balanced_ot as fit_bal,
                                            solve_fixed_bidirectional_balanced_ot)
    res = []
    for row in pb.units(OUT):
        fd = Path(row["out"]); assert (fd / "DONE").exists(), fd
        rec = json.loads((fd / "record.json").read_text()); run = json.loads((fd / "run.json").read_text())
        fa = rec["fit_args"]; assert fa[fa.index("--backbone") + 1] == "balanced"
        eps = float(fa[fa.index("--epsilon") + 1]); c = float(run["rejection_cost"])
        cc = pd.read_csv(fd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
        cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
        tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
        trs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))]; trt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))]
        gs, gt = trs.group.to_numpy(), trt.group.to_numpy()
        pos_s, pos_t = trs.should_reject.astype(bool).to_numpy(), trt.should_reject.astype(bool).to_numpy()
        shared = sorted(set(gs[~pos_s]) & set(gt[~pos_t]))
        XE, Yf, cos, is_open = pm.coordinates(row)
        X, Y = XE.copy(), Yf.copy()
        if cos:
            X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
        C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
        n, m = C.shape
        model = ConfidenceOT(backbone="balanced", variant="exact", rejection_cost=c, epsilon=eps,
                             source_rejection_budget=float(run["source_rejection_budget_cap"]),
                             target_rejection_budget=float(run["target_rejection_budget_cap"]),
                             enforce_rejection_budget=False, tolerance=float(fa[fa.index("--tolerance") + 1]), device="cpu")
        kw = model._solver_kwargs()
        key = {"level": row["level"], "case": row["biological_case"], "mnn_gate_open": is_open, "rejection_cost_c": c}

        def record(name, P, sg_, tg_, extra):
            empty = not sg_.any() or not tg_.any()
            ret_s, ret_t = (np.zeros(n, bool), np.zeros(m, bool)) if empty else (sg_, tg_)
            ro = pb.readout(P, ret_s, ret_t, gs, gt, pos_s, pos_t, shared, row["biological_case"], True, ~ret_s, ~ret_t)
            frr = float(np.mean([(~ret_s & ~pos_s).sum() / max(1, (~pos_s).sum()),
                                 (~ret_t & ~pos_t).sum() / max(1, (~pos_t).sum())])) if row["biological_case"] == "all_shared" else np.nan
            rs, rt = ret_s.sum() / n, ret_t.sum() / m
            res.append(key | {"method": name, "source_rejected": int((~sg_).sum()), "target_rejected": int((~tg_).sum()),
                              "effective_coupling_empty": empty, "case1_frr": frr, **ro,
                              "avoidable_RR_loss": min(rs, rt) - ro["M_RR"]} | extra)

        PA = solve_fixed_bidirectional_balanced_ot(C, np.ones(n, bool), np.ones(m, bool), rejection_cost=c, epsilon=eps,
                                                   max_iterations=200_000).coupling
        rA_s, rA_t = PA.sum(1) * n < 0.5, PA.sum(0) * m < 0.5
        roA = pb.readout(PA, np.ones(n, bool), np.ones(m, bool), gs, gt, pos_s, pos_t, shared, row["biological_case"],
                         False, rA_s, rA_t)
        res.append(key | {"method": "1 Standard BOT", "source_rejected": int(rA_s.sum()), "target_rejected": int(rA_t.sum()),
                          "case1_frr": 0.0 if row["biological_case"] == "all_shared" else np.nan, **roA})
        for variant, lab in (("exact", "M4-E"), ("reversible", "M4-R")):
            lib = fit_bal(C, rejection_cost=c, epsilon=eps, variant=variant, source_weights=None, target_weights=None,
                          initial_source_gate=None, initial_target_gate=None,
                          source_rejection_budget=kw["source_rejection_budget"],
                          target_rejection_budget=kw["target_rejection_budget"], enforce_budget=kw["enforce_budget"],
                          source_rejection_bounds=kw["source_rejection_bounds"],
                          target_rejection_bounds=kw["target_rejection_bounds"], tau_s=kw["tau"],
                          threshold=kw["threshold"], max_iterations=kw["max_iterations"],
                          max_outer_iterations=kw["max_outer_iterations"])
            chk = wrapper(C, c, eps, variant, False, kw)
            check = {"wrapper_reproduces_library_gates": bool(np.array_equal(chk["source_gate"], lib.source_gate)
                                                              and np.array_equal(chk["target_gate"], lib.target_gate)),
                     "wrapper_vs_library_coupling_maxabs": float(np.abs(chk["coupling"] - lib.coupling).max())}
            record(f"{'2' if lab == 'M4-E' else '3'} Original {lab}", np.asarray(lib.coupling, float),
                   np.asarray(lib.source_gate, bool), np.asarray(lib.target_gate, bool),
                   {"outer_iterations": len(lib.source_gate_history) - 1, "outer_converged": bool(lib.outer_converged),
                    "cycle_detected": bool(lib.cycle_detected), "reentered_source": pr.reentry(lib.source_gate_history),
                    "reentered_target": pr.reentry(lib.target_gate_history),
                    "gate_flips_per_outer": ";".join(str(int((a != b).sum() + (x != y).sum())) for a, b, x, y in zip(
                        lib.source_gate_history[1:], lib.source_gate_history[:-1], lib.target_gate_history[1:],
                        lib.target_gate_history[:-1]))} | check)
            fl = wrapper(C, c, eps, variant, True, kw)
            record(f"{'4' if lab == 'M4-E' else '5'} Cost-floor {lab}", fl["coupling"], fl["source_gate"], fl["target_gate"],
                   {"outer_iterations": fl["outer"], "outer_converged": fl["converged"], "cycle_detected": fl["cycle"],
                    "reentered_source": pr.reentry(fl["hist_s"]), "reentered_target": pr.reentry(fl["hist_t"]),
                    "gate_flips_per_outer": ";".join(map(str, fl["flips"]))})
        print(row["level"], row["biological_case"], "done", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(OUT / "PILOT_floor_iter.tsv", sep="\t", index=False)
    pd.set_option("display.width", 300)
    print(t[["level", "case", "method", "mnn_gate_open", "source_rejected", "target_rejected", "case1_frr", "rejection_f1",
             "mass_f1", "mass_precision", "mass_recall", "M_RR", "M_RJ", "M_JR", "M_JJ", "avoidable_RR_loss"]].round(3).to_string())
    print(t[["level", "case", "method", "outer_iterations", "outer_converged", "cycle_detected", "reentered_source",
             "reentered_target", "gate_flips_per_outer", "wrapper_reproduces_library_gates",
             "wrapper_vs_library_coupling_maxabs"]].to_string())


if __name__ == "__main__":
    main()

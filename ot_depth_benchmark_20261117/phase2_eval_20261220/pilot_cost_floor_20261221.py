"""LOCAL PILOT (user 2026-12-21): does a cost floor on rejected pairs reduce avoidable RJ / JR transport and improve
Mass-F1? N = 200, fixed gates, one solve per variant. Diagnostic only; production code, gates, c, preprocessing,
MNN correction, eps, lambda, marginals and metrics are all unchanged.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_cost_floor_20261221.py

Units: the 9 local units of pilot_bot_mass_20261221 (N = 200, replicate 1; L0, L5, L6 source keeps 0.25 x Case 1 /
lost / emerged). Backbones: BOT (the existing production ConfidenceOT-BOT fits) and UOT (production ConfidenceOT-UOT
fits run the same way, unchanged). Each backbone uses its own fit's base cost C (rebuilt; its median is compared with the
stored one and recorded; the decisive check is that 'original' with the fit gates reproduces the stored coupling), calibrated c, eps and lambda.
Gates (fixed, never updated):
  fit     the fit's final M4-E gates (effective rule)
  oracle  ground truth: a cell is retained iff it has a counterpart (should_reject False). DIAGNOSTIC ONLY: not part of
          ConfidenceOT, not in any benchmark, not used for selection or calibration; reported separately.
Cost variants (user 2026-12-21):
  original    Ctilde_ij = C_ij if delta_i eta_j = 1, else c
  cost_floor  Ctilde_ij = C_ij if delta_i eta_j = 1, else max(C_ij, c)
Each is solved once with confidenceot's fixed-gate solver on Ctilde (all entries open, so the matrix passed is the
optimisation cost): solve_fixed_bidirectional_balanced_ot (BOT) or solve_fixed_bidirectional_uot (UOT, lambda of the
fit), weights a_i = 1/n, b_j = 1/m as in production. 'original' with the fit gates reproduces the stored M4-E coupling
(checked).
Readouts (frozen definitions; ConfidenceOT effective block): Mass-F1, precision, recall, TP_m, M*, total transported,
M_RR / M_RJ / M_JR / M_JJ under the gate used, avoidable RR loss min(R_S, R_T) - M_RR, solver converged / iterations.
Writes results/.../pilot_bot_mass_20261221/PILOT_cost_floor.tsv.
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


def main():
    os.chdir(ROOT)
    os.environ["DIAG_SCRATCH"] = str(OUT / "_scratch")
    import wfull_min_rerun as wm
    from confidenceot._cpu_balanced import solve_fixed_bidirectional_balanced_ot
    from confidenceot._cpu_uot import solve_fixed_bidirectional_uot
    res = []
    for row in pb.units(OUT):
        for backbone in ("balanced", "uot"):
            r = dict(row)
            if backbone == "uot":
                r["out"] = str(OUT / "fits_uot" / Path(row["out"]).name)
            os.environ["V3_BACKBONE"] = backbone
            wm.run_task(r, 4)
            fd = Path(r["out"]); assert (fd / "DONE").exists(), fd
            rec = json.loads((fd / "record.json").read_text()); run = json.loads((fd / "run.json").read_text())
            fa = rec["fit_args"]
            if backbone == "balanced":
                assert fa[fa.index("--backbone") + 1] == "balanced"
            eps = float(fa[fa.index("--epsilon") + 1]); c = float(run["rejection_cost"])
            lam_a, lam_b = float(fa[fa.index("--lambda-a") + 1]), float(fa[fa.index("--lambda-b") + 1])
            cc = pd.read_csv(fd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
            cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
            tr = pd.read_csv(r["truth"], sep="\t").set_index(["side", "observation_id"])
            trs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))]
            trt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))]
            gs, gt = trs.group.to_numpy(), trt.group.to_numpy()
            pos_s, pos_t = trs.should_reject.astype(bool).to_numpy(), trt.should_reject.astype(bool).to_numpy()
            shared = sorted(set(gs[~pos_s]) & set(gt[~pos_t]))
            XE, Yf, cos, is_open = pm.coordinates(r)
            X, Y = XE.copy(), Yf.copy()
            if cos:
                X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
            C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
            median_rel_diff = abs(float(np.median(C)) - float(run["cost_median"])) / max(1.0, abs(run["cost_median"]))
            n, m = C.shape
            Pstored = np.load(fd / "coupling_m4e.npz")["coupling"].astype(np.float64)
            g_fit = (cs_.retained.astype(bool).to_numpy(), ct_.retained.astype(bool).to_numpy())
            for gname, (gs_, gt_) in (("fit", g_fit), ("oracle", (~pos_s, ~pos_t))):
                empty = not gs_.any() or not gt_.any()
                ret_s, ret_t = (np.zeros(n, bool), np.zeros(m, bool)) if empty else (gs_, gt_)
                trusted = gs_[:, None] & gt_[None, :]
                for vname, Ct in (("original", np.where(trusted, C, c)), ("cost_floor", np.where(trusted, C, np.maximum(C, c)))):
                    ones_s, ones_t = np.ones(n, bool), np.ones(m, bool)
                    if backbone == "balanced":
                        sol = solve_fixed_bidirectional_balanced_ot(Ct, ones_s, ones_t, rejection_cost=c, epsilon=eps,
                                                                   max_iterations=200_000)
                    else:
                        sol = solve_fixed_bidirectional_uot(Ct, ones_s, ones_t, rejection_cost=c, epsilon=eps,
                                                            lambda_a=lam_a, lambda_b=lam_b, max_iterations=200_000)
                    P = np.asarray(sol.coupling, float)
                    ro = pb.readout(P, ret_s, ret_t, gs, gt, pos_s, pos_t, shared, r["biological_case"], True, ~ret_s, ~ret_t)
                    rs, rt = ret_s.sum() / n, ret_t.sum() / m
                    res.append({"level": r["level"], "case": r["biological_case"],
                                "backbone": "BOT" if backbone == "balanced" else "UOT", "gate": gname,
                                "cost": vname, "mnn_gate_open": is_open, "effective_coupling_empty": empty,
                                "source_rejected": int((~gs_).sum()), "target_rejected": int((~gt_).sum()),
                                "rejection_cost_c": c, **ro, "retained_mass_source": rs, "retained_mass_target": rt,
                                "avoidable_RR_loss": min(rs, rt) - ro["M_RR"],
                                "solver_converged": bool(sol.converged), "solver_iterations": int(sol.n_iterations),
                                "cost_median_rel_diff": median_rel_diff,
                                "vs_stored_maxabs": float(np.abs(P - Pstored).max()) if (gname, vname) == ("fit", "original") else np.nan})
            print(r["level"], r["biological_case"], backbone, "done", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(OUT / "PILOT_cost_floor.tsv", sep="\t", index=False)
    pd.set_option("display.width", 280)
    print(t[["level", "case", "backbone", "gate", "cost", "mnn_gate_open", "source_rejected", "target_rejected",
             "mass_f1", "mass_precision", "mass_recall", "total_transported", "M_RR", "M_RJ", "M_JR", "M_JJ",
             "avoidable_RR_loss", "solver_converged", "vs_stored_maxabs"]].round(3).to_string())


if __name__ == "__main__":
    main()

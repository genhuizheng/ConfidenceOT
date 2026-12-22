"""LOCAL PILOT (user 2026-12-21): ConfidenceOT-BOT / -UOT with moscot-aligned solver parameters. N = 200 per side;
solver-parameter sensitivity only. Not a benchmark result, never used to choose the main method.

    python pilot_moscot_aligned_20261221.py prepare [--out DIR]      build units (L6 subsets) once
    python pilot_moscot_aligned_20261221.py unit --k K [--out DIR]   4 fits of unit K (0-11), parallel-safe
    python pilot_moscot_aligned_20261221.py collect [--out DIR]      readouts -> PILOT_moscot_aligned.tsv

Unchanged: the selected preprocessing (ranknm512-expected|none|scale|cos|pca50), W_full + min MNN gate, M4-E / M4-R,
the cost geometry (squared Euclidean on unit rows / median pair scale, 02_run_pair), the within-side split calibration
procedure (it re-runs inside the fit with the new eps / lambda, so c is recomputed by the original procedure), the
tolerance and iteration settings of ConfidenceOT, ground truth and the metric definitions.
Changed (fit arguments only, through worker.fit_args; ConfidenceOT code untouched): --epsilon, --lambda-a, --lambda-b,
and for the aligned arms --tolerance 1e-3 (user 2026-12-21: moscot's own threshold; the first local run at 1e-4 failed
3 of 6 aligned-BOT fits in calibration, BalancedInnerSolverError marginal error 1.26e-4). Original arms keep 1e-4.
ConfidenceOT's tolerance and OTT's threshold are each the package's own marginal-error stopping rule (not the same norm).

moscot (installed 0.4.3 / ott-jax 0.5.2, the TACC env of Phase 2): cost / mean(cost) (scale_cost="mean"); epsilon
absolute on that scaled cost (relative_epsilon None); objective <C,P> + eps KL(P|ab^T) + rho_a KL(P1|a) +
rho_b KL(P^T 1|b), rho = eps tau / (1 - tau) (ott.math.unbalanced_functions.rho). ConfidenceOT has the same objective
(traditional_ot.unbalanced._objective; exponent lambda / (lambda + eps) = tau). Alignment on ConfidenceOT's own cost
C (median-pair scaled): moscot's cost is C / mean(C), so
    eps_CoT = eps_moscot * mean(C),   lambda_CoT = rho_moscot * mean(C) = eps_moscot tau / (1 - tau) * mean(C)
mean(C) per unit, over the full n x m cost of the unit (the same geometry for the BOT and UOT fits; checked).
  BOT aligned: moscot balanced (package defaults solve(epsilon=1e-3, tau_a=tau_b=1, scale_cost="mean")): eps = 1e-3
               mean(C); lambda unused by the balanced backbone (tau = 1 has no finite lambda).
  UOT aligned: moscot unbalanced as run in the benchmark (moscot tutorial 700: epsilon=1e-2, tau_a=tau_b=0.95,
               scale_cost "mean" default): eps = 1e-2 mean(C), lambda = 0.19 mean(C).
  Original:    eps = 0.1, lambda = 1 (run_local_benchmark.FIT_ARGS; the internal selection's parameters).
Units: local Splatter N = 200 replicate 1 (pilot_bot_mass_20261221.units): L0, L5, L6 source keeps 0.25 x Case 1, Case 2
lost, Case 2 emerged, Case 3 disjoint = 12 units x 4 arms = 48 fits.
Readouts (unified effective coupling; ConfidenceOT effective rule: either side retains nothing -> pi_eff = 0 and every
cell rejected): Case 1 FRR (pooled, per side), Rejection F1 (read side; Case 3 both), Matching accuracy
(sum pi_eff 1(g_i=g_j) / sum pi_eff, N/A at 0), CMR = Mass recall = TP_m / M*, Mass-F1, Mass precision,
M_eff / M_should (M_should = M* = sum_S min(A_g, B_g)), rejection cost c, outer convergence, calibration flags, seconds.
Writes OUT/PILOT_moscot_aligned.tsv and OUT/fits/<arm>/<unit>/.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pilot_mass_mechanism_20261221 as pm  # noqa: E402  (path setup, coordinate rebuild)
import pilot_bot_mass_20261221 as pb  # noqa: E402

ROOT = pm.ROOT
pb.CASES = ("all_shared", "population_lost", "population_emerged", "populations_disjoint")
pm.CASE_KEY = dict(pm.CASE_KEY, populations_disjoint="Case3_none_shared")   # manifest label (local Splatter)
MOSCOT = {"BOT": {"epsilon": 1e-3, "tau": 1.0}, "UOT": {"epsilon": 1e-2, "tau": 0.95}}
ORIGINAL = {"epsilon": 0.1, "lambda": 1.0}
ORIGINAL_TOL = "1e-4"   # run_local_benchmark.FIT_ARGS, unchanged
ALIGNED_TOL = "1e-3"    # user 2026-12-21: moscot's own threshold (moscot solve(threshold=1e-3)) for the aligned arms
OVERRIDE: dict = {}
DEVICE = {"value": "cpu"}     # --device: cpu (Phase 2's path) or cuda (user 2026-12-21: GPU; ConfidenceOT default
                              # cuda_dtype float32, 02_run_pair has no dtype option and is not changed)


def patch_fit_args():
    import worker as wk
    orig = wk.fit_args

    def fit_args(*a, **k):
        args = orig(*a, **k)
        for flag, val in OVERRIDE.items():
            args = wk.set_arg(args, flag, val)
        args = wk.set_arg(args, "--device", DEVICE["value"])
        return args
    wk.fit_args = fit_args


def unit_cost(row, fd: Path):
    """ConfidenceOT's cost of the unit, rebuilt as 02_run_pair builds it; checked against the fit's stored median."""
    run = json.loads((fd / "run.json").read_text())
    XE, Yf, cos, is_open = pm.coordinates(row)
    X, Y = XE.copy(), Yf.copy()
    if cos:
        X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
    C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
    assert abs(float(np.median(C)) - float(run["cost_median"])) < 1e-6 * max(1.0, abs(run["cost_median"]))
    return C, float(run["cost_scale"]), is_open


def readout(fd: Path, row) -> dict:
    rec = json.loads((fd / "record.json").read_text()); run = json.loads((fd / "run.json").read_text())
    fa = rec["fit_args"]
    pmx = pd.read_csv(fd / "pair_metrics.csv"); pmx = pmx[pmx.method == "M4-E"].iloc[0]
    cc = pd.read_csv(fd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
    cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
    tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
    trs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))]
    trt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))]
    gs, gt = trs.group.astype(str).to_numpy(), trt.group.astype(str).to_numpy()
    pos_s, pos_t = trs.should_reject.astype(bool).to_numpy(), trt.should_reject.astype(bool).to_numpy()
    shared = sorted(set(gs[~pos_s]) & set(gt[~pos_t]))
    g_s, g_t = cs_.retained.astype(bool).to_numpy(), ct_.retained.astype(bool).to_numpy()
    empty = not g_s.any() or not g_t.any()
    ret_s, ret_t = (np.zeros_like(g_s), np.zeros_like(g_t)) if empty else (g_s, g_t)
    P = np.load(fd / "coupling_m4e.npz")["coupling"].astype(np.float64)
    n, m = P.shape
    out = {"epsilon": float(fa[fa.index("--epsilon") + 1]), "lambda_a": float(fa[fa.index("--lambda-a") + 1]),
           "lambda_b": float(fa[fa.index("--lambda-b") + 1]),
           "backbone": fa[fa.index("--backbone") + 1] if "--backbone" in fa else "uot",
           "rejection_cost": float(run["rejection_cost"]), "outer_converged": bool(pmx.outer_converged),
           "tolerance": float(fa[fa.index("--tolerance") + 1]), "device": fa[fa.index("--device") + 1],
           # validity flags as 02_run_pair writes them (pair_metrics.csv; the earlier run.get keys did not exist -> NaN)
           "calibration_m4e_inference_valid": bool(pmx.calibration_m4e_inference_valid),
           "calibration_m4e_clean": bool(pmx.calibration_m4e_clean),
           "calibration_feasible_cost_found": bool(pmx.calibration_feasible_cost_found),
           "calibration_valid_for_m4r": bool(pmx.calibration_valid_for_m4r),
           "inner_converged": bool(pmx.inner_converged), "outer_iterations": int(pmx.outer_iterations),
           "total_inner_iterations": int(pmx.total_inner_iterations), "effective_coupling_empty": empty,
           "n_source": n, "n_target": m, "source_rejected": int((~ret_s).sum()), "target_rejected": int((~ret_t).sum()),
           "seconds": json.loads((fd / "DONE").read_text()).get("seconds")}
    for s, ret, pos in (("source", ret_s, pos_s), ("target", ret_t, pos_t)):
        rej = ~ret
        tp, fp = int((rej & pos).sum()), int((rej & ~pos).sum()); fn, tn = int((~rej & pos).sum()), int((~rej & ~pos).sum())
        out |= {f"rejection_f1_{s}": 2 * tp / (2 * tp + fp + fn) if pos.any() else np.nan,
                f"frr_{s}": fp / (fp + tn) if fp + tn else np.nan, f"fp_{s}": fp, f"tn_{s}": tn}
    neg = out["fp_source"] + out["tn_source"] + out["fp_target"] + out["tn_target"]
    out["frr_pooled"] = (out["fp_source"] + out["fp_target"]) / neg if neg else np.nan
    A = {g: np.mean(gs == g) for g in shared}; B = {g: np.mean(gt == g) for g in shared}
    blk = P[np.ix_(ret_s, ret_t)]
    m_eff = float(blk.sum())
    corr = tp_m = mstar = 0.0
    for g in shared:
        mg = float(P[np.ix_(ret_s & (gs == g), ret_t & (gt == g))].sum())
        corr += mg; tp_m += min(mg, A[g], B[g]); mstar += min(A[g], B[g])
    out |= {"M_eff": m_eff, "correct_mass": corr, "TP_m": tp_m, "M_should": mstar, "total_transported": float(P.sum()),
            "matching_accuracy": corr / m_eff if m_eff > 0 else np.nan,
            "cmr_mass_recall": tp_m / mstar if mstar > 0 else np.nan,
            "mass_precision": tp_m / m_eff if m_eff > 0 else np.nan,
            "mass_f1": 2 * tp_m / (m_eff + mstar) if m_eff + mstar > 0 else np.nan,
            "relative_mass_eff_over_should": m_eff / mstar if mstar > 0 else np.nan}
    return out


def fit_unit(row, out: Path, workers: int) -> None:
    import wfull_min_rerun as wm
    unit = Path(row["out"]).name
    for bb in ("BOT", "UOT"):                                      # original parameters first: they give the cost
        os.environ["V3_BACKBONE"] = "balanced" if bb == "BOT" else "uot"
        OVERRIDE.clear(); OVERRIDE.update({"--epsilon": "0.1", "--lambda-a": "1.0", "--lambda-b": "1.0",
                                           "--tolerance": ORIGINAL_TOL})
        r = dict(row, out=str(out / "fits" / f"original_{bb}" / unit))
        wm.run_task(r, workers)
        assert (Path(r["out"]) / "DONE").exists(), r["out"]
    C, scale, _ = unit_cost(row, out / "fits" / "original_BOT" / unit)
    C2, scale2, _ = unit_cost(row, out / "fits" / "original_UOT" / unit)
    assert scale == scale2 and np.array_equal(C, C2), "BOT / UOT cost differ"
    mean_c = float(C.mean())
    for bb in ("BOT", "UOT"):
        eps_m, tau = MOSCOT[bb]["epsilon"], MOSCOT[bb]["tau"]
        eps = eps_m * mean_c
        lam = (eps_m * tau / (1 - tau)) * mean_c if tau < 1 else 1.0          # BOT: lambda unused by the backbone
        os.environ["V3_BACKBONE"] = "balanced" if bb == "BOT" else "uot"
        OVERRIDE.clear(); OVERRIDE.update({"--epsilon": repr(eps), "--lambda-a": repr(lam), "--lambda-b": repr(lam),
                                           "--tolerance": ALIGNED_TOL})
        wm.run_task(dict(row, out=str(out / "fits" / f"moscot_aligned_{bb}" / unit)), workers)
    print(row["level"], row["biological_case"], "done", flush=True)


def collect(rows, out: Path) -> None:
    res = []
    for row in rows:
        unit = Path(row["out"]).name
        C, scale, is_open = unit_cost(row, out / "fits" / "original_BOT" / unit)
        mean_c = float(C.mean())
        for arm in ("original", "moscot_aligned"):
            for bb in ("BOT", "UOT"):
                fd = out / "fits" / f"{arm}_{bb}" / unit
                key = {"level": row["level"], "case": row["biological_case"], "method": f"ConfidenceOT-{bb}",
                       "parameters": arm, "cost_mean": mean_c, "cost_median": float(np.median(C)),
                       "cost_scale": scale, "gate_open": is_open}
                if not (fd / "DONE").exists() or (fd / "FAILED").exists():
                    log = (fd / "fit.log").read_text()[-400:] if (fd / "fit.log").exists() else "no fit.log"
                    res.append(key | {"status": "FAILED", "error_tail": log.strip().splitlines()[-1] if log else ""})
                    continue
                res.append(key | {"status": "ok"} | readout(fd, row))
    t = pd.DataFrame(res)
    t.to_csv(out / "PILOT_moscot_aligned.tsv", sep="\t", index=False, float_format="%.12g")
    pd.set_option("display.width", 250)
    print(t.to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("prepare", "unit", "collect", "all"))
    ap.add_argument("--k", type=int, help="unit index (stage unit), 0-11")
    ap.add_argument("--out", default=str(ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/"
                                         "pilot_moscot_aligned_20261221"))
    ap.add_argument("--fit-workers", type=int, default=4)
    ap.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    a = ap.parse_args()
    DEVICE["value"] = a.device
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    os.chdir(ROOT)
    patch_fit_args()
    rows = pb.units(out)                         # builds the L6 subsets once (stage prepare runs it alone)
    if a.stage == "prepare":
        print(len(rows), "units"); return
    if a.stage in ("unit", "all"):
        ks = [a.k] if a.stage == "unit" else range(len(rows))
        for k in ks:
            os.environ["DIAG_SCRATCH"] = str(out / "_scratch" / f"u{k}")
            fit_unit(rows[k], out, a.fit_workers)
    if a.stage in ("collect", "all"):
        collect(rows, out)


if __name__ == "__main__":
    main()

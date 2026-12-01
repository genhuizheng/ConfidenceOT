"""Diagnosis of the cinemaot_tutorial rows that never finish (user request 2026-11-30; no rerun of the method).

    <otdb_otbench python> -I ot_depth_benchmark_20261117/diagnose_cinemaot.py --job JOB_JSON --out DIR [--budget-min 45]

Replays run_external.run_cinemaot step by step for one unit, with the same inputs and settings (arm cinemaot_tutorial:
thres 0.5, smoothness 1e-5, dim 20, eps 1e-3, parametric), and records:
  1. seconds of load, cinema_input and the package call cinemaot_unweighted (FastICA, Chatterjee xi, its linear-domain
     Sinkhorn-Knopp capped at 1,000 iterations);
  2. whether the package matrix is finite (the fallback condition of run_cinemaot), n_confounders;
  3. the numerics of the package kernel exp(-d^2 / e), e = smoothness x n_confounders: d^2 quantiles, share of kernel
     entries that are exactly 0 in float64, rows / columns with an all-zero kernel (a row of zeros makes the
     Sinkhorn-Knopp scaling divide by 0 -> NaN);
  4. if the fallback would run: the fallback itself (POT sinkhorn_epsilon_scaling, the same call and arguments as
     run_cinemaot: reg = e, numItermax 100,000, stopThr 1e-7, numInnerItermax 100, epsilon0 1e4) replayed outer iteration
     by outer iteration with POT's own sinkhorn_stabilized and get_reg, logging the marginal error and seconds of each,
     until it converges or the time budget ends. The error is POT's (squared norm of the marginal violations).
A stack dump is written every 5 minutes (faulthandler) so a step that hangs shows where.
Writes DIR/<unit>.json and DIR/<unit>.outer.tsv.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import faulthandler
import json
import sys
import time
import types
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_external as rx  # noqa: E402


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--job", required=True); p.add_argument("--out", type=Path, required=True)
    p.add_argument("--budget-min", type=float, default=45.0)
    a = p.parse_args()
    job = json.loads(a.job)
    unit = job["meta"]["unit"]
    a.out.mkdir(parents=True, exist_ok=True)
    stack = open(a.out / f"{unit}.stack.txt", "w")
    faulthandler.dump_traceback_later(300, repeat=True, file=stack)
    rec = {"unit": unit, "case": job["meta"]["case"], "threads": os.environ.get("OMP_NUM_THREADS")}
    dump = lambda: (a.out / f"{unit}.json").write_text(json.dumps(rec, indent=1, default=float))

    t = time.perf_counter()
    A, n, g, rej, nc, nf = rx.load(types.SimpleNamespace(source=job["source"], target=job["target"], truth=job["truth"]))
    rec["t_load"] = time.perf_counter() - t; rec["n_source"] = n; rec["n_target"] = A.n_obs - n
    t = time.perf_counter()
    c = rx.cinema_input(A)
    rec["t_cinema_input"] = time.perf_counter() - t; rec["n_hvg"] = int(c.n_vars); dump()

    from cinemaot import cinemaot as cm
    thres, smooth = 0.5, 1e-5
    t = time.perf_counter()
    cf, P, _ = cm.cinemaot_unweighted(c, obs_label="side", ref_label="src", expr_label="tgt", dim=20, thres=thres,
                                      smoothness=smooth, eps=1e-3, mode="parametric")
    rec["t_package"] = time.perf_counter() - t
    P = np.asarray(P, np.float64)
    rec["package_finite"] = bool(np.isfinite(P).all()); rec["package_sum"] = float(np.nansum(P))
    rec["package_nan_share"] = float(np.isnan(P).mean())
    rec["fallback_triggered"] = bool(not np.isfinite(P).all() or P.sum() <= 0)
    cf = np.asarray(cf).reshape(len(c), -1)
    ncf = cf.shape[1]; e = smooth * ncf
    rec["n_confounders"] = ncf; rec["kernel_e"] = e
    import sklearn.metrics
    d2 = sklearn.metrics.pairwise_distances(cf[:n], cf[n:]) ** 2
    q = np.quantile(d2, [0, 0.01, 0.5, 0.99, 1])
    rec |= {f"d2_q{k}": float(v) for k, v in zip(("0", "01", "50", "99", "100"), q)}
    rec["d2_over_e_min"] = float(d2.min() / e)
    K = np.exp(-d2 / e)
    rec["kernel_zero_share"] = float((K == 0).mean())
    rec["kernel_zero_rows"] = int((K.sum(1) == 0).sum()); rec["kernel_zero_cols"] = int((K.sum(0) == 0).sum())
    rec["row_min_d2_over_e_median"] = float(np.median(d2.min(1) / e))
    del K
    groups = pd.Series(g)
    rec["groups_source"] = groups[:n].value_counts().to_dict(); rec["groups_target"] = groups[n:].value_counts().to_dict()
    dump()

    if not rec["fallback_triggered"]:
        rec["note"] = "package matrix finite: run_cinemaot returns it, no fallback"
        dump(); faulthandler.cancel_dump_traceback_later(); return

    # replay of POT sinkhorn_epsilon_scaling as called by run_cinemaot, one outer iteration at a time
    import ot
    from ot.bregman import sinkhorn_stabilized
    m = A.n_obs - n
    a_, b_ = np.full(n, 1 / n), np.full(m, 1 / m)
    reg, epsilon0, numItermax, numInner, stopThr, tau = e, 1e4, max(35, 100000), 100, 1e-7, 1e3
    get_reg = lambda k: (epsilon0 - reg) * np.exp(-k) + reg
    alpha, beta = np.zeros(n), np.zeros(m)
    rows, t0 = [], time.perf_counter()
    rec["pot_version"] = ot.__version__
    for ii in range(numItermax):
        ts = time.perf_counter()
        G, logi = sinkhorn_stabilized(a_, b_, d2, get_reg(ii), numItermax=numInner, stopThr=stopThr, warmstart=(alpha, beta),
                                      verbose=False, print_period=20, tau=tau, log=True)
        alpha, beta = logi["alpha"], logi["beta"]
        err = float(np.linalg.norm(G.sum(0) - b_) ** 2 + np.linalg.norm(G.sum(1) - a_) ** 2)
        rows.append({"outer": ii, "reg": get_reg(ii), "err": err, "finite": bool(np.isfinite(G).all()),
                     "inner_iters": int(logi.get("n_iter", -1)) if isinstance(logi, dict) else -1,
                     "seconds": time.perf_counter() - ts})
        pd.DataFrame(rows).to_csv(a.out / f"{unit}.outer.tsv", sep="\t", index=False)
        if err <= stopThr and ii > 35:
            rec["fallback_converged_outer"] = ii; break
        if time.perf_counter() - t0 > a.budget_min * 60:
            break
    r = pd.DataFrame(rows)
    rec["fallback_outer_done"] = len(r); rec["fallback_seconds"] = float(r.seconds.sum())
    rec["fallback_seconds_per_outer_median"] = float(r.seconds.median())
    rec["fallback_err_last"] = float(r.err.iloc[-1]); rec["fallback_err_min"] = float(r.err.min())
    rec["fallback_all_finite"] = bool(r.finite.all())
    if "fallback_converged_outer" not in rec:
        rec["fallback_projected_hours_to_cap"] = float(r.seconds.median() * numItermax / 3600)
    dump(); faulthandler.cancel_dump_traceback_later()


if __name__ == "__main__":
    main()

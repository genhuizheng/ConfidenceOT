"""GPU check before the full-cell zebrafish run (user 2026-12-16): dense against blockwise on the gh GPU, and the time and
memory of the blockwise solver on the largest unit. A check, not a result: nothing here is used downstream.

Inputs: the full-cell treatment units of 06_prepare_tacc.py --dataset zebrafish --cap 0 --zebrafish-units treatment
(every author cell; 8 units: the time steps of untreated, morphine and morphine + IWR-1, never two treatments in one
unit). Fixed configuration, as production (ConfidenceOT-UOT):
  coordinates  ranknm256-midrank|none|scale|cos|pca50 (otdb_common.grid_coordinates C1, PCA seed 20261112 + manifest index)
  cost         2 - 2 cos (squared Euclidean on unit rows) / median-pair scale (otdb_common.cost_matrix generator)
  calibration  within-side split null, min(2,000, N, M) cells per side, 5 + 5 replicates, acceptance 0.99
  fit          KL-UOT backbone, M4-E, epsilon 0.1, lambda 1, budgets 0.95 not enforced, tolerance 1e-4
  solvers      torch on cuda, float64 (cuda_dtype), as the MOSTA runs

Steps, in this order (user 2026-12-16: first make the GPU work, dense first, then blockwise):
  A  dense on the GPU: ConfidenceOT.fit on CoordinateCost.dense(), float64, every unit from the smallest N x M up,
     until the first failure (out of memory is a result: it marks the dense limit) or until --dense-until seconds.
  B  blockwise against dense: every unit with N x M < 4e8 whose dense fit succeeded in A; fit_blockwise with default
     blocks and with 512-row blocks, float64, on the same calibration; criterion A of
     mouse_embryo/24_check_blockwise_equivalence.py (gates, raw gates, iteration counts and flags identical; decision
     costs within 1e-8 relative). A failure stops the job before C.
  C  blockwise on every unit the dense solver could not run (failed or not reached in A), smallest first, until
     --stop-at seconds: time and peak GPU memory.
Each unit is calibrated once (on cuda) and the calibration is shared by all its fits. Records are written as they finish.

Two stages, because the production environment (otdb_otbench) has a CPU-only torch: coordinates there (stage coords,
the production package versions), then calibration and fits in the CUDA environment (stage fit).

    python 30_zebrafish_gpu_check.py --stage coords --root <out>/zebrafish --out <check dir>
    python 30_zebrafish_gpu_check.py --stage fit    --root <out>/zebrafish --out <check dir>
Outputs: <out>/units/<unit>.json, <out>/CHECK_SUMMARY.json (dense limit, criterion A, blockwise timing).
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402  (puts src/, realdata_benchmark/ and ot_depth_benchmark_20261117/ on the path)

PHASE1_MAX = 4e8  # step B size limit (cells^2)
SMALL_BLOCK = 512


def load_24():
    path = bc.REPO / "mouse_embryo" / "24_check_blockwise_equivalence.py"
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location("check24", path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def prepare(row: pd.Series, index: int):
    """Coordinates, scale and the calibration generator exactly as otdb_common.cost_matrix, without the dense cost."""
    import anndata as ad
    import otdb_common as oc
    from confidenceot import median_pair_scale
    from confidenceot.preprocessing import unit_rows
    S, T = ad.read_h5ad(row.source_h5ad), ad.read_h5ad(row.target_h5ad)
    X, Y, _ = oc.grid_coordinates(S, T, bc.SEED_BASE + index, "C1")
    X, Y = unit_rows(np.asarray(X, np.float32)), unit_rows(np.asarray(Y, np.float32))
    rng = np.random.default_rng(oc.FIT_SEED + index * 104729)
    scale = median_pair_scale(X, Y, rng=rng)
    return X, Y, float(scale), rng


def calibrate(X, Y, scale, rng, index: int) -> tuple[float, float]:
    """otdb_common.confidenceot_fit's calibration, on cuda."""
    import otdb_common as oc
    from confidenceot import calibrate_confidence_cost, within_side_null_costs
    t0 = time.time()
    limit = min(2000, len(X), len(Y))
    si = np.sort(rng.choice(len(X), limit, replace=False)); ti = np.sort(rng.choice(len(Y), limit, replace=False))
    sn = within_side_null_costs(X[si], observed_scale=scale, seed=oc.FIT_SEED + index, n_replicates=10)
    tn = within_side_null_costs(Y[ti], observed_scale=scale, seed=oc.FIT_SEED + index + 7, n_replicates=10)
    cal = calibrate_confidence_cost(sn[:5] + tn[:5], sn[5:] + tn[5:], backbone="uot", epsilon=oc.EPSILON, lambda_a=oc.LAMBDA,
                                    lambda_b=oc.LAMBDA, null_semantics="within_side_split", within_side_acceptance_minimum=oc.ACCEPT,
                                    source_rejection_budget=0.95, target_rejection_budget=0.95, tolerance=oc.TOL, grid_size=5,
                                    device="cuda", workers=1, fallback_to_cpu=False)
    return float(cal.rejection_cost), time.time() - t0


def model(rejection_cost: float):
    import otdb_common as oc
    from confidenceot import ConfidenceOT
    return ConfidenceOT(backbone="uot", variant="exact", rejection_cost=rejection_cost, epsilon=oc.EPSILON, lambda_a=oc.LAMBDA,
                        lambda_b=oc.LAMBDA, source_rejection_budget=0.95, target_rejection_budget=0.95,
                        enforce_rejection_budget=False, tolerance=oc.TOL, device="cuda", cuda_dtype="float64")


def timed(fn):
    import torch
    torch.cuda.synchronize(); torch.cuda.empty_cache(); torch.cuda.reset_peak_memory_stats()
    t0 = time.time()
    try:
        res, err = fn(), None
    except Exception as e:  # recorded (an out-of-memory dense fit is a result of this check)
        res, err = None, f"{type(e).__name__}: {e}"[:500]
    torch.cuda.synchronize()
    return res, err, round(time.time() - t0, 1), round(torch.cuda.max_memory_allocated() / 2**30, 2)


def summary(res) -> dict:
    return {"source_rejected": float(np.mean(~res.source_gate)), "target_rejected": float(np.mean(~res.target_gate)),
            "outer_iterations": int(res.n_outer_iterations), "inner_iterations": int(res.total_inner_iterations),
            "outer_converged": bool(res.outer_converged), "inner_converged": bool(res.inner_converged),
            "cycle": bool(res.cycle_detected), "backend": str(res.backend)}


def coords(a) -> None:
    """Stage 1, in the production environment: every unit's coordinates, scale and the generator state after the scale."""
    man = pd.read_csv(a.root / "manifest.csv")
    (a.out / "coords").mkdir(parents=True, exist_ok=True)
    for i in range(len(man)):
        row = man.iloc[i]; u = str(row.pair_id); t0 = time.time()
        X, Y, scale, rng = prepare(row, i)
        np.savez(a.out / "coords" / f"{u}.npz", X=X, Y=Y, scale=scale, rng_state=json.dumps(rng.bit_generator.state))
        print(u, X.shape, Y.shape, round(scale, 6), round(time.time() - t0, 1), "s", flush=True)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, required=True, help="06_prepare_tacc.py output for zebrafish (manifest.csv)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--stage", choices=("coords", "fit"), required=True,
                   help="coords: coordinates, scale and generator per unit (production environment, CPU); fit: steps A-C (CUDA)")
    p.add_argument("--dense-until", type=float, default=3000, help="no new dense fit in step A after this many seconds")
    p.add_argument("--stop-at", type=float, default=6000, help="no new blockwise fit in step C after this many seconds")
    a = p.parse_args()
    start = time.time()
    if a.stage == "coords":
        coords(a); return
    import torch
    from confidenceot.blockwise import CoordinateCost
    if not torch.cuda.is_available():
        raise SystemExit("no CUDA device")
    check24 = load_24()
    (a.out / "units").mkdir(parents=True, exist_ok=True)
    man = pd.read_csv(a.root / "manifest.csv")
    units = pd.read_csv(a.root / "prep" / "units.tsv", sep="\t")
    size = dict(zip(units.pair_id, units.source_cells * units.target_cells))
    order = sorted(range(len(man)), key=lambda i: size[man.pair_id.iloc[i]])
    env = {"torch": torch.__version__, "cuda": torch.version.cuda, "device": torch.cuda.get_device_name(0),
           "gpu_memory_gib": round(torch.cuda.get_device_properties(0).total_memory / 2**30, 1), "python": platform.python_version()}
    print(env, "units by size", [(man.pair_id.iloc[i], int(size[man.pair_id.iloc[i]])) for i in order], flush=True)
    recs, cache, dense_keep = {}, {}, {}

    def setup(i):
        if i not in cache:
            row = man.iloc[i]; u = str(row.pair_id); t0 = time.time()
            z = np.load(a.out / "coords" / f"{u}.npz")
            X, Y, scale = z["X"], z["Y"], float(z["scale"])
            rng = np.random.default_rng(); rng.bit_generator.state = json.loads(str(z["rng_state"]))
            rc, cal_s = calibrate(X, Y, scale, rng, i)
            cache[i] = (CoordinateCost(X.astype(np.float64), Y.astype(np.float64), scale), rc)
            recs[u] = {"unit": u, "index": int(i), "source_cells": len(X), "target_cells": len(Y), "cost_scale": scale,
                       "rejection_cost": rc, "calibration_seconds": round(cal_s, 1), "setup_seconds": round(time.time() - t0, 1)}
        return cache[i]

    def save(u):
        (a.out / "units" / f"{u}.json").write_text(json.dumps(recs[u], indent=1, default=str))

    # A: dense on the GPU, smallest first, until the first failure
    dense_ok, dense_failed_at = [], None
    for i in order:
        u = str(man.pair_id.iloc[i])
        if time.time() - start > a.dense_until:
            print("step A: time limit reached before", u, flush=True); break
        try:
            cost, rc = setup(i)
            C = cost.dense()
            res, err, sec, mem = timed(lambda: model(rc).fit(C))
            del C
        except Exception:
            res, err, sec, mem = None, traceback.format_exc()[-1500:], None, None
        recs.setdefault(u, {"unit": u})["dense"] = {"error": err, "seconds": sec, "peak_gpu_gib": mem, **(summary(res) if res is not None else {})}
        print(u, "dense", recs[u]["dense"], flush=True); save(u)
        if res is None:
            dense_failed_at = u; break
        dense_ok.append(i)
        if size[u] < PHASE1_MAX:
            dense_keep[i] = res
        del res
        torch.cuda.empty_cache()

    # B: blockwise against dense
    failures = []
    for i in dense_keep:
        u = str(man.pair_id.iloc[i]); cost, rc = setup(i); m = model(rc); dense = dense_keep[i]; problems = []
        for tag, rows in (("default", None), ("512", SMALL_BLOCK)):
            block, err, sec, mem = timed(lambda: m.fit_blockwise(cost, block_rows=rows))
            recs[u][f"blockwise_{tag}"] = {"error": err, "seconds": sec, "peak_gpu_gib": mem, **(summary(block) if block is not None else {})}
            if block is None:
                problems.append(f"{tag} blocks: {err}"); continue
            cmp = check24.compare(dense, block)
            recs[u][f"compare_{tag}"] = cmp
            problems += [f"{tag} blocks: {x}" for x in check24.criterion_a(cmp)]
            del block
        recs[u]["criterion_a_problems"] = problems
        print(u, "criterion A", "PASS" if not problems else problems, flush=True); save(u)
        if problems:
            failures.append(u)
        dense_keep[i] = None
        torch.cuda.empty_cache()

    # C: blockwise on the units dense could not run (failed or not reached), smallest first, after criterion A passed
    rest = [i for i in order if i not in dense_ok]
    if failures or not dense_keep:
        print("step C not started:", "criterion A failed" if failures else "no unit for step B", failures, flush=True)
    for i in ([] if failures or not dense_keep else rest):
        u = str(man.pair_id.iloc[i])
        if time.time() - start > a.stop_at:
            print("step C: time limit reached before", u, flush=True); break
        try:
            cost, rc = setup(i)
            res, err, sec, mem = timed(lambda: model(rc).fit_blockwise(cost))
        except Exception:
            res, err, sec, mem = None, traceback.format_exc()[-1500:], None, None
        recs.setdefault(u, {"unit": u})["blockwise_only"] = {"error": err, "seconds": sec, "peak_gpu_gib": mem,
                                                              **(summary(res) if res is not None else {})}
        print(u, "blockwise", recs[u]["blockwise_only"], flush=True); save(u)
        del res
        torch.cuda.empty_cache()
    out = {"env": env, "units_by_size": [[str(man.pair_id.iloc[i]), int(size[man.pair_id.iloc[i]])] for i in order],
           "dense_succeeded": [str(man.pair_id.iloc[i]) for i in dense_ok], "dense_failed_at": dense_failed_at,
           "criterion_a": ("PASS" if not failures else "FAIL") if dense_keep else "not run",
           "criterion_a_units": [str(man.pair_id.iloc[i]) for i in dense_keep], "criterion_a_failures": failures,
           "records": recs, "seconds": round(time.time() - start, 1)}
    (a.out / "CHECK_SUMMARY.json").write_text(json.dumps(out, indent=1, default=str))
    print(json.dumps({k: v for k, v in out.items() if k != "records"}, indent=1, default=str), flush=True)


if __name__ == "__main__":
    main()

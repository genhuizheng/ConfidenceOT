"""Phase 2 moscot-aligned ConfidenceOT-BOT / -UOT at N = 5000 (supplementary solver-sensitivity experiment; PLAN sections
19c-19d; user 2026-12-22). Not a reselection; the original Phase 2 rows are untouched (read only).

    python p2_aligned.py worklist --old OUT_v1 --out OUT_AL
    python p2_aligned.py run --out OUT_AL --procs 36 --fit-workers 4 [--shard i --nshards n] [--kinds cot_bot cot_uot]
                            [--device cpu|cuda]

Each row is a Phase 2 cot_bot / cot_uot row (same unit, data, seed, selected preprocessing, W_full + min MNN gate,
M4-E / M4-R, within-side calibration of c) refitted through the unchanged p2_run.run_cot path with only these fit
arguments changed (worker.fit_args wrapper, as pilot_moscot_aligned_20261221.py):
  BOT  --epsilon 1e-3 * mean(C)                                  (moscot balanced package defaults; lambda unused)
  UOT  --epsilon 1e-2 * mean(C), --lambda-a/-b 0.19 * mean(C)      (moscot tutorial 700: eps 1e-2, tau 0.95)
  both --tolerance 1e-3                                           (moscot's own threshold; user 2026-12-21)
mean(C) = mean of the unit's ConfidenceOT cost (squared Euclidean on unit rows / median pair scale), rebuilt from the
fit's coordinates and checked against the stored Phase 2 fit (cost median, cost scale).
Outputs per row (OUT_AL/rows/<unit>/<kind>): as p2_run (unified rows, groups, gates, M4-E coupling) + aligned.json.
Methods are named "ConfidenceOT-BOT (moscot-aligned)" etc.; scoring is the frozen unified evaluator.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p2_run as pr  # noqa: E402  (path setup: BENCH, gate_diagnosis_20261218, config_selection_20261219)

MOSCOT = {"cot_bot": {"epsilon": 1e-3, "tau": 1.0}, "cot_uot": {"epsilon": 1e-2, "tau": 0.95}}
TOL = "1e-3"
OVERRIDE: dict = {}
DEVICE = {"value": "cpu"}


def patch_fit_args():
    import gate_diag  # noqa: F401  (puts PROD_CODE/realdata_benchmark/v3_grid, where worker.py lives, on sys.path)
    import worker as wk
    orig = wk.fit_args

    def fit_args(*a, **k):
        args = orig(*a, **k)
        for flag, val in OVERRIDE.items():
            args = wk.set_arg(args, flag, val)
        return wk.set_arg(args, "--device", DEVICE["value"])
    wk.fit_args = fit_args


def worklist(old: Path, out: Path) -> None:
    w = pd.read_csv(old / "WORKLIST.tsv", sep="\t")
    w = w[w.kind.isin(["cot_bot", "cot_uot"])].copy()
    w["stored"] = w.out
    w["out"] = [str(out / "rows" / Path(o).parent.name / k) for o, k in zip(w.stored, w.kind)]
    out.mkdir(parents=True, exist_ok=False)
    w.to_csv(out / "WORKLIST.tsv", sep="\t", index=False)
    print(len(w), "rows", w.kind.value_counts().to_dict())


def coordinates(row: dict):
    """The corrected W_full coordinates, exactly as wfull_min_rerun.run_task builds them."""
    import anndata as ad
    import gate_diag as gd
    import rep_balance as rbl
    import v3_common as v3
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    _, _, cos = gd.coordinates(row["config_id"], S, T, seed, v3)
    XE, YE = rbl.weighted_coordinates(row["config_id"], S, T, seed, v3)
    shift, anchors, gf = gd.gate_copy(XE, YE)
    _, _, gs = gd.gate_copy(YE, XE)
    ref, dis = min(gf["ref"], gs["ref"]), min(gf["dis"], gs["dis"])
    if ref > dis and gf["obs"] > dis:
        Yf = (YE - np.broadcast_to(np.asarray(shift, YE.dtype), YE.shape)) if anchors is None or len(anchors[0]) < 5 \
            else gd.local_shift(YE, shift, anchors)
    else:
        Yf = YE.copy()
    return np.asarray(XE, np.float64), np.asarray(Yf, np.float64), cos


def cost_mean(row: dict) -> dict:
    st = json.loads((Path(row["stored"]) / "run.json").read_text())
    X, Y, cos = coordinates(row)
    if cos:
        X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
    C = (X ** 2).sum(1)[:, None] + (Y ** 2).sum(1)[None, :] - 2 * X @ Y.T
    np.maximum(C, 0, out=C)
    C /= float(st["cost_scale"])
    med = float(np.median(C))
    # same geometry as the stored fit: recorded; a gross mismatch (> 1e-3 relative) stops the row. The GPU env (newer
    # numpy / sklearn / scanpy) gives coordinates that differ in the last bits (N = 200 pilot: median diff ~4e-7).
    assert abs(med - float(st["cost_median"])) < 1e-3 * max(1.0, abs(st["cost_median"])), (med, st["cost_median"])
    return {"cost_mean": float(C.mean()), "cost_median_rebuilt": med, "cost_median_stored": float(st["cost_median"]),
            "cost_scale_stored": float(st["cost_scale"]),
            "cost_median_rel_diff": abs(med - float(st["cost_median"])) / max(1.0, abs(st["cost_median"]))}


def run_row(row: dict, fit_workers: int) -> None:
    out = Path(row["out"])
    if any((out / f).exists() for f in ("DONE", "FAILED", "TIMEOUT")):
        return
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    cm = cost_mean(row)
    mo = MOSCOT[row["kind"]]
    eps = mo["epsilon"] * cm["cost_mean"]
    lam = mo["epsilon"] * mo["tau"] / (1 - mo["tau"]) * cm["cost_mean"] if mo["tau"] < 1 else 1.0
    OVERRIDE.clear(); OVERRIDE.update({"--epsilon": repr(eps), "--lambda-a": repr(lam), "--lambda-b": repr(lam),
                                       "--tolerance": TOL})
    info = cm | {"kind": row["kind"], "moscot": mo, "epsilon": eps, "lambda": lam, "tolerance": float(TOL),
                 "device": DEVICE["value"], "stored_row": row["stored"]}
    (out / "aligned.json").write_text(json.dumps(info, indent=1))
    pr.run_cot(row, fit_workers)                       # unchanged Phase 2 path (V3_BACKBONE set inside)
    if (out / "DONE").exists():
        run = json.loads((out / "run.json").read_text())
        info["cost_scale_refit"] = float(run["cost_scale"]); info["rejection_cost"] = float(run["rejection_cost"])
        info["cost_scale_equal_stored"] = info["cost_scale_refit"] == cm["cost_scale_stored"]
        for f in ("unified_per_fit.tsv", "unified_groups.tsv"):
            t = pd.read_csv(out / f, sep="\t")
            if "method" in t:
                t["method"] = [f"{m} (moscot-aligned)" for m in t.method]
                t.to_csv(out / f, sep="\t", index=False)
        (out / "aligned.json").write_text(json.dumps(info, indent=1))
    (out / "seconds.txt").write_text(f"{time.perf_counter() - t0:.1f}\n")


def _one(args):
    row, fw = args
    try:
        run_row(row, fw)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("worklist", "run"))
    p.add_argument("--old", type=Path); p.add_argument("--out", type=Path, required=True)
    p.add_argument("--procs", type=int, default=36); p.add_argument("--fit-workers", type=int, default=4)
    p.add_argument("--shard", type=int, default=0); p.add_argument("--nshards", type=int, default=1)
    p.add_argument("--kinds", nargs="*"); p.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    a = p.parse_args()
    if a.stage == "worklist":
        worklist(a.old, a.out); return
    DEVICE["value"] = a.device
    patch_fit_args()
    from multiprocessing import get_context
    rows = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t").to_dict("records")[a.shard::a.nshards]
    if a.kinds:
        rows = [r for r in rows if r["kind"] in set(a.kinds)]
    rows = [r for r in rows if not any((Path(r["out"]) / f).exists() for f in ("DONE", "FAILED", "TIMEOUT"))]
    print(f"shard {a.shard}/{a.nshards}: {len(rows)} rows, device {a.device}", flush=True)
    with get_context("spawn").Pool(a.procs, maxtasksperchild=4,
                                   initializer=_init, initargs=(a.device,)) as pool:
        for _ in pool.imap_unordered(_one, [(r, a.fit_workers) for r in rows]):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows), flush=True)


def _init(device: str) -> None:
    """Spawned workers re-import this module: set the device and the fit-argument wrapper there too."""
    DEVICE["value"] = device
    patch_fit_args()


if __name__ == "__main__":
    main()

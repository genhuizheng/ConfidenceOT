"""Diagnosis of the calibration-v3 correction gate under unequal side sizes (user 2026-12-18). Diagnostic only: the
production code (the v3 grid snapshot, commit 247d0a6) is imported read-only and never changed; nothing existing is
overwritten.

    python gate_diag.py worklist --out OUT                 # 21 Case 1 units (L5 + six L6 arms x rep 1-3) x 2 configs
    python gate_diag.py run --out OUT --procs 36 [--fit-workers 4]

Per unit x configuration, on the production coordinates (encoding -> PCA with the grid's seed -> unit rows for cos):
  gate     (no fit)  the production gate lb.correct(X, Y, 'mnncovlocal') and its statistics; an instrumented copy of the
                     same arithmetic (checked equal to production) with per-side coverage, MNN pair counts, credible
                     anchors per round and whether the refinement stopped early; the production gate with the roles
                     reversed, lb.correct(Y, X); the production gate on a size-balanced copy (the larger side
                     subsampled uniformly, label-blind, seed 0, to the smaller side's size)
  fit_prod  production correction + production fit (must reproduce the grid's gates)
  fit_on    correction forced on: the production local kernel shift applied with the anchors of the same evidence
            call, whatever the gate says
  fit_off   correction forced off: coordinates uncorrected
  fit_rev   full role reversal: the target's coordinates as the source and vice versa (same representation), production
            correction and fit; the score's sides are mapped back to the original source / target
Every fit is the grid's fit (02_run_pair, within-side split null, acceptance 0.99, the grid's arguments) scored by the
production score().
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
import json
import shutil
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

CODE = Path(os.environ.get("PROD_CODE", "/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code"))
sys.dont_write_bytecode = True
sys.path.insert(0, str(CODE / "realdata_benchmark" / "v3_grid"))

SIM = "/scratch/10119/ghzheng/OT_project"
L5_ROOT = f"{SIM}/splatter_n5000_default_paired_20261103/conditions/N5000"
L6_ROOT = f"{SIM}/ot_depth_benchmark_20261117/l6_cellnumber_20261216/data/conditions/N5000"
LEVELS = ["L5_batch_perturb_imbalance"] + [f"L6_cells{f}_{s}" for s in ("source", "target") for f in ("0p75", "0p5", "0p25")]
CONFIGS = ["ranknm256-midrank|none|scale|cos|pca50", "ranknm256-production|none|noscale|cos|pca30"]
TASKS = ["gate", "fit_prod", "fit_on", "fit_off", "fit_rev"]


def worklist(out: Path) -> None:
    rows = []
    for level in LEVELS:
        for rep in (1, 2, 3):
            root = L5_ROOT if level.startswith("L5") else L6_ROOT
            man = f"{root}/rep{rep}/{level}/manifest.csv"
            m = pd.read_csv(man)
            i = int(np.flatnonzero(m.biological_case.to_numpy() == "all_shared")[0])
            pid = m.pair_id.iloc[i]
            truth = f"{root}/rep{rep}/{level}/{pid}/truth/population_truth.tsv"
            for cid in CONFIGS:
                for task in TASKS:
                    rows.append({"level": level, "replicate": rep, "pair_id": pid, "manifest": man, "index": i, "truth": truth,
                                 "config_id": cid, "task": task,
                                 "out": str(out / "rows" / f"{level}__rep{rep}" / cid.replace("|", "__") / task)})
    out.mkdir(parents=True, exist_ok=True)
    w = out / "WORKLIST.tsv"
    if w.exists():
        sys.exit(f"{w} exists; not overwritten")
    pd.DataFrame(rows).to_csv(w, sep="\t", index=False)
    print(f"{len(rows)} tasks -> {w}")


# ---------------------------------------------------------------------------------------------------------------------
def spec_of(cid: str, v3) -> tuple[dict, int, bool, bool]:
    for spec in v3.grid_keys():
        for c in v3.config_ids(spec):
            if c == cid:
                parts = cid.split("|")
                return spec, int(parts[-1][3:]), parts[-3] == "scale", parts[-2] == "cos"
    raise SystemExit(f"{cid} is not a grid configuration")


def coordinates(cid: str, S, T, seed: int, v3):
    """The grid's pre-correction coordinates of one configuration (v3_common.representations, one configuration)."""
    import scipy.sparse as sp
    import rb_common as rb
    from confidenceot.preprocessing import unit_rows
    spec, n_pcs, scale, cos = spec_of(cid, v3)
    se, te, _, _ = v3.fc.encode_sides(spec, S, T)
    joint = sp.vstack([sp.csr_matrix(se.X), sp.csr_matrix(te.X)], format="csr"); n = se.n_obs
    n_hvg = int(spec["H"]) if spec["encoding"] == "rankhvg" else v3.fc.N_HVG
    P, _ = rb.pca_coordinates(joint, n_hvg, n_pcs, scale, False, seed)
    C = unit_rows(P) if cos else P
    return C[:n], C[n:], cos


def evidence(A, B):
    """run_local_benchmark.correct 'mnncov*' evidence(), the same arithmetic, instrumented. Returns (shift, obs, anchors,
    info); obs / shift / anchors are checked against production."""
    from sklearn.neighbors import NearestNeighbors
    k = min(20, len(A) - 1, len(B) - 1)
    ra = NearestNeighbors(n_neighbors=k + 1).fit(A).kneighbors(A)[0][:, k]
    rb = NearestNeighbors(n_neighbors=k + 1).fit(B).kneighbors(B)[0][:, k]
    na = NearestNeighbors(n_neighbors=k).fit(A).kneighbors(B, return_distance=False)
    nb = NearestNeighbors(n_neighbors=k).fit(B).kneighbors(A, return_distance=False)
    pairs = [(i, j) for j in range(len(B)) for i in na[j] if j in set(nb[i])]
    info = {"k": k, "n_A": len(A), "n_B": len(B), "median_radius_A": float(np.median(ra)), "median_radius_B": float(np.median(rb)),
            "mnn_pairs": len(pairs)}
    if not pairs:
        return np.zeros(A.shape[1]), 0.0, None, info
    i, j = map(np.asarray, zip(*pairs))
    info["mnn_cells_A"] = len(set(i)) / len(A); info["mnn_cells_B"] = len(set(j)) / len(B)
    D = B[j] - A[i]; shift = np.median(D, axis=0)
    info["shift_norm_round0"] = float(np.linalg.norm(shift))
    stopped = False
    for r in range(3):
        ok = np.linalg.norm(D - shift, axis=1) < np.minimum(ra[i], rb[j])
        info[f"credible_pairs_round{r + 1}"] = int(ok.sum())
        info[f"cover_A_round{r + 1}"] = len(set(i[ok])) / len(A); info[f"cover_B_round{r + 1}"] = len(set(j[ok])) / len(B)
        if ok.sum() < 5:
            stopped = True
            break
        shift = np.median(D[ok], axis=0)
    info["stopped_early"] = stopped
    info["shift_norm_final"] = float(np.linalg.norm(shift))
    # which radius binds: the credibility threshold is min(ra, rb) per pair
    info["share_pairs_bound_by_A_radius"] = float(np.mean(ra[i] < rb[j]))
    cov_a, cov_b = len(set(i[ok])) / len(A), len(set(j[ok])) / len(B)
    info["cover_A"], info["cover_B"] = cov_a, cov_b
    return shift, float(min(cov_a, cov_b)), (j[ok], D[ok], float(np.median(rb))), info


def gate_copy(X, Y):
    """The production gate (mnncovlocal) on the copy: obs, shared reference, disjoint reference, score, weight."""
    from sklearn.cluster import KMeans
    shift, obs, anchors, info = evidence(X, Y)
    rng = np.random.default_rng(0); o = rng.permutation(len(X)); h = len(X) // 2
    _, ref, _, iref = evidence(X[o[:h]], X[o[h:2 * h]])
    lab = KMeans(n_clusters=2, n_init=10, random_state=0).fit(X).labels_
    if min((lab == 0).sum(), (lab == 1).sum()) > 21:
        _, dis, _, idis = evidence(X[lab == 0], X[lab == 1])
    else:
        dis, idis = 0.0, {}
    score = float(np.clip((obs - dis) / (ref - dis), 0.0, 1.0)) if ref > dis else 0.0
    w = float(score > 0)
    return shift, anchors, {"obs": obs, "ref": ref, "dis": dis, "score": score, "w": w,
                            **{f"obs_{k}": v for k, v in info.items()}, **{f"ref_{k}": v for k, v in iref.items()},
                            **{f"dis_{k}": v for k, v in idis.items()}, "kmeans_half_sizes": sorted([int((lab == 0).sum()), int((lab == 1).sum())])}


def local_shift(Y, shift, anchors):
    """The production 'mnncovlocal' displacement when the gate is open (copied; checked equal to production)."""
    ja, Da, h = anchors
    Ya = Y[ja]; disp = np.empty_like(Y)
    step = max(1, int(2e7 // max(1, len(ja) * Y.shape[1])))
    for b in range(0, len(Y), step):
        d2 = ((Y[b:b + step, None, :] - Ya[None, :, :]) ** 2).sum(-1)
        K = np.exp(-d2 / (2 * h * h))
        disp[b:b + step] = (K @ Da + shift[None, :]) / (K.sum(1, keepdims=True) + 1.0)
    return Y - disp


def prod_correct(lb, X, Y):
    lb._LAST.clear()
    Xc, Yc = lb.correct(X, Y, "mnncovlocal")
    return Xc, Yc, {k: v for k, v in lb._LAST.items() if not k.startswith("_")}


def run_task(row: dict, fit_workers: int) -> None:
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    import v3_common as v3
    import worker as wk
    lb = v3.lb
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == row["pair_id"]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i  # worker.Inputs, splatter
    X, Y, cos = coordinates(row["config_id"], S, T, seed, v3)
    truth = pd.read_csv(row["truth"], sep="\t")
    rec = {k: row[k] for k in ("level", "replicate", "pair_id", "config_id", "task")} | {"n_source": len(X), "n_target": len(Y)}
    t0 = time.perf_counter()
    if row["task"] == "gate":
        Xc, Yc, diag = prod_correct(lb, X, Y)
        shift, anchors, g = gate_copy(X, Y)
        rec["prod"] = diag; rec["copy"] = g
        rec["copy_equals_prod"] = bool(np.isclose(g["obs"], diag["mnncred_share"], atol=1e-12) and np.isclose(g["ref"], diag["mnncred_reference"], atol=1e-12)
                                       and np.isclose(g["dis"], diag["mnncred_disjoint_reference"], atol=1e-12) and g["w"] == diag["mnncred_weight"])
        if g["w"] > 0 and anchors is not None and len(anchors[0]) >= 5:
            rec["local_shift_copy_max_abs_diff"] = float(np.max(np.abs(local_shift(Y, shift, anchors) - Yc)))
        _, _, rec["prod_reversed"] = prod_correct(lb, Y, X)
        _, _, rr = gate_copy(Y, X); rec["copy_reversed"] = rr
        # size-balanced copy: the larger side subsampled uniformly (label-blind, seed 0) to the smaller side's size
        n = min(len(X), len(Y)); rng = np.random.default_rng(0)
        Xb = X[np.sort(rng.choice(len(X), n, replace=False))] if len(X) > n else X
        Yb = Y[np.sort(rng.choice(len(Y), n, replace=False))] if len(Y) > n else Y
        _, _, rec["prod_size_balanced"] = prod_correct(lb, Xb, Yb)
        _, _, rec["prod_size_balanced_reversed"] = prod_correct(lb, Yb, Xb)
        (out / "gate.json").write_text(json.dumps(rec, indent=1, default=float))
    else:
        args = wk.fit_args("splatter", "cpu", fit_workers)
        obs = {"source": S.obs.copy(), "target": T.obs.copy()}
        tr = truth
        if row["task"] == "fit_prod":
            Xf, Yf, diag = prod_correct(lb, X, Y)
        elif row["task"] == "fit_off":
            Xf, Yf, diag = X, Y, {"forced": "off"}
        elif row["task"] == "fit_on":
            shift, anchors, g = gate_copy(X, Y)
            if anchors is None or len(anchors[0]) < 5:
                (out / "NO_ANCHORS").write_text(json.dumps(g, default=float)); (out / "DONE").write_text(""); return
            Xf, Yf, diag = X, local_shift(Y, shift, anchors), {"forced": "on", "gate_w_production": g["w"], "anchors": int(len(anchors[0]))}
        elif row["task"] == "fit_rev":
            Xf, Yf, diag = prod_correct(lb, Y, X)
            obs = {"source": T.obs.copy(), "target": S.obs.copy()}
            tr = truth.assign(side=truth.side.map({"source": "target", "target": "source"}))
        else:
            raise ValueError(row["task"])
        work = Path(os.environ.get("DIAG_SCRATCH", "/tmp")) / f"gd_{os.getpid()}"
        code, log, run = v3.fit(Xf, Yf, cos, obs, man, i, args, work)
        if code != 0 or run is None:
            (out / "fit.log").write_text(log[-20000:]); (out / "FAILED").write_text(""); shutil.rmtree(work, ignore_errors=True); return
        base = {"stage": "gate_diag", "level": row["level"], "replicate": int(row["replicate"]), "case": "Case1_all_shared",
                "pair_id": row["pair_id"], "config_id": row["config_id"], "arm": row["task"],
                "seconds": round(time.perf_counter() - t0, 2)} | {f"diag_{k}": v for k, v in diag.items()}
        sc = pd.DataFrame(lb.score(run, tr, base))
        if row["task"] == "fit_rev":
            sc["role"] = sc.side; sc["side"] = sc.side.map({"source": "target", "target": "source"})
        sc.to_csv(out / "score.tsv", sep="\t", index=False)
        for f in ("pair_metrics.csv", "run.json"):
            shutil.copy2(run / f, out / f)
        shutil.rmtree(work, ignore_errors=True)
    (out / "DONE").write_text(json.dumps({"seconds": round(time.perf_counter() - t0, 1)}))


def _one(args):
    row, fw = args
    try:
        run_task(row, fw)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def run(out: Path, procs: int, fit_workers: int) -> None:
    from multiprocessing import get_context
    rows = pd.read_csv(out / "WORKLIST.tsv", sep="\t").to_dict("records")
    rows = [r for r in rows if not (Path(r["out"]) / "DONE").exists()]
    rows.sort(key=lambda r: r["task"] != "gate")  # gate rows first
    with get_context("spawn").Pool(procs, maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(_one, [(r, fit_workers) for r in rows]):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("worklist", "run"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--procs", type=int, default=36)
    p.add_argument("--fit-workers", type=int, default=4)
    a = p.parse_args()
    worklist(a.out) if a.stage == "worklist" else run(a.out, a.procs, a.fit_workers)


if __name__ == "__main__":
    main()

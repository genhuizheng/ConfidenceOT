"""Fixed-base-cost experiment, first stage (user approval 2026-12-18). Diagnostic only: production code (v3 grid snapshot
247d0a6) imported read-only, isolated output, nothing existing overwritten.

    python fixed_cost.py worklist --out OUT
    python fixed_cost.py run --out OUT --procs 36 [--fit-workers 4]

Two arms on the SAME original production OT coordinates C = (X, Y) (gate_diag.coordinates: the grid's encoding, PCA, unit
rows; this is the base OT representation and is never replaced):
  production  lb.correct(X, Y, 'mnncovlocal'): not refitted (the existing grid fits are this arm); its gate is recomputed
              here only to check that C reproduces the grid's gate statistics
  weightedB   the MNN embedding E = rep_balance.weighted_coordinates (same cells, same order) is used ONLY to
                - decide the gate: the production gate arithmetic on E (obs, source-only shared / disjoint references,
                  w = 1[score > 0]);
                - identify the credible anchors: the MNN pairs (i, j) and the final credible set of the production
                  refinement on E.
              The correction is then estimated in C with the production procedure: D = Y[j] - X[i] over the credible
              pairs, global shift = median(D) (the production shift is the median over its final credible set), local
              displacement of each target cell = (K @ D + shift) / (K.sum(1) + 1), K = exp(-|Y - Y[j]|^2 / (2 h^2)),
              h = median 20th same-side neighbour distance of the target in C; target moved, source unchanged. Gate
              closed (or < 5 anchors): nothing moves, as production. No displacement vector crosses coordinate systems.
              Then the production fit (02_run_pair, the grid's arguments: within-side split null, acceptance 0.99, UOT
              parameters) and production score().
Units: L5, L6 S25, L6 T25 x Case 1, Case 2 lost, Case 2 emerged, Case 3 x replicates 1-3 x the two representations of
gate_diag.py = 72 fits.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
import hashlib
import json
import shutil
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gate_diag as gd  # noqa: E402  (puts the production snapshot on the path)
import rep_balance as rbl  # noqa: E402

LEVELS = ["L5_batch_perturb_imbalance", "L6_cells0p25_source", "L6_cells0p25_target"]
CASES = {"all_shared": "Case1_all_shared", "population_lost": "Case2_source_unmatched",
         "population_emerged": "Case2_target_unmatched", "populations_disjoint": "Case3_none_shared"}


def worklist(out: Path) -> None:
    rows = []
    for level in LEVELS:
        for rep in (1, 2, 3):
            root = gd.L5_ROOT if level.startswith("L5") else gd.L6_ROOT
            man = f"{root}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(man)
            for i, (pid, bc) in enumerate(zip(m.pair_id, m.biological_case)):
                for cid in gd.CONFIGS:
                    rows.append({"level": level, "replicate": rep, "pair_id": pid, "manifest": man, "index": i,
                                 "truth": f"{root}/rep{rep}/{level}/{pid}/truth/population_truth.tsv", "config_id": cid,
                                 "case": CASES[bc], "out": str(out / "rows" / f"{level}__rep{rep}__{bc}" / cid.replace("|", "__"))})
    out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(rows).to_csv(out / "WORKLIST.tsv", sep="\t", index=False)
    print(len(rows), "fits")


def credible(A, B):
    """The production evidence() refinement, returning the MNN pairs and the final credible mask (same arithmetic as
    gate_diag.evidence, which is checked equal to production)."""
    from sklearn.neighbors import NearestNeighbors
    k = min(20, len(A) - 1, len(B) - 1)
    ra = NearestNeighbors(n_neighbors=k + 1).fit(A).kneighbors(A)[0][:, k]
    rb = NearestNeighbors(n_neighbors=k + 1).fit(B).kneighbors(B)[0][:, k]
    na = NearestNeighbors(n_neighbors=k).fit(A).kneighbors(B, return_distance=False)
    nb = NearestNeighbors(n_neighbors=k).fit(B).kneighbors(A, return_distance=False)
    pairs = [(i, j) for j in range(len(B)) for i in na[j] if j in set(nb[i])]
    if not pairs:
        return None
    i, j = map(np.asarray, zip(*pairs))
    D = B[j] - A[i]; shift = np.median(D, axis=0)
    for _ in range(3):
        ok = np.linalg.norm(D - shift, axis=1) < np.minimum(ra[i], rb[j])
        if ok.sum() < 5:
            break
        shift = np.median(D[ok], axis=0)
    return {"i": i, "j": j, "ok": ok, "shift": shift, "ra": ra, "rb": rb,
            "obs": float(min(len(set(i[ok])) / len(A), len(set(j[ok])) / len(B)))}


def transferred_correction(X, Y, ia, ja, seed_boot=0):
    """Production global + local shift estimated in C from anchor cell indices found elsewhere."""
    from sklearn.neighbors import NearestNeighbors
    D = Y[ja] - X[ia]; shift = np.median(D, axis=0)
    k = min(20, len(Y) - 1)
    h = float(np.median(NearestNeighbors(n_neighbors=k + 1).fit(Y).kneighbors(Y)[0][:, k]))
    Yc = gd.local_shift(Y, shift, (ja, D, h))
    # stability and residuals in C (diagnostics only)
    ra = NearestNeighbors(n_neighbors=min(20, len(X) - 1) + 1).fit(X).kneighbors(X)[0][:, -1]
    rb = NearestNeighbors(n_neighbors=k + 1).fit(Y).kneighbors(Y)[0][:, k]
    res = np.linalg.norm(D - shift, axis=1)
    rng = np.random.default_rng(seed_boot)
    boot = np.array([np.median(D[rng.integers(0, len(D), len(D))], axis=0) for _ in range(50)])
    disp = Y - Yc
    stats = {"anchors": int(len(ja)), "anchor_source_cells": int(len(set(ia))), "anchor_target_cells": int(len(set(ja))),
             "shift_norm": float(np.linalg.norm(shift)), "bandwidth_h": h,
             "boot_shift_norm_sd": float(np.std(np.linalg.norm(boot, axis=1))),
             "boot_shift_dev_median": float(np.median(np.linalg.norm(boot - shift, axis=1))),
             "residual_median": float(np.median(res)), "residual_q90": float(np.quantile(res, 0.9)),
             "share_credible_in_C": float(np.mean(res < np.minimum(ra[ia], rb[ja]))),
             "displacement_norm_median": float(np.median(np.linalg.norm(disp, axis=1))),
             "displacement_norm_q90": float(np.quantile(np.linalg.norm(disp, axis=1), 0.9)),
             "displacement_finite": bool(np.isfinite(Yc).all())}
    return Yc, shift, stats


def sha(a) -> str:
    return hashlib.sha1(np.ascontiguousarray(a, dtype=np.float32).tobytes()).hexdigest()[:16]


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
    seed = 20260925 + i
    t0 = time.perf_counter()
    X, Y, cos = gd.coordinates(row["config_id"], S, T, seed, v3)          # base OT coordinates (production)
    XE, YE = rbl.weighted_coordinates(row["config_id"], S, T, seed, v3)    # MNN embedding only
    assert len(XE) == len(X) == S.n_obs and len(YE) == len(Y) == T.n_obs
    rec = {k: row[k] for k in ("level", "replicate", "case", "pair_id", "config_id")} | {
        "n_source": len(X), "n_target": len(Y), "base_X_sha": sha(X), "base_Y_sha": sha(Y),
        "source_ids_sha": hashlib.sha1("|".join(S.obs_names).encode()).hexdigest()[:16],
        "target_ids_sha": hashlib.sha1("|".join(T.obs_names).encode()).hexdigest()[:16]}
    # production arm: gate on C (reproduction check against the grid's diag; not refitted)
    _, Yp, dprod = gd.prod_correct(lb, X, Y)
    rec["production_gate"] = dprod
    rec["production_moved"] = bool(not np.array_equal(Yp, Y))
    cp = credible(X, Y)
    if cp is not None and dprod["mnncred_weight"] > 0 and cp["ok"].sum() >= 5:
        _, _, rec["production_correction_in_C"] = transferred_correction(X, Y, cp["i"][cp["ok"]], cp["j"][cp["ok"]])
    # weighted-B arm: gate + anchors from E, correction estimated in C
    _, _, dE = gd.prod_correct(lb, XE, YE)
    cE = credible(XE, YE)
    rec["B_gate"] = dE
    rec["B_obs_check"] = None if cE is None else cE["obs"]
    rec["B_credible_pairs"] = 0 if cE is None else int(cE["ok"].sum())
    rec["B_mnn_pairs"] = 0 if cE is None else int(len(cE["i"]))
    if cE is not None:
        ok = cE["ok"]
        rec["B_cover_source"] = len(set(cE["i"][ok])) / len(X); rec["B_cover_target"] = len(set(cE["j"][ok])) / len(Y)
    if dE["mnncred_weight"] > 0 and cE is not None and cE["ok"].sum() >= 5:
        Yb, shiftC, st = transferred_correction(X, Y, cE["i"][cE["ok"]], cE["j"][cE["ok"]])
        rec["B_correction_in_C"] = st
        if "production_correction_in_C" in rec:
            sp_ = np.median(Y[cp["j"][cp["ok"]]] - X[cp["i"][cp["ok"]]], axis=0)
            rec["B_vs_production_shift_cosine"] = float(shiftC @ sp_ / (np.linalg.norm(shiftC) * np.linalg.norm(sp_)))
            rec["B_vs_production_target_coord_max_diff"] = float(np.abs(Yb - Yp).max())
    else:
        Yb = Y.copy()
    Xb = X  # the source never moves (production moves the target only)
    rec["B_source_unchanged"] = bool(np.array_equal(Xb, X))
    args = wk.fit_args("splatter", "cpu", fit_workers)
    rec["fit_args"] = args
    work = Path(os.environ.get("DIAG_SCRATCH", "/tmp")) / f"fc_{os.getpid()}"
    code, log, run = v3.fit(Xb, Yb, cos, {"source": S.obs.copy(), "target": T.obs.copy()}, man, i, args, work)
    if code != 0 or run is None:
        (out / "fit.log").write_text(log[-20000:]); (out / "FAILED").write_text("")
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float)); shutil.rmtree(work, ignore_errors=True); return
    base = {"stage": "fixed_cost", "level": row["level"], "replicate": int(row["replicate"]), "case": row["case"], "pair_id": row["pair_id"],
            "config_id": row["config_id"], "arm": "weightedB", "seconds": round(time.perf_counter() - t0, 2)} | \
           {f"diag_{k}": v for k, v in dE.items()}
    pd.DataFrame(lb.score(run, pd.read_csv(row["truth"], sep="\t"), base)).to_csv(out / "score.tsv", sep="\t", index=False)
    for f in ("pair_metrics.csv", "run.json"):
        shutil.copy2(run / f, out / f)
    shutil.rmtree(work, ignore_errors=True)
    (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text(json.dumps({"seconds": round(time.perf_counter() - t0, 1)}))


def _one(args):
    row, fw = args
    try:
        run_task(row, fw)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("worklist", "run"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--procs", type=int, default=36)
    p.add_argument("--fit-workers", type=int, default=4)
    a = p.parse_args()
    if a.stage == "worklist":
        worklist(a.out); return
    from multiprocessing import get_context
    rows = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t").to_dict("records")
    rows = [r for r in rows if not (Path(r["out"]) / "DONE").exists()]
    with get_context("spawn").Pool(a.procs, maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(_one, [(r, a.fit_workers) for r in rows]):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()

"""Representation-change fits (user 2026-12-18, Growth-aware cancelled): the OT embedding and the MNN embedding are no
longer frozen. Production code (v3 grid snapshot 247d0a6) imported read-only; isolated output; nothing existing
overwritten. No ground-truth label, group proportion or rejection label enters any arm; truth is read only by score().

    python rep_fit.py worklist --out OUT
    python rep_fit.py run --out OUT --procs 36 [--fit-workers 4]

Arms (same cells, same order, same seed = 20260925 + manifest index, same fit arguments as the grid):
  W_full    E = rep_balance.weighted_coordinates (source weight 1/(2 n_S), target 1/(2 n_T) in HVG variance, scaling and
            PCA; unit rows when cos) is the ONE space for everything: production lb.correct(E, 'mnncovlocal') (anchors,
            gate, local shift all in E), then the production fit on the corrected E. 02_run_pair recalibrates the
            rejection cost c on these coordinates with the frozen within-side split null (acceptance 0.99), so no
            threshold of the old space is reused. Uniform weights (n_S = n_T) reproduce the production coordinates.
  A_full    E = gate_rep.balanced_coordinates(draw 0): HVG / scaling / PCA fitted on all cells of the smaller side plus a
            uniform label-blind draw of the larger side of the same size, every cell projected; then as W_full.
  B2_mass   gate and credible anchors from the weighted E, correction estimated in the production coordinates C,
            fit on C (= fixed_cost.py's weightedB arm, rerun because job 1248320 did not keep the couplings).
  prod_grid no fit: the grid's production fit, read to compute the same retained-block group mass / CMR.
Per fit: score.tsv (production score()), group mass and CMR (decision_diag.group_mass_cmr), run.json (c, cost scale),
the correction diagnostics, and fingerprints of the coordinates and cell ids.
Units: L5, L6 S25, L6 T25 x 4 cases x replicates 1-3 x gate_diag.CONFIGS.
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
import fixed_cost as fc  # noqa: E402
import decision_diag as dd  # noqa: E402
import rep_balance as rbl  # noqa: E402
import gate_rep as gr  # noqa: E402

ARMS = ["W_full", "A_full", "B2_mass", "prod_grid"]


def worklist(out: Path) -> None:
    rows = []
    for level in fc.LEVELS:
        for rep in (1, 2, 3):
            root = gd.L5_ROOT if level.startswith("L5") else gd.L6_ROOT
            man = f"{root}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(man)
            gbase = dd.GRID_L5 if level.startswith("L5") else dd.GRID_L6
            for i, (pid, bc) in enumerate(zip(m.pair_id, m.biological_case)):
                for cid in gd.CONFIGS:
                    enc = cid.split("|")[0]; ckey = cid.replace("|", "__")
                    for arm in ARMS:
                        rows.append({"level": level, "replicate": rep, "pair_id": pid, "manifest": man, "index": i,
                                     "truth": f"{root}/rep{rep}/{level}/{pid}/truth/population_truth.tsv",
                                     "config_id": cid, "case": fc.CASES[bc], "arm": arm,
                                     "grid": f"{gbase}/{level}__rep{rep}__{pid}/{enc}__none/{ckey}",
                                     "out": str(out / "rows" / f"{level}__rep{rep}__{bc}" / ckey / arm)})
    out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(rows).to_csv(out / "WORKLIST.tsv", sep="\t", index=False)
    print(len(rows), "tasks")


def ids_sha(names) -> str:
    return hashlib.sha1("|".join(names).encode()).hexdigest()[:16]


def run_task(row: dict, fit_workers: int) -> None:
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    import v3_common as v3
    import worker as wk
    lb = v3.lb
    t0 = time.perf_counter()
    truth = pd.read_csv(row["truth"], sep="\t")
    rec = {k: row[k] for k in ("level", "replicate", "case", "pair_id", "config_id", "arm")}
    base = {"stage": "rep_fit", "level": row["level"], "replicate": int(row["replicate"]), "case": row["case"],
            "pair_id": row["pair_id"], "config_id": row["config_id"], "arm": row["arm"]}
    if row["arm"] == "prod_grid":
        grid = Path(row["grid"])
        assert (grid / "DONE").exists() or (grid / "score.tsv").exists(), grid
        rec["mass"] = dd.group_mass_cmr(grid, truth, out)
        rec["run"] = json.loads((grid / "run.json").read_text())
        shutil.copy2(grid / "score.tsv", out / "score.tsv"); shutil.copy2(grid / "run.json", out / "run.json")
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
        (out / "DONE").write_text(json.dumps({"seconds": round(time.perf_counter() - t0, 1)}))
        return
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == row["pair_id"]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    X, Y, cos = gd.coordinates(row["config_id"], S, T, seed, v3)   # production OT coordinates C
    rec |= {"n_source": len(X), "n_target": len(Y), "C_X_sha": fc.sha(X), "C_Y_sha": fc.sha(Y),
            "source_ids_sha": ids_sha(S.obs_names), "target_ids_sha": ids_sha(T.obs_names)}
    if row["arm"] in ("W_full", "B2_mass"):
        XE, YE = rbl.weighted_coordinates(row["config_id"], S, T, seed, v3)
    else:
        XE, YE = gr.balanced_coordinates(row["config_id"], S, T, seed, v3, 0)
        XE, YE = np.asarray(XE, np.float32), np.asarray(YE, np.float32)
    assert len(XE) == len(X) and len(YE) == len(Y) and XE.shape[1] == X.shape[1]
    rec |= {"E_X_sha": fc.sha(XE), "E_Y_sha": fc.sha(YE),
            "E_equals_C": bool(np.array_equal(XE, X) and np.array_equal(YE, Y)),
            "E_minus_C_maxabs": float(max(np.abs(XE - X).max(), np.abs(YE - Y).max()))}
    if row["arm"] in ("W_full", "A_full"):
        Xf, Yf, diag = gd.prod_correct(lb, XE, YE)        # anchors, gate and shift in E
        rec["gate"] = diag
        rec["moved"] = bool(not np.array_equal(Yf, YE))
    else:                                                   # B2: gate + anchors in E, correction in C
        _, _, diag = gd.prod_correct(lb, XE, YE)
        cE = fc.credible(XE, YE)
        rec["gate"] = diag
        rec["B_credible_pairs"] = 0 if cE is None else int(cE["ok"].sum())
        if diag["mnncred_weight"] > 0 and cE is not None and cE["ok"].sum() >= 5:
            Yf, _, rec["correction_in_C"] = fc.transferred_correction(X, Y, cE["i"][cE["ok"]], cE["j"][cE["ok"]])
        else:
            Yf = Y.copy()
        Xf = X
        rec["moved"] = bool(not np.array_equal(Yf, Y))
    args = wk.fit_args("splatter", "cpu", fit_workers)
    rec["fit_args"] = args
    work = Path(os.environ.get("DIAG_SCRATCH", "/tmp")) / f"rf_{os.getpid()}"
    code, log, run = v3.fit(Xf, Yf, cos, {"source": S.obs.copy(), "target": T.obs.copy()}, man, i, args, work)
    if code != 0 or run is None:
        (out / "fit.log").write_text(log[-20000:]); (out / "FAILED").write_text("")
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float)); shutil.rmtree(work, ignore_errors=True)
        return
    base |= {"seconds": round(time.perf_counter() - t0, 2)} | {f"diag_{k}": v for k, v in diag.items()}
    pd.DataFrame(lb.score(run, truth, base)).to_csv(out / "score.tsv", sep="\t", index=False)
    rec["mass"] = dd.group_mass_cmr(run, truth, out)
    rec["run"] = json.loads((run / "run.json").read_text())
    for f in ("pair_metrics.csv", "run.json"):
        shutil.copy2(run / f, out / f)
    cc = run / "cell_confidence.csv"
    cc = cc if cc.exists() else run / "cell_confidence.csv.gz"
    pd.read_csv(cc).to_csv(out / "cell_confidence.csv.gz", index=False)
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
    rows.sort(key=lambda r: r["arm"] == "prod_grid")  # fits first
    with get_context("spawn").Pool(a.procs, maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(_one, [(r, a.fit_workers) for r in rows]):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()

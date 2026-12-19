"""Frozen configuration for the L0-L6 rerun (approved by the user 2026-12-18):
W_full embedding + swap-symmetric 'min' MNN gate. Production code (247d0a6) read-only; isolated, versioned output.

    python wfull_min_rerun.py worklist --out OUT
    python wfull_min_rerun.py run --out OUT --procs 36 [--fit-workers 4]

Per unit (same cells, order and seed = 20260925 + manifest index as the grid):
  1. E = rep_balance.weighted_coordinates (side weights 1/(2 n_S), 1/(2 n_T); unit rows when cos).
  2. Gate, both orientations of the production arithmetic (gate_diag.gate_copy, checked equal to production):
       forward  (E_S, E_T): obs, ref_S (source random halves), dis_S (source KMeans(2) halves), anchors, shift
       swapped  (E_T, E_S): ref_T, dis_T from the target (obs is symmetric; the gap is recorded)
     ref = min(ref_S, ref_T), dis = min(dis_S, dis_T); open = ref > dis and obs > dis. The decision does not depend on
     which side is called source.
  3. Open: the production mnncovlocal displacement of the target with the forward anchors (local kernel, or the global
     shift when < 5 anchors, as production with w = 1). Closed: nothing moves.
  4. Production fit on the corrected E (02_run_pair recalibrates c in E with the frozen within-side split null,
     acceptance 0.99, UOT eps 0.1, lambda 1); production score() and dd.group_mass_cmr() as diagnostics.
  5. Primary metrics with the unified evaluator (unified_metrics.py, user 2026-12-18), M4-E and M4-R: primary Rejection F1
     from the effective labels (either side retains nothing -> both sides rejected; else the native gates), native-gate
     F1 kept as a diagnostic column (TP / FP / FN kept for both), CMR from the retained x retained block with
     a_i = 1/n, b_j = 1/m -> unified_per_fit.tsv, unified_groups.tsv. M4-E is the primary readout.
Units: L0-L5 + six L6 levels x 4 cases x replicates 1-3 x gate_diag.CONFIGS (C1, base) = 288 fits.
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

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))   # local layout: unified_metrics.py, mass_recovery.py
sys.path.insert(0, str(Path(__file__).resolve().parent))          # TACC layout: everything in code/
import gate_diag as gd  # noqa: E402
import fixed_cost as fc  # noqa: E402
import decision_diag as dd  # noqa: E402
import rep_balance as rbl  # noqa: E402
from b_gate import LEVELS  # noqa: E402

CASES = fc.CASES


def worklist(out: Path) -> None:
    rows = []
    for level in LEVELS:
        root = gd.L6_ROOT if level.startswith("L6") else gd.L5_ROOT
        for rep in (1, 2, 3):
            man = f"{root}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(man)
            for i, (pid, bc) in enumerate(zip(m.pair_id, m.biological_case)):
                for cid in gd.CONFIGS:
                    rows.append({"level": level, "replicate": rep, "pair_id": pid, "biological_case": bc, "case": CASES[bc],
                                 "manifest": man, "index": i, "config_id": cid,
                                 "truth": f"{root}/rep{rep}/{level}/{pid}/truth/population_truth.tsv",
                                 "out": str(out / "rows" / f"{level}__rep{rep}__{bc}" / cid.replace("|", "__"))})
    out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(rows).to_csv(out / "WORKLIST.tsv", sep="\t", index=False)
    (out / "FROZEN_CONFIG.json").write_text(json.dumps({
        "embedding": "rep_balance.weighted_coordinates (W_full)", "gate": "mnncovlocal arithmetic, symmetric min",
        "rule": "ref=min(ref_S,ref_T); dis=min(dis_S,dis_T); open = ref>dis and obs>dis",
        "correction": "production local kernel displacement of the target, forward anchors; global shift if <5 anchors",
        "calibration": "02_run_pair within_side_split, acceptance 0.99, recomputed on the corrected embedding",
        "production_code": "v3_grid_l0l6_20261217/code (247d0a6)", "configs": list(gd.CONFIGS)}, indent=1))
    print(len(rows), "fits")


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
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == row["pair_id"]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    _, _, cos = gd.coordinates(row["config_id"], S, T, seed, v3)
    XE, YE = rbl.weighted_coordinates(row["config_id"], S, T, seed, v3)
    shift, anchors, gf = gd.gate_copy(XE, YE)
    _, _, gs = gd.gate_copy(YE, XE)
    ref, dis = min(gf["ref"], gs["ref"]), min(gf["dis"], gs["dis"])
    is_open = bool(ref > dis and gf["obs"] > dis)
    rec = {k: row[k] for k in ("level", "replicate", "case", "pair_id", "config_id")} | {
        "n_source": len(XE), "n_target": len(YE), "E_X_sha": fc.sha(XE), "E_Y_sha": fc.sha(YE),
        "gate_forward": {k: gf[k] for k in ("obs", "ref", "dis", "score", "w")},
        "gate_swapped": {k: gs[k] for k in ("obs", "ref", "dis", "score", "w")},
        "obs_gap": abs(gf["obs"] - gs["obs"]), "ref_min": ref, "dis_min": dis, "open": is_open}
    if is_open:
        if anchors is None or len(anchors[0]) < 5:
            Yf = YE - np.broadcast_to(np.asarray(shift, YE.dtype), YE.shape); rec["global_fallback"] = True
        else:
            Yf = gd.local_shift(YE, shift, anchors); rec["global_fallback"] = False
    else:
        Yf = YE.copy()
    rec["anchors"] = 0 if anchors is None else int(len(anchors[0]))
    rec["disp_norm_median"] = float(np.median(np.linalg.norm(YE - Yf, axis=1)))
    args = wk.fit_args("splatter", "cpu", fit_workers); rec["fit_args"] = args
    work = Path(os.environ.get("DIAG_SCRATCH", "/tmp")) / f"wm_{os.getpid()}"
    code, log, run = v3.fit(XE, Yf, cos, {"source": S.obs.copy(), "target": T.obs.copy()}, man, i, args, work)
    if code != 0 or run is None:
        (out / "fit.log").write_text(log[-20000:]); (out / "FAILED").write_text("")
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float)); shutil.rmtree(work, ignore_errors=True); return
    truth = pd.read_csv(row["truth"], sep="\t")
    base = {"stage": "wfull_min", "level": row["level"], "replicate": int(row["replicate"]), "case": row["case"],
            "pair_id": row["pair_id"], "config_id": row["config_id"], "arm": "W_full_min", "gate_open": is_open,
            "seconds": round(time.perf_counter() - t0, 2)}
    pd.DataFrame(lb.score(run, truth, base)).to_csv(out / "score.tsv", sep="\t", index=False)
    rec["mass"] = dd.group_mass_cmr(run, truth, out)
    unified(run, truth, row, out)
    rec["run"] = json.loads((run / "run.json").read_text())
    for f in ("pair_metrics.csv", "run.json"):
        shutil.copy2(run / f, out / f)
    cc = run / "cell_confidence.csv"
    pd.read_csv(cc if cc.exists() else run / "cell_confidence.csv.gz").to_csv(out / "cell_confidence.csv.gz", index=False)
    np.savez_compressed(out / "coupling_m4e.npz", coupling=np.load(run / "coupling_m4e.npz")["coupling"].astype(np.float32))
    shutil.rmtree(work, ignore_errors=True)
    (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text(json.dumps({"seconds": round(time.perf_counter() - t0, 1)}))


def unified(run: Path, truth: pd.DataFrame, row: dict, out: Path) -> None:
    """Unified primary metrics (unified_metrics.py) for M4-E and M4-R from the run's own gate and coupling."""
    import unified_metrics as um
    f = run / "cell_confidence.csv"
    cells = pd.read_csv(f if f.exists() else run / "cell_confidence.csv.gz")
    tr = truth[["side", "observation_id", "group", "should_reject"]]
    rows, groups = [], []
    for method in ("M4-E", "M4-R"):
        c = cells[cells.method == method].merge(tr, on=["side", "observation_id"], how="left", validate="one_to_one")
        assert c.group.notna().all() and (c.retained.astype(bool) == ~c.rejected.astype(bool)).all()
        s, t = c[c.side == "source"], c[c.side == "target"]
        P = np.load(run / f"coupling_{method.lower().replace('-', '')}.npz")["coupling"]
        assert P.shape == (len(s), len(t))
        M = um.block_group_mass(P, s.group.astype(str), t.group.astype(str), ~s.rejected.astype(bool), ~t.rejected.astype(bool))
        key = {"level": row["level"], "replicate": int(row["replicate"]), "case": um.case_key(row["case"]),
               "pair_id": row["pair_id"], "config_id": row["config_id"], "arm": "W_full_min", "method": method,
               "decision": "native binary gate", "mass_support": "retained x retained block"}
        r, g = um.evaluate(row["case"], s, t, M, key, gated=True); rows += r; groups.append(g)
    pd.DataFrame(rows).to_csv(out / "unified_per_fit.tsv", sep="\t", index=False)
    pd.concat(groups, ignore_index=True).to_csv(out / "unified_groups.tsv", sep="\t", index=False)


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

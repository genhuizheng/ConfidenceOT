"""Forced-ON W_full fits for the units where the swap-symmetric min gate opens but W_full's source-only gate is closed
(gate_sym_analysis.py, E_w space; user 2026-12-18: reuse existing ON/OFF fits, add only the few that are missing).
Production code (247d0a6) read-only; isolated output; no truth in any step but score().

    python gatesym_fit.py run --out OUT --procs 6 [--fit-workers 4]

Per unit: E_w = rep_balance.weighted_coordinates (as rep_fit.py W_full); the production mnncovlocal correction on E_w
with the gate forced open (gate_diag.gate_copy anchors and shift; local kernel displacement, or the global shift when
< 5 anchors, exactly as production with w = 1); production fit (c recalibrated in E_w), score() and CMR.
The 6 units are every unit of L0-L6 x 4 cases x 3 replicates x {C1, base} whose E_w min gate differs from its E_w
source-only gate (job 1249442 records).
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

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gate_diag as gd  # noqa: E402
import fixed_cost as fc  # noqa: E402
import decision_diag as dd  # noqa: E402
import rep_balance as rbl  # noqa: E402

CFG = {"C1": gd.CONFIGS[0], "base": gd.CONFIGS[1]}
UNITS = [("L0_matched", 2, "populations_disjoint", "base"), ("L6_cells0p25_source", 3, "all_shared", "base"),
         ("L6_cells0p25_source", 2, "population_emerged", "C1"), ("L6_cells0p25_source", 1, "population_emerged", "base"),
         ("L6_cells0p25_source", 2, "population_emerged", "base"), ("L6_cells0p25_source", 3, "population_emerged", "base")]


def rows(out: Path) -> list[dict]:
    rs = []
    for level, rep, bc, cfg in UNITS:
        root = gd.L6_ROOT if level.startswith("L6") else gd.L5_ROOT
        man = f"{root}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(man)
        i = int(np.flatnonzero(m.biological_case.to_numpy() == bc)[0]); pid = m.pair_id.iloc[i]
        rs.append({"level": level, "replicate": rep, "bc": bc, "cfg": cfg, "config_id": CFG[cfg], "manifest": man, "index": i,
                   "pair_id": pid, "truth": f"{root}/rep{rep}/{level}/{pid}/truth/population_truth.tsv",
                   "out": str(out / "rows" / f"{level}__rep{rep}__{bc}" / CFG[cfg].replace("|", "__") / "W_full_on")})
    return rs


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
    shift, anchors, g = gd.gate_copy(XE, YE)
    rec = {k: row[k] for k in ("level", "replicate", "bc", "cfg", "pair_id")} | {"E_X_sha": fc.sha(XE), "E_Y_sha": fc.sha(YE),
                                                                               "gate_src": g}
    if anchors is None or len(anchors[0]) < 5:
        Yf = YE - np.broadcast_to(np.asarray(shift, YE.dtype), YE.shape); rec["global_fallback"] = True
    else:
        Yf = gd.local_shift(YE, shift, anchors); rec["global_fallback"] = False
    rec["anchors"] = 0 if anchors is None else int(len(anchors[0]))
    rec["disp_norm_median"] = float(np.median(np.linalg.norm(YE - Yf, axis=1)))
    args = wk.fit_args("splatter", "cpu", fit_workers); rec["fit_args"] = args
    work = Path(os.environ.get("DIAG_SCRATCH", "/tmp")) / f"gs_{os.getpid()}"
    code, log, run = v3.fit(XE, Yf, cos, {"source": S.obs.copy(), "target": T.obs.copy()}, man, i, args, work)
    if code != 0 or run is None:
        (out / "fit.log").write_text(log[-20000:]); (out / "FAILED").write_text("")
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float)); shutil.rmtree(work, ignore_errors=True); return
    truth = pd.read_csv(row["truth"], sep="\t")
    base = {"stage": "gatesym_fit", "level": row["level"], "replicate": int(row["replicate"]), "case": row["bc"],
            "pair_id": row["pair_id"], "config_id": row["config_id"], "arm": "W_full_on", "seconds": round(time.perf_counter() - t0, 2)}
    pd.DataFrame(lb.score(run, truth, base)).to_csv(out / "score.tsv", sep="\t", index=False)
    rec["mass"] = dd.group_mass_cmr(run, truth, out)
    rec["run"] = json.loads((run / "run.json").read_text())
    for f in ("pair_metrics.csv", "run.json"):
        shutil.copy2(run / f, out / f)
    shutil.copy2(row["truth"], out / "truth.tsv")
    cc = run / "cell_confidence.csv"
    pd.read_csv(cc if cc.exists() else run / "cell_confidence.csv.gz").to_csv(out / "cell_confidence.csv.gz", index=False)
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
    p.add_argument("stage", choices=("run",))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--procs", type=int, default=6)
    p.add_argument("--fit-workers", type=int, default=4)
    a = p.parse_args()
    rs = rows(a.out)
    a.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rs).to_csv(a.out / "WORKLIST.tsv", sep="\t", index=False)
    from multiprocessing import get_context
    with get_context("spawn").Pool(a.procs) as pool:
        for _ in pool.imap_unordered(_one, [(r, a.fit_workers) for r in rs]):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rs), "of", len(rs))


if __name__ == "__main__":
    main()

"""Step 1 of PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md: every grid configuration (296) under the frozen
W_full + min algorithm on the selection replicates (Splatter N = 5,000, rep1-3, L0-L5 + six L6 levels x 4 cases).

    python cs_run.py worklist --out OUT [--pilot]
    python cs_run.py run --out OUT --procs 36 --fit-workers 4 [--shard i --nshards n]

The fit is wfull_min_rerun.run_task (job 1249708, approved 2026-12-18) with two differences, neither of which changes a
number:
  - the cosine flag comes from gate_diag.spec_of (run_task recomputed the unweighted PCA only to read it);
  - the M4-E / M4-R couplings are not saved (about 1.6 TB for 42,624 fits); gates, scores, unified rows and per-group
    masses are.
--pilot: all 296 configurations on two units (L5 rep1 population_emerged, L6 S25 rep1 population_lost), for the local
check that every configuration runs and that C1 / base equal job 1249708.
CS_SIM_LOCAL (optional): local folder that replaces the TACC prefix /scratch/10119/ghzheng/OT_project in data paths.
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

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))                                # local: unified_metrics.py, mass_recovery.py
sys.path.insert(0, str(HERE.parent / "gate_diagnosis_20261218"))    # local: gate_diag, rep_balance, wfull_min_rerun
sys.path.insert(0, str(HERE))                                       # TACC: everything flat in code/
import gate_diag as gd  # noqa: E402
import fixed_cost as fc  # noqa: E402
import decision_diag as dd  # noqa: E402
import rep_balance as rbl  # noqa: E402
import wfull_min_rerun as wm  # noqa: E402
from b_gate import LEVELS  # noqa: E402

TACC_SIM = "/scratch/10119/ghzheng/OT_project"
PILOT = [("L5_batch_perturb_imbalance", 1, "population_emerged"), ("L6_cells0p25_source", 1, "population_lost")]


def local(path: str) -> str:
    loc = os.environ.get("CS_SIM_LOCAL")
    return path.replace(TACC_SIM, loc) if loc else path


def all_configs() -> list[str]:
    import v3_common as v3
    return [c for spec in v3.grid_keys() for c in v3.config_ids(spec)]


def worklist(out: Path, pilot: bool) -> None:
    cids = all_configs()
    assert len(cids) == len(set(cids)) == 296, len(cids)
    rows = []
    for level in LEVELS:
        root = gd.L6_ROOT if level.startswith("L6") else gd.L5_ROOT
        for rep in (1, 2, 3):
            if pilot and not any(level == u[0] and rep == u[1] for u in PILOT):
                continue
            man = f"{root}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(local(man))
            for i, (pid, bc) in enumerate(zip(m.pair_id, m.biological_case)):
                if pilot and (level, rep, bc) not in PILOT:
                    continue
                for cid in cids:
                    rows.append({"level": level, "replicate": rep, "pair_id": pid, "biological_case": bc, "case": wm.CASES[bc],
                                 "manifest": man, "index": i, "config_id": cid,
                                 "truth": f"{root}/rep{rep}/{level}/{pid}/truth/population_truth.tsv",
                                 "out": str(out / "rows" / f"{level}__rep{rep}__{bc}" / cid.replace("|", "__"))})
    out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(rows).to_csv(out / "WORKLIST.tsv", sep="\t", index=False)
    (out / "FROZEN_CONFIG.json").write_text(json.dumps({
        "plan": "ot_depth_benchmark_20261117/PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md (83e441a)",
        "fit": "wfull_min_rerun.run_task (job 1249708) without coupling files", "configs": len(cids),
        "units": len(rows) // len(cids), "pilot": pilot}, indent=1))
    print(len(rows), "fits")


def run_task(row: dict, fit_workers: int) -> None:
    """wfull_min_rerun.run_task, the same steps; see the module docstring for the two differences."""
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    import v3_common as v3
    import worker as wk
    lb = v3.lb
    t0 = time.perf_counter()
    man = pd.read_csv(local(row["manifest"])); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == row["pair_id"]
    S, T = ad.read_h5ad(local(r.source_h5ad)), ad.read_h5ad(local(r.target_h5ad))
    seed = 20260925 + i
    cos = gd.spec_of(row["config_id"], v3)[3]
    XE, YE = rbl.weighted_coordinates(row["config_id"], S, T, seed, v3)
    t_embed = time.perf_counter() - t0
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
    t_gate = time.perf_counter() - t0 - t_embed
    args = wk.fit_args("splatter", "cpu", fit_workers); rec["fit_args"] = args
    work = Path(os.environ.get("DIAG_SCRATCH", "/tmp")) / f"cs_{os.getpid()}"
    code, log, run = v3.fit(XE, Yf, cos, {"source": S.obs.copy(), "target": T.obs.copy()}, man, i, args, work)
    if code != 0 or run is None:
        (out / "fit.log").write_text(log[-20000:]); (out / "FAILED").write_text("")
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float)); shutil.rmtree(work, ignore_errors=True); return
    truth = pd.read_csv(local(row["truth"]), sep="\t")
    base = {"stage": "config_selection", "level": row["level"], "replicate": int(row["replicate"]), "case": row["case"],
            "pair_id": row["pair_id"], "config_id": row["config_id"], "arm": "W_full_min", "gate_open": is_open,
            "seconds": round(time.perf_counter() - t0, 2)}
    pd.DataFrame(lb.score(run, truth, base)).to_csv(out / "score.tsv", sep="\t", index=False)
    rec["mass"] = dd.group_mass_cmr(run, truth, out)
    wm.unified(run, truth, row, out)
    rec["run"] = json.loads((run / "run.json").read_text())
    for f in ("pair_metrics.csv", "run.json"):
        shutil.copy2(run / f, out / f)
    cc = run / "cell_confidence.csv"
    pd.read_csv(cc if cc.exists() else run / "cell_confidence.csv.gz").to_csv(out / "cell_confidence.csv.gz", index=False)
    shutil.rmtree(work, ignore_errors=True)
    rec["seconds"] = {"embed": round(t_embed, 1), "gate": round(t_gate, 1), "total": round(time.perf_counter() - t0, 1)}
    (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text(json.dumps(rec["seconds"]))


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
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--procs", type=int, default=36)
    p.add_argument("--fit-workers", type=int, default=4)
    p.add_argument("--shard", type=int, default=0)
    p.add_argument("--nshards", type=int, default=1)
    p.add_argument("--configs", nargs="*", help="run only these configuration ids")
    a = p.parse_args()
    if a.stage == "worklist":
        worklist(a.out, a.pilot); return
    from multiprocessing import get_context
    rows = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t").to_dict("records")[a.shard::a.nshards]
    if a.configs:
        rows = [r for r in rows if r["config_id"] in set(a.configs)]
    rows = [r for r in rows if not (Path(r["out"]) / "DONE").exists()]
    print(f"shard {a.shard}/{a.nshards}: {len(rows)} fits to run", flush=True)
    with get_context("spawn").Pool(a.procs, maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(_one, [(r, a.fit_workers) for r in rows]):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows), flush=True)


if __name__ == "__main__":
    main()

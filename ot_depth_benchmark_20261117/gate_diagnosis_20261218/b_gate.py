"""MNN gate on the production vs the weighted-B embedding, in both orientations (user 2026-12-18). Gate only, no OT fit.

    python b_gate.py run --procs 36

Units: L0-L5 (splatter_n5000_default_paired_20261103) and the six L6 levels (l6_cellnumber_20261216) x 4 cases x reps 1-3
x the two representations (C1, base) = 288.
Per unit, the production gate arithmetic (gate_diag.gate_copy: credible MNN coverage, source-only shared / disjoint
references, w = 1[score > 0]) on
  prod      the production coordinates (X, Y)                      = the grid's decision (checked against grid diag)
  prod_sw   the production coordinates with the roles swapped (Y, X)  (references then come from the target)
  B         rep_balance.weighted_coordinates (XE, YE)              = the B gate of fixed_cost.py (B1 and B2)
  B_sw      (YE, XE)
Recorded: obs, ref, dis, score, w, credible pairs, cover per side, anchors, KMeans half sizes. No label, cluster outcome
or OT result enters; truth is not read.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
import json
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gate_diag as gd  # noqa: E402
import rep_balance as rbl  # noqa: E402

ROOT = Path("/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/gate_diagnosis_20261218")
LEVELS = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"] + \
         [f"L6_cells{f}_{s}" for s in ("source", "target") for f in ("0p75", "0p5", "0p25")]
KEEP = ("obs", "ref", "dis", "score", "w", "obs_credible_pairs_round1", "obs_credible_pairs_round2", "obs_credible_pairs_round3",
        "obs_cover_A", "obs_cover_B", "obs_mnn_pairs", "kmeans_half_sizes", "ref_cover_A", "ref_cover_B", "dis_cover_A", "dis_cover_B")


def gate(A, B) -> dict:
    _, anchors, g = gd.gate_copy(A, B)
    out = {k: g.get(k) for k in KEEP}
    out["anchors"] = 0 if anchors is None else int(len(anchors[0]))
    return out


def run_unit(row: dict) -> None:
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    import v3_common as v3
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    X, Y, _ = gd.coordinates(row["config_id"], S, T, seed, v3)
    XE, YE = rbl.weighted_coordinates(row["config_id"], S, T, seed, v3)
    rec = {k: row[k] for k in ("level", "replicate", "pair_id", "biological_case", "config_id")} | {"n_source": len(X), "n_target": len(Y)}
    rec["prod"] = gate(X, Y); rec["prod_sw"] = gate(Y, X); rec["B"] = gate(XE, YE); rec["B_sw"] = gate(YE, XE)
    if len(X) == len(Y):  # uniform weights: B must equal production
        rec["B_equals_prod_when_equal_sizes"] = bool(rec["B"]["w"] == rec["prod"]["w"] and np.isclose(rec["B"]["obs"], rec["prod"]["obs"]))
    (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text("")


def worklist() -> list[dict]:
    rows = []
    for level in LEVELS:
        root = gd.L6_ROOT if level.startswith("L6") else gd.L5_ROOT
        for rep in (1, 2, 3):
            man = f"{root}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(man)
            for i, (pid, bc) in enumerate(zip(m.pair_id, m.biological_case)):
                for cid in gd.CONFIGS:
                    rows.append({"level": level, "replicate": rep, "pair_id": pid, "biological_case": bc, "manifest": man, "index": i,
                                 "config_id": cid, "out": str(ROOT / "out_bgate" / "rows" / f"{level}__rep{rep}__{bc}" / cid.replace("|", "__"))})
    return rows


def _one(row):
    try:
        run_unit(row)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("run", "check"))
    p.add_argument("--procs", type=int, default=36)
    a = p.parse_args()
    rows = worklist()
    if a.stage == "check":
        print(len(rows), pd.DataFrame(rows).groupby("level").size().to_dict()); return
    from multiprocessing import get_context
    with get_context("spawn").Pool(a.procs, maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(_one, rows):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()

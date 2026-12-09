"""met_cell_match for the existing baseline OT couplings of the 2026-10-22 Level 2 run (user 2026-12-08: "先打分现有的"),
read-only on lineage_validation/level2_pairwise_ot/full/<unit>/<method>/coupling.npz.

    python lineage_validation/baseline_ot_clade_20261208/01_score_level2_baselines.py --level2 LEVEL2_FULL \
        --bundles CRISPR_BUNDLES --clades CELLS_TSV_GZ (--out OUT | --stdout)

Methods (as run on 2026-10-22, run_pairwise.py):
    A_standard_OT  logCPM, PCA 30, squared Euclidean, balanced OT (uniform marginals), no rejection
    B_our_OT       ranknm256_noscale_ds_cos, UOT with rejection budget 0 (not an M4-E gate)
Neither has a gate, so every cell counts as retained. Coupling rows / columns follow cells.tsv.gz (side source, then
target, in file order).

met_cell_match and same_clade_mass are 30_met_cell_overlap.py's / 10_score_arms.py's functions (imported, not copied),
with retained = True for all cells. Two cell sets per unit:
    all_level2   every cell of the Level 2 plan
    v3_cells     only the cells that are also in the v3 unit (bundle source_ids / target_ids), so the cell set matches
                 the ConfidenceOT rows; the argmax runs over these primaries only
The overlap with the v3 unit is reported (n_source_v3, n_target_v3). Clades as 30_ (KP A2 family/clade; Quinn
LineageGroup from the bundle). Writes OUT/met_cell_match_level2_baselines.tsv; refuses to overwrite.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(os.environ.get("CONFIDENCEOT_REPO") or Path(__file__).resolve().parents[2])


def _load(name: str, path: Path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
    return m


S30 = _load("met_cell_overlap_30", REPO / "growth_confidenceot_20261203" / "30_met_cell_overlap.py")
S10 = S30.S10
METHODS = ("A_standard_OT", "B_our_OT")


def all_retained(sid: np.ndarray, tid: np.ndarray) -> pd.DataFrame:
    return pd.DataFrame({"side": ["source"] * len(sid) + ["target"] * len(tid),
                         "observation_id": np.r_[sid, tid], "retained": True})


def score(P, sid, tid, b, kp_map) -> dict:
    g = all_retained(sid, tid)
    cs, ct = S10.clade_of(b, kp_map, sid, "source"), S10.clade_of(b, kp_map, tid, "target")
    m = S10.same_clade(g, P, sid, tid, cs, ct)
    return S30.met_cell_match(g, P, sid, tid, cs, ct) | {"same_clade_mass": m.get("same_clade", np.nan),
                                                        "n_source": len(sid), "n_target": len(tid)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--level2", type=Path, required=True, help="level2_pairwise_ot/full")
    ap.add_argument("--bundles", type=Path, required=True)
    ap.add_argument("--clades", type=Path, required=True)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--stdout", action="store_true")
    a = ap.parse_args()
    if not a.stdout:
        if a.out is None:
            raise SystemExit("--out or --stdout")
        if (a.out / "met_cell_match_level2_baselines.tsv").exists():
            raise SystemExit(f"{a.out}/met_cell_match_level2_baselines.tsv exists; not overwritten")
    c = pd.read_csv(a.clades, sep="\t", usecols=["cell", "family", "clade"], dtype=str)
    ok = ~c.clade.fillna("").isin(S10.NO_CLADE)
    kp_map = dict(zip(c.cell[ok], c.family[ok] + "/" + c.clade[ok]))
    rows = []
    for ud in sorted(p for p in a.level2.iterdir() if p.is_dir()):
        u = "L23__" + ud.name
        bf = a.bundles / f"{u}.pkl"
        if not bf.exists():
            rows.append({"unit": u, "status": "no bundle"}); continue
        b = pickle.load(open(bf, "rb"))
        cells = pd.read_csv(ud / "cells.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
        sid = cells.loc[cells.side == "source", "cell"].to_numpy(str)
        tid = cells.loc[cells.side == "target", "cell"].to_numpy(str)
        v3s = np.isin(sid, np.asarray(b["source_ids"]).astype(str))
        v3t = np.isin(tid, np.asarray(b["target_ids"]).astype(str))
        for meth in METHODS:
            base = {"unit": u, "method": meth, "n_source_v3": int(v3s.sum()), "n_target_v3": int(v3t.sum()),
                    "n_source_bundle": len(b["source_ids"]), "n_target_bundle": len(b["target_ids"])}
            f = ud / meth / "coupling.npz"
            if not f.exists():
                rows.append(base | {"cells": "all_level2", "status": "missing"}); continue
            P = np.load(f)["coupling"].astype(np.float64)
            if P.shape != (len(sid), len(tid)):
                rows.append(base | {"cells": "all_level2", "status": f"shape {P.shape} != cells {len(sid)}x{len(tid)}"}); continue
            rows.append(base | {"cells": "all_level2"} | score(P, sid, tid, b, kp_map))
            rows.append(base | {"cells": "v3_cells"} | score(P[np.ix_(v3s, v3t)], sid[v3s], tid[v3t], b, kp_map))
        print(u, flush=True, file=sys.stderr)
    t = pd.DataFrame(rows)
    if a.stdout:
        with pd.option_context("display.width", 250, "display.max_columns", 30):
            print(t.to_string(index=False))
        return
    a.out.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out / "met_cell_match_level2_baselines.tsv", sep="\t", index=False)
    print(f"{len(t)} rows -> {a.out}/met_cell_match_level2_baselines.tsv")


if __name__ == "__main__":
    main()

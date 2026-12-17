"""Worklist of the gate-free fits that get a fixed-cutoff rejection (user rule 2026-12-17): every L0-L6 unit, twice.

    python build_worklist.py --bench B --root ROOT

  internal_uot  entropic UOT, cost C1: S1 rows of splatter_n5000 (L0-L5; the A4 / A5 ablation rows are not part of the
                L0-L6 design) and of l6_cellnumber_20261216/internal (L6)
  moscot_unbal  moscot unbalanced, the authors' preprocessing: splatter_ext (L1-L5), l0_external_20261216/external (L0),
                l6_cellnumber_20261216/external (L6)
Each row carries the original job (same inputs, same index / seed) and the original row directory (stored metrics,
the check). Writes ROOT/WORKLIST.tsv. Light pandas, one thread.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

ENVS = {"internal_uot": "/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python",
        "moscot_unbal": "/scratch/10119/ghzheng/OT_project/envs/otdb_moscot/bin/python"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", type=Path, required=True)
    ap.add_argument("--root", type=Path, required=True)
    a = ap.parse_args()
    rows = []
    for wl in ("splatter_n5000", "l6_cellnumber_20261216/internal"):
        t = pd.read_csv(a.bench / wl / "WORKLIST.tsv", sep="\t")
        t = t[(t.stage == "s1") & (t.cost == "C1") & ~t.row_id.str.contains("__A4_|__A5_")]
        for r in t.itertuples():
            j = json.loads(r.job)
            rows.append({"row_id": "uot__" + r.row_id, "kind": "internal_uot", "level": j["level"], "replicate": j["replicate"],
                         "case": j["case"], "pair_id": j["pair_id"], "job": json.dumps(j), "stored": r.out,
                         "python": ENVS["internal_uot"]})
    for wl in ("splatter_ext", "l0_external_20261216/external", "l6_cellnumber_20261216/external"):
        t = pd.read_csv(a.bench / wl / "WORKLIST.tsv", sep="\t")
        for r in t.itertuples():
            j = json.loads(r.job)
            if j["method"] != "moscot_unbal":
                continue
            m = j["meta"]
            rows.append({"row_id": "moscot_unbal__" + m["unit"], "kind": "moscot_unbal", "level": m["level"],
                         "replicate": m["replicate"], "case": m["case"], "pair_id": m["pair_id"],
                         "job": json.dumps({k: j[k] for k in ("source", "target", "truth")}), "stored": r.out,
                         "python": ENVS["moscot_unbal"]})
    w = pd.DataFrame(rows)
    assert w.row_id.is_unique
    a.root.mkdir(parents=True, exist_ok=True)
    w.to_csv(a.root / "WORKLIST.tsv", sep="\t", index=False)
    print(w.groupby(["kind"]).size().to_string())
    print(w.groupby(["kind", "level"]).size().unstack(0).to_string())


if __name__ == "__main__":
    main()

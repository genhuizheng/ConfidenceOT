"""Worklist of the ConfidenceOT S1 fits (both backbones in one row): every L0-L6 unit, cost C1.

    python build_worklist.py --bench B --root ROOT

Rows: S1 C1 rows of splatter_n5000 (L0-L5; the A4 / A5 ablation rows are not part of the L0-L6 design) and of
l6_cellnumber_20261216/internal (L6), the same jobs as cell_mass_cutoff_20261217's internal_uot rows. Writes
ROOT/WORKLIST.tsv. Light pandas, one thread.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

PY = "/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python"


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
            rows.append({"row_id": "cot__" + r.row_id, "level": j["level"], "replicate": j["replicate"], "case": j["case"],
                         "pair_id": j["pair_id"], "job": json.dumps(j), "stored": r.out, "python": PY})
    w = pd.DataFrame(rows)
    assert w.row_id.is_unique
    a.root.mkdir(parents=True, exist_ok=True)
    w.to_csv(a.root / "WORKLIST.tsv", sep="\t", index=False)
    print(len(w)); print(w.groupby("level").size().to_string())


if __name__ == "__main__":
    main()

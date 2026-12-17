"""External methods + CellOT on L0_matched of the Splatter N = 5,000 paired root (user 2026-12-16).

    python -I build_l0_ext.py --src-root SROOT --root ROOT --envs CODE/ot_depth_benchmark_20261117/tacc/external_envs.json

The benchmark is L0 -> L6, each level adding one factor (user 2026-12-16). The external methods were run on L1-L5
only (splatter_ext, 60 units); this fills L0: 4 cases x replicates 1-3 = 12 units x the 10 methods of external_envs.json.
Rows are built exactly as otdb_tacc.py worklist --dataset splatter_ext at commit 8526258 (same job keys, row ids, unit
names), with level L0_matched in place of L1-L5. Writes ROOT/external/WORKLIST.tsv (9 methods) and
ROOT/cellot/WORKLIST.tsv (CellOT); a different existing worklist is never overwritten.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

LEVEL = "L0_matched"


def safe(x: str) -> str:
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in str(x))


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--src-root", type=Path, required=True)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--envs", type=Path, required=True)
    p.add_argument("--reps", type=int, nargs="+", default=[1, 2, 3])
    a = p.parse_args()
    envs = json.loads(a.envs.read_text())
    external, cellot = [], []
    for rep in a.reps:
        cond = a.src_root / "conditions" / "N5000" / f"rep{rep}" / LEVEL
        if not (cond / "manifest.csv").exists():
            sys.exit(f"no conditions for {LEVEL} rep{rep}: {cond}")
        for r in pd.read_csv(cond / "manifest.csv").itertuples():
            unit = f"{LEVEL}__rep{rep}__{r.pair_id}"
            for method, env in envs["methods"].items():
                job = {"method": method, "python": envs["envs"][env], "source": r.source_h5ad, "target": r.target_h5ad,
                       "truth": str(cond / str(r.pair_id) / "truth" / "population_truth.tsv"),
                       "meta": {"level": LEVEL, "replicate": rep, "pair_id": r.pair_id, "case": r.case, "unit": unit},
                       "extra": envs.get("extra", {}).get(method, [])}
                row = {"dataset": "splatter_ext", "row_id": safe(f"{unit}__{method}"), "stage": method, "cost": "own",
                       "size": 5000 ** 2, "job": json.dumps(job)}
                (cellot if method == "cellot" else external).append(row)
    for name, rows in (("external", external), ("cellot", cellot)):
        t = pd.DataFrame(rows)
        assert not t.row_id.duplicated().any()
        t["out"] = [str(a.root / name / "rows" / x) for x in t.row_id]
        dest = a.root / name / "WORKLIST.tsv"
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists() and not pd.read_csv(dest, sep="\t").row_id.equals(t.row_id):
            sys.exit(f"{dest} exists and differs; not overwritten")
        t.to_csv(dest, sep="\t", index=False)
        print(f"{name}: {len(t)} rows -> {dest}")


if __name__ == "__main__":
    main()

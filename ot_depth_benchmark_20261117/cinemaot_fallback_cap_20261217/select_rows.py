"""CINEMA-OT rows to refit with the fallback iteration cap at POT's default (user 2026-12-17).

    python -I select_rows.py --root ROOT WORKLIST [WORKLIST ...]

Every cinemaot_tutorial / cinemaot_default row of the given worklists is taken when either
  - it has no SUCCESS (the fallback never stopped before the job time limit), or
  - its metrics.tsv says solver_substitution = True (the fallback ran and converged under the old 100,000 cap),
so every row that goes through the fallback is fitted with one cap. Rows where the package's own Sinkhorn returned a
finite plan never reach the fallback and are unchanged by the cap; they are not refitted.
Writes ROOT/WORKLIST.tsv (same job JSON as the original row, out = ROOT/rows/<row_id>) and ROOT/SELECTED.tsv (why).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("worklists", type=Path, nargs="+")
    a = p.parse_args()
    keep, why = [], []
    for wl in a.worklists:
        t = pd.read_csv(wl, sep="\t")
        for r in t[t.stage.isin(["cinemaot_tutorial", "cinemaot_default"])].itertuples(index=False):
            o = Path(r.out)
            if not (o / "SUCCESS").exists():
                reason = "unfinished"
            else:
                m = pd.read_csv(o / "metrics.tsv", sep="\t")
                sub = m.get("solver_substitution")
                if sub is None or not sub.astype(str).str.lower().eq("true").any():
                    continue
                reason = "fallback converged under cap 100000"
            d = r._asdict()
            d["out_before"] = r.out
            d["out"] = str(a.root / "rows" / r.row_id)
            keep.append(d)
            why.append({"worklist": str(wl), "row_id": r.row_id, "method": r.stage, "reason": reason, "out_before": r.out})
    t = pd.DataFrame(keep)
    if t.row_id.duplicated().any():
        sys.exit("duplicate row ids across worklists")
    dest = a.root / "WORKLIST.tsv"
    if dest.exists():
        sys.exit(f"{dest} exists; not overwritten")
    a.root.mkdir(parents=True, exist_ok=True)
    t.drop(columns=["out_before"]).to_csv(dest, sep="\t", index=False)
    w = pd.DataFrame(why)
    w.to_csv(a.root / "SELECTED.tsv", sep="\t", index=False)
    print(w.groupby(["method", "reason"]).size().to_string())
    print(f"{len(t)} rows -> {dest}")


if __name__ == "__main__":
    main()

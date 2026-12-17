"""Environment check of the L0 / L6 v3-grid runs: rows refitted now (venv otdb_otbench, code of this commit) against the
same rows of the 2026-11-04 UOT grid (conda environment, commit adf8ace). Read-only on both roots.

    python compare_check.py --check ROOT/check_uot/splatter --orig /scratch/.../v3_grid_20261104/splatter

Per configuration and side: rejected counts must be equal; rejection cost, F1, asserted and false-asserted mass are
reported as the largest absolute difference. Writes CHECK_vs_20261104.tsv in --check and prints a summary; exit 1 when
any rejected count differs or a configuration is missing on either side.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

COLS = ["rejection_cost", "f1", "asserted_mass", "false_asserted_mass"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", type=Path, required=True)
    ap.add_argument("--orig", type=Path, required=True)
    a = ap.parse_args()
    wl = pd.read_csv(a.check / "WORKLIST.tsv", sep="\t")
    rows, missing = [], 0
    for r in wl.itertuples():
        out = Path(r.out)
        rel = out.relative_to(a.check / "rows")
        for cfg in sorted(p.name for p in out.iterdir() if p.is_dir()) if out.exists() else []:
            new, old = out / cfg / "score.tsv", a.orig / "rows" / rel / cfg / "score.tsv"
            if not (new.exists() and old.exists()):
                missing += 1; rows.append({"unit_id": r.unit_id, "config": cfg, "status": "missing"}); continue
            n, o = pd.read_csv(new, sep="\t"), pd.read_csv(old, sep="\t")
            k = ["method", "side"]
            m = n.merge(o, on=k, suffixes=("_new", "_old"))
            rec = {"unit_id": r.unit_id, "config": cfg, "status": "ok", "sides": len(m),
                   "rejected_diff": int((m.rejected_new != m.rejected_old).sum())}
            for c in COLS:
                d = (m[f"{c}_new"] - m[f"{c}_old"]).abs()
                rec[f"max_abs_{c}"] = float(np.nanmax(d.values)) if d.notna().any() else 0.0
            rows.append(rec)
        if not out.exists():
            missing += 1; rows.append({"unit_id": r.unit_id, "config": "", "status": "row not run"})
    t = pd.DataFrame(rows)
    t.to_csv(a.check / "CHECK_vs_20261104.tsv", sep="\t", index=False)
    ok = t[t.status == "ok"]
    print(f"configurations compared {len(ok)}, missing {missing}; sides with a different rejected count "
          f"{int(ok.rejected_diff.sum())} of {int(ok.sides.sum())}")
    for c in COLS:
        print(f"  max |{c} new - old| = {ok[f'max_abs_{c}'].max():.3g}")
    sys.exit(1 if missing or ok.rejected_diff.sum() else 0)


if __name__ == "__main__":
    main()

"""Worklist of the gate-free fits whose per-cell masses were never stored (user 2026-12-18): every L0-L6 unit.

    python build_worklist.py --bench B --root ROOT

  internal_partial  partial OT, cost C1: S1 rows of splatter_n5000 (L0-L5; A4 / A5 ablations are not in the L0-L6
                    design) and of l6_cellnumber_20261216/internal (L6)
  moscot_bal, moscot_temporal, cinemaot_tutorial, cinemaot_default, wot
                    the authors' preprocessing: splatter_ext (L1-L5), l0_external_20261216/external (L0),
                    l6_cellnumber_20261216/external (L6); CINEMA-OT tutorial rows rerun by cinemaot_fallback_cap_20261217
                    are checked against that rerun (the row Figure 2 uses)
Each row carries the original job (same inputs, same seed) and the stored row directory (for the check).
Writes ROOT/WORKLIST.tsv. Light pandas, one thread.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

OTBENCH = "/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python"
EXT = ("moscot_bal", "moscot_temporal", "cinemaot_tutorial", "cinemaot_default", "wot")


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
            rows.append({"row_id": "partial__" + r.row_id, "kind": "internal_partial", "level": j["level"],
                         "replicate": j["replicate"], "case": j["case"], "pair_id": j["pair_id"], "job": json.dumps(j),
                         "stored": r.out, "python": OTBENCH})
    cap = pd.read_csv(a.bench / "cinemaot_fallback_cap_20261217" / "WORKLIST.tsv", sep="\t")
    cap_out = dict(zip(cap.row_id, cap.out))
    for wl in ("splatter_ext", "l0_external_20261216/external", "l6_cellnumber_20261216/external"):
        t = pd.read_csv(a.bench / wl / "WORKLIST.tsv", sep="\t")
        for r in t.itertuples():
            j = json.loads(r.job)
            if j["method"] not in EXT:
                continue
            m = j["meta"]
            rows.append({"row_id": f"{j['method']}__{m['unit']}", "kind": j["method"], "level": m["level"],
                         "replicate": m["replicate"], "case": m["case"], "pair_id": m["pair_id"],
                         "job": json.dumps({k: j[k] for k in ("source", "target", "truth")}),
                         "stored": cap_out.get(r.row_id, r.out), "stored_is_cap_rerun": r.row_id in cap_out,
                         "python": j["python"]})
    w = pd.DataFrame(rows)
    assert w.row_id.is_unique
    a.root.mkdir(parents=True, exist_ok=True)
    w.to_csv(a.root / "WORKLIST.tsv", sep="\t", index=False)
    print(w.groupby(["kind"]).size().to_string())
    print(w.groupby(["kind", "level"]).size().unstack(0).to_string())
    print("cap reruns", int(w.stored_is_cap_rerun.fillna(False).sum()))


if __name__ == "__main__":
    main()

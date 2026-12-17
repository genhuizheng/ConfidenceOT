"""Fixed-cutoff rejection F1 of the gate-free methods, Splatter N = 5,000, L0-L6 (user rule 2026-12-17).

    python score_cutoff.py --rows DIR --worklist FILE --out DIR

Rule (user, 2026-12-17; benchmark/comparator_rejection.py):
  u_i = clip(1 - (sum_j pi_ij) / a_i, 0, 1) with a_i = 1/n (target side: columns, b_j = 1/m); rejected = u_i > 0.5.
  Positive class = ground-truth unmatched cells; F1 = 2 TP / (2 TP + FP + FN), source and target separately.
  UOT (entropic, C1) and moscot unbalanced: this cutoff (cell_mass_row.py). ConfidenceOT: its own gate (not here).
  Balanced plans (Exact BOT, BOT, moscot balanced / temporal, CINEMA-OT tutorial / default): every cell retained, so
  F1 = 0 wherever a side has unmatched cells. WOT (growth in its transport mass) and CINEMA-OTW (weights not stored):
  not scored. No oracle threshold, no cutoff from the truth, no other cutoff.
Readout: the protocol's effective readout, as for ConfidenceOT's F1 in Figure 2 (when the other side retains no cell,
this side's retained cells count as unmatched); the raw readout is written alongside (f1_raw_*), so the two can be
compared; they differ only in fits where one side retains nothing.
F1 is undefined (NaN) on a side without unmatched cells; FRR = FP / shared cells is reported there.
Writes OUT/CUTOFF_F1_per_fit.tsv, OUT/CUTOFF_CHECKS.tsv.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

CASE = {"Case1_all_shared": "all_shared", "Case2_source_unmatched": "population_lost",
        "Case2_target_unmatched": "population_emerged", "Case3_none_shared": "populations_disjoint"}
NAME = {"internal_uot": "UOT (entropic)", "moscot_unbal": "moscot unbalanced"}
BALANCED = ["Exact BOT", "BOT (entropic)", "moscot balanced", "moscot temporal", "CINEMA-OT tutorial", "CINEMA-OT default"]


def side_f1(rej, pos):
    tp = int((rej & pos).sum()); fp = int((rej & ~pos).sum()); fn = int((~rej & pos).sum())
    npos, nneg = int(pos.sum()), int((~pos).sum())
    f1 = 2 * tp / (2 * tp + fp + fn) if npos else np.nan
    p = tp / (tp + fp) if tp + fp else np.nan
    return {"cells": len(pos), "positives": npos, "rejected": int(rej.sum()), "tp": tp, "fp": fp, "fn": fn,
            "precision": p, "recall": tp / npos if npos else np.nan, "f1": f1, "frr": fp / nneg if nneg else np.nan}


def score_row(c: pd.DataFrame) -> dict:
    out = {}
    s, t = c[c.side == "source"], c[c.side == "target"]
    kept = {"source": int((~s.rejected).sum()), "target": int((~t.rejected).sum())}
    for side, d, other in (("source", s, "target"), ("target", t, "source")):
        rej, pos = d.rejected.to_numpy(bool), d.should_reject.to_numpy(bool)
        raw = side_f1(rej, pos)
        eff = side_f1(np.ones_like(rej) if kept[other] == 0 else rej, pos)
        out |= {f"{k}_{side}": v for k, v in eff.items()}
        out[f"f1_raw_{side}"] = raw["f1"]; out[f"retained_{side}"] = kept[side]
        out[f"mass_mean_{side}"] = float(d["mass"].mean())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", type=Path, required=True)
    ap.add_argument("--worklist", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    wl = pd.read_csv(a.worklist, sep="\t")
    rows, checks = [], []
    for r in wl.itertuples():
        d = a.rows / r.row_id
        case = CASE.get(r.case, r.case)
        base = {"level": r.level, "replicate": r.replicate, "case": case, "pair_id": r.pair_id, "method": NAME[r.kind]}
        if not (d / "SUCCESS").exists() or not (d / "cell_mass.tsv.gz").exists():
            rows.append(base | {"status": "missing"}); continue
        c = pd.read_csv(d / "cell_mass.tsv.gz", sep="\t")
        rows.append(base | {"status": "ok"} | score_row(c))
        if (d / "check.json").exists():
            ck = json.loads((d / "check.json").read_text())
            checks.append(base | {"stored_rows": ck["stored_rows"], "max_abs_diff": ck["max_abs_diff"],
                                  **{f"diff_{k}": v["abs_diff"] for k, v in ck["metrics"].items()}})
    pf = pd.DataFrame(rows)
    # balanced plans: every cell retained by construction -> TP = 0, F1 = 0 where positives exist (user rule)
    ok = pf[pf.status == "ok"]
    units = ok.drop_duplicates(["level", "replicate", "case", "pair_id"])[["level", "replicate", "case", "pair_id",
                                                                            "positives_source", "positives_target",
                                                                            "cells_source", "cells_target"]]
    bal = []
    for m in BALANCED:
        for u in units.itertuples():
            row = {"level": u.level, "replicate": u.replicate, "case": u.case, "pair_id": u.pair_id, "method": m,
                   "status": "balanced: all retained"}
            for side in ("source", "target"):
                npos = getattr(u, f"positives_{side}")
                row |= {f"cells_{side}": getattr(u, f"cells_{side}"), f"positives_{side}": npos, f"rejected_{side}": 0,
                        f"tp_{side}": 0, f"fp_{side}": 0, f"fn_{side}": npos, f"f1_{side}": 0.0 if npos else np.nan,
                        f"f1_raw_{side}": 0.0 if npos else np.nan, f"frr_{side}": 0.0}
            bal.append(row)
    pf = pd.concat([pf, pd.DataFrame(bal)], ignore_index=True)
    a.out.mkdir(parents=True, exist_ok=True)
    pf.round(6).to_csv(a.out / "CUTOFF_F1_per_fit.tsv", sep="\t", index=False)
    pd.DataFrame(checks).to_csv(a.out / "CUTOFF_CHECKS.tsv", sep="\t", index=False)
    print(pf.status.value_counts().to_string())
    if checks:
        print("check: max |new - stored| over rows", pd.DataFrame(checks).max_abs_diff.max())


if __name__ == "__main__":
    main()

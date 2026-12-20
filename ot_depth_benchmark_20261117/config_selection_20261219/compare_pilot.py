"""Local pilot check (PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md, Step 1):
  1. every pilot fit finished (DONE, no ERROR / FAILED), per configuration;
  2. C1 / base equal job 1249708 (wfull_min_rerun.py on TACC) on the same units: gate statistics and decision, anchors,
     rejection cost, per-cell M4-E / M4-R gates, every unified value (F1, CMR, counts);
  3. time per fit (embedding, gate, total).

    python compare_pilot.py --pilot PILOT_RUN --ref REF_ROWS --out OUT_DIR
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

C1 = "ranknm256-midrank|none|scale|cos|pca50"
BASE = "ranknm256-production|none|noscale|cos|pca30"


def status(pilot: Path) -> pd.DataFrame:
    w = pd.read_csv(pilot / "WORKLIST.tsv", sep="\t")
    rows = []
    for r in w.itertuples():
        o = pilot / "rows" / Path(r.out).parent.name / Path(r.out).name
        st = "DONE" if (o / "DONE").exists() else "ERROR" if (o / "ERROR").exists() else "FAILED" if (o / "FAILED").exists() else "missing"
        sec = json.loads((o / "DONE").read_text()) if st == "DONE" else {}
        rows.append({"level": r.level, "case": r.biological_case, "config_id": r.config_id, "status": st, **sec,
                     "error": (o / "ERROR").read_text().strip().splitlines()[-1] if st == "ERROR" else ""})
    return pd.DataFrame(rows)


def compare(new: Path, ref: Path) -> dict:
    a, b = json.loads((new / "record.json").read_text()), json.loads((ref / "record.json").read_text())
    d = {"open_new": a["open"], "open_ref": b["open"], "anchors_new": a["anchors"], "anchors_ref": b["anchors"],
         "E_sha_equal": a["E_X_sha"] == b["E_X_sha"] and a["E_Y_sha"] == b["E_Y_sha"]}
    for side in ("gate_forward", "gate_swapped"):
        for k in ("obs", "ref", "dis"):
            d[f"maxdiff_{side}_{k}"] = abs(float(a[side][k]) - float(b[side][k]))
    ca, cb = (pd.read_csv(x / "cell_confidence.csv.gz") for x in (new, ref))
    m = ca.merge(cb, on=["method", "side", "observation_id"], suffixes=("_n", "_r"), validate="one_to_one")
    assert len(m) == len(ca) == len(cb)
    d["cells_gate_differ"] = int((m.rejected_n != m.rejected_r).sum())
    d["maxdiff_rejection_cost"] = float((m.rejection_cost_n - m.rejection_cost_r).abs().max())
    d["maxdiff_decision_cost"] = float((m.decision_cost_n - m.decision_cost_r).abs().max())
    ua, ub = (pd.read_csv(x / "unified_per_fit.tsv", sep="\t") for x in (new, ref))
    key = ["method", "metric", "side"]
    u = ua.merge(ub, on=key, suffixes=("_n", "_r"), validate="one_to_one")
    num = [c for c in ("value", "f1", "f1_native", "cmr", "tp", "fp", "fn", "rejected") if f"{c}_n" in u]
    d["maxdiff_unified"] = float(np.nanmax([(u[f"{c}_n"] - u[f"{c}_r"]).abs().max() for c in num]))
    d["unified_nan_pattern_equal"] = bool(all((u[f"{c}_n"].isna() == u[f"{c}_r"].isna()).all() for c in num))
    return d


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", type=Path, required=True)
    p.add_argument("--ref", type=Path, required=True, help="out_wfull_min_v1/rows of job 1249708")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    s = status(a.pilot)
    s.to_csv(a.out / "PILOT_status.tsv", sep="\t", index=False)
    print(s.status.value_counts().to_string())
    if "total" in s:
        print("seconds per fit (total):", s.total.describe().round(1).to_dict())
    rows = []
    for unit in sorted((a.pilot / "rows").iterdir()):
        for cid in (C1, BASE):
            n, r = unit / cid.replace("|", "__"), a.ref / unit.name / cid.replace("|", "__")
            if (n / "DONE").exists() and (r / "DONE").exists():
                rows.append({"unit": unit.name, "config_id": cid, **compare(n, r)})
    c = pd.DataFrame(rows)
    c.to_csv(a.out / "PILOT_vs_1249708.tsv", sep="\t", index=False)
    print(c.T.to_string())


if __name__ == "__main__":
    main()

"""Collect the frozen W_full + min L0-L6 rerun (job 1249708, out_wfull_min_v1). Read-only.

    python wfull_min_collect.py [--res DIR]

Reads each fit's unified_per_fit.tsv / unified_groups.tsv (unified_metrics.py, ConfidenceOT effective F1 primary,
native-gate F1 diagnostic, CMR on the retained x retained block) and record.json (gate decision). Writes to RES:
  WFULLMIN_per_fit.tsv      every row (M4-E and M4-R, both sides, CMR), with gate state
  WFULLMIN_groups.tsv       per-group CMR contributions
  WFULLMIN_summary.tsv      primary readouts (M4-E), mean / s.d. over the 3 replicates per level x case x config
  WFULLMIN_missing.tsv      worklist rows without a DONE marker (FAILED / ERROR / absent), never dropped silently
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CFG = {"ranknm256-midrank|none|scale|cos|pca50": "C1", "ranknm256-production|none|noscale|cos|pca30": "base"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", type=Path,
                    default=HERE.parents[1] / "results/ot_depth_benchmark_20261117/gate_diagnosis_20261218")
    a = ap.parse_args()
    out = a.res / "out_wfull_min_v1"
    wl = pd.read_csv(out / "WORKLIST.tsv", sep="\t")
    rows, groups, missing = [], [], []
    for w in wl.itertuples():
        d = a.res / "out_wfull_min_v1" / Path(w.out).relative_to(Path(w.out).parents[2])
        if not (d / "DONE").exists() or not (d / "unified_per_fit.tsv").exists():
            st = "FAILED" if (d / "FAILED").exists() else "ERROR" if (d / "ERROR").exists() else "absent"
            missing.append({"level": w.level, "replicate": w.replicate, "case": w.case, "config_id": w.config_id, "status": st})
            continue
        rec = json.loads((d / "record.json").read_text())
        extra = {"cfg": CFG[w.config_id], "gate_open": rec["open"], "ref_min": rec["ref_min"], "dis_min": rec["dis_min"],
                 "obs": rec["gate_forward"]["obs"], "anchors": rec["anchors"]}
        rows.append(pd.read_csv(d / "unified_per_fit.tsv", sep="\t").assign(**extra))
        groups.append(pd.read_csv(d / "unified_groups.tsv", sep="\t").assign(cfg=CFG[w.config_id]))
    per = pd.concat(rows, ignore_index=True)
    per.to_csv(a.res / "WFULLMIN_per_fit.tsv", sep="\t", index=False)
    pd.concat(groups, ignore_index=True).to_csv(a.res / "WFULLMIN_groups.tsv", sep="\t", index=False)
    pd.DataFrame(missing, columns=["level", "replicate", "case", "config_id", "status"]).to_csv(
        a.res / "WFULLMIN_missing.tsv", sep="\t", index=False)
    p = per[(per.method == "M4-E") & per.primary.astype(bool)]
    summ = (p.groupby(["metric", "side", "level", "case", "cfg"], sort=False)
             .agg(mean=("value", "mean"), sd=("value", "std"), n_values=("value", "count"), n_fits=("value", "size"),
                  native_f1_mean=("f1_native", "mean"), gate_open=("gate_open", "sum")).reset_index())
    summ.to_csv(a.res / "WFULLMIN_summary.tsv", sep="\t", index=False)
    print(len(per), "rows from", len(rows), "fits;", len(missing), "missing")


if __name__ == "__main__":
    main()

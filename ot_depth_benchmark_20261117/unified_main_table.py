"""Main L0-L6 result table on the two primary metrics only (user 2026-12-18). Read-only.

    python unified_main_table.py [--res DIR]

Rows: the Figure 2 methods (unified_metrics_20261218/UNIFIED_per_fit.tsv; ConfidenceOT S1 kept for reference) and the
frozen ConfidenceOT-UOT configuration W_full + swap-symmetric min MNN gate (job 1249708, M4-E, C1 and base;
gate_diagnosis_20261218/WFULLMIN_per_fit.tsv). Primary readouts only: Case 1 CMR; Case 2 lost source F1 + CMR;
Case 2 emerged target F1 + CMR; Case 3 source and target F1 (ConfidenceOT: effective F1). Per replicate first, then
mean / s.d. over the 3 replicates per level; excluded / not-converged fits stay NaN (counted in n_fits, not n_values).
Writes RES/unified_metrics_20261218/MAIN_per_fit.tsv and MAIN_table.tsv.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
LV12 = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance",
        "L6_cells0p75_source", "L6_cells0p5_source", "L6_cells0p25_source",
        "L6_cells0p75_target", "L6_cells0p5_target", "L6_cells0p25_target"]
READ = [("CMR", "all_shared", "coupling"), ("F1", "population_lost", "source"), ("CMR", "population_lost", "coupling"),
        ("F1", "population_emerged", "target"), ("CMR", "population_emerged", "coupling"),
        ("F1", "populations_disjoint", "source"), ("F1", "populations_disjoint", "target")]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", type=Path, default=HERE.parent / "results/ot_depth_benchmark_20261117")
    a = ap.parse_args()
    u = pd.read_csv(a.res / "unified_metrics_20261218" / "UNIFIED_per_fit.tsv", sep="\t", low_memory=False)
    u = u[u.primary.fillna(False).astype(bool)]
    u["method"] = u.method.replace({"ConfidenceOT-UOT": "ConfidenceOT-UOT (S1, C1; reference)",
                                    "ConfidenceOT-BOT": "ConfidenceOT-BOT (S1, C1; reference)"})
    w = pd.read_csv(a.res / "gate_diagnosis_20261218" / "WFULLMIN_per_fit.tsv", sep="\t")
    w = w[(w.method == "M4-E") & w.primary.astype(bool)].copy()
    w["method"] = "ConfidenceOT-UOT W_full + min (" + w.cfg + ")"
    cols = ["metric", "level", "case", "replicate", "method", "side", "value", "status", "tp", "fp", "fn",
            "cmr_numerator", "cmr_denominator", "f1_native"]
    per = pd.concat([w.reindex(columns=cols), u.reindex(columns=cols)], ignore_index=True)
    per = per[per.level.isin(LV12)]
    per.to_csv(a.res / "unified_metrics_20261218" / "MAIN_per_fit.tsv", sep="\t", index=False)
    rows = []
    for (metric, case, side), d in ((k, per[(per.metric == k[0]) & (per.case == k[1]) & (per.side == k[2])]) for k in READ):
        g = d.groupby(["method", "level"]).value.agg(["mean", "std", "count", "size"]).reset_index()
        g.insert(0, "readout", f"{metric} | {case} | {side}")
        rows.append(g)
    t = pd.concat(rows, ignore_index=True).rename(columns={"std": "sd", "count": "n_values", "size": "n_fits"})
    t["level"] = pd.Categorical(t.level, LV12, ordered=True)
    t.sort_values(["readout", "method", "level"]).to_csv(a.res / "unified_metrics_20261218" / "MAIN_table.tsv",
                                                          sep="\t", index=False)
    print(len(per), "per-fit rows;", len(t), "table rows")


if __name__ == "__main__":
    main()

"""Read-only review summary (2026-11-30) of alternative explanations for application rejection patterns, from the
existing score tables only (no OT is run, no table is modified).

Inputs (all existing):
  results/app_search_20261117/tacc_ot_20261123/<ds>/{depth,gates}.tsv        (kang sciplex2 schiebinger celegans pancreas)
  results/app_search_20261117/tacc_ot_20261123/sz_20261130/<ds>/ot_20261123/score/{depth,gates}.tsv  (splintr zebrafish)
  results/larry_20261112/score_tacc_20261113/gates.tsv (no depth table there)
  results/app_search_20261117/tacc_ot_20261123/sciplex2/dose.tsv
Calibration flags for sciPlex2 are copied from tacc_ot_20261123/RESULTS_SUMMARY.md (best preprocessing).

Writes research_20261130_ot_validation/derived/:
  depth_auroc_summary.tsv     M4-E depth AUROC (rejected deeper) per dataset x config x side
  type_size_vs_rejection.tsv  per unit x side: Spearman over cell types (>= 20 cells) of rejected share vs log cell count
  sciplex2_rejection_vs_target_n.tsv  per drug: Spearman of source rejection with dose and with target cell count,
                              and source rejection in flagged vs unflagged units

Run: D:/miniconda/python.exe -I research_20261130_ot_validation/confounder_summary.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(r"D:\Xia_lab\CellOT")
T = ROOT / "results/app_search_20261117/tacc_ot_20261123"
OUT = ROOT / "research_20261130_ot_validation/derived"
DS = {d: T / d for d in ("kang", "sciplex2", "schiebinger", "celegans", "pancreas")}
DS.update({d: T / "sz_20261130" / d / "ot_20261123/score" for d in ("splintr", "zebrafish")})
FLAGGED_SCIPLEX = {("BMS", 0.5), ("BMS", 1.0), ("BMS", 100.0), ("Dex", 1.0), ("Dex", 100.0), ("Nutlin", 0.1),
                   ("Nutlin", 0.5), ("Nutlin", 50.0), ("Nutlin", 100.0), ("SAHA", 0.1)}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for ds, d in DS.items():
        dp = pd.read_csv(d / "depth.tsv", sep="\t")
        dp = dp[dp.method == "M4-E"]
        for (cfg, side), g in dp.groupby(["config", "side"]):
            a = g.depth_auroc_rejected_deeper.dropna()
            w = g[g.rejected >= 20].depth_auroc_rejected_deeper.dropna()
            rows.append({"dataset": ds, "config": cfg, "side": side, "units": len(g), "units_ge20_rejected": len(w),
                         "median_auroc": a.median(), "min_auroc": a.min(), "max_auroc": a.max(),
                         "units_auroc_lt_0.4": int((w < 0.4).sum()), "units_auroc_gt_0.6": int((w > 0.6).sum()),
                         "median_rejected_share": (g.rejected / g.cells).median()})
    dep = pd.DataFrame(rows)
    dep.to_csv(OUT / "depth_auroc_summary.tsv", sep="\t", index=False)
    print(dep.round(3).to_string())

    rows = []
    for ds, d in DS.items():
        ga = pd.read_csv(d / "gates.tsv", sep="\t")
        ga = ga[(ga.method == "M4-E") & (ga.label.astype(str) != "ALL") & ga.label.notna() & (ga.cells >= 20)]
        for (u, cfg, side), g in ga.groupby(["unit_id", "config", "side"]):
            if len(g) < 5:
                continue
            r = spearmanr(np.log(g.cells), g.rejected_share)[0]
            rows.append({"dataset": ds, "unit_id": u, "config": cfg, "side": side, "types": len(g), "spearman_logsize_vs_rejected": r})
    ts = pd.DataFrame(rows)
    ts.to_csv(OUT / "type_size_vs_rejection.tsv", sep="\t", index=False)
    print(ts.groupby(["dataset", "config", "side"]).spearman_logsize_vs_rejected.agg(["size", "median", "min", "max"]).round(2).to_string())

    dz = pd.read_csv(DS["sciplex2"] / "dose.tsv", sep="\t")
    dz = dz[(dz.method == "M4-E")]
    rows = []
    for (cfg, drug), g in dz.groupby(["config", "drug"]):
        flag = np.array([(drug, float(x)) in FLAGGED_SCIPLEX for x in g.dose]) if cfg == "l5best" else np.zeros(len(g), bool)
        rows.append({"config": cfg, "drug": drug, "doses": len(g),
                     "spearman_source_rej_vs_dose": spearmanr(g.dose, g.source_rejected)[0],
                     "spearman_source_rej_vs_target_cells": spearmanr(g.target_cells, g.source_rejected)[0],
                     "spearman_target_cells_vs_dose": spearmanr(g.dose, g.target_cells)[0],
                     "max_source_rej": g.source_rejected.max(), "source_rej_at_top_dose": g.sort_values("dose").source_rejected.iloc[-1],
                     "target_cells_at_top_dose": g.sort_values("dose").target_cells.iloc[-1],
                     "flagged_units_l5best": int(flag.sum()),
                     "median_source_rej_flagged": float(np.median(g.source_rejected[flag])) if flag.any() else np.nan,
                     "median_source_rej_unflagged": float(np.median(g.source_rejected[~flag])) if (~flag).any() else np.nan})
    sc = pd.DataFrame(rows)
    sc.to_csv(OUT / "sciplex2_rejection_vs_target_n.tsv", sep="\t", index=False)
    print(sc.round(3).to_string())


if __name__ == "__main__":
    main()

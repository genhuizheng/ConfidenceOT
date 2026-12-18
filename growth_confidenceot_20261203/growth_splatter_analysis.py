"""Summarise growth_splatter.py (baseline refit vs B with g0 = 1) per replicate. Read-only, local.

    python growth_splatter_analysis.py --rows RESULTS/out_growth/rows --out RESULTS

Writes growth_scores.tsv (every unit x arm, all readouts), growth_delta.tsv (B minus baseline per unit),
growth_checks.tsv (baseline == grid gates, cost reproduction, learned g per source group).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

LEV = {"L4_batch_perturb": "L4", "L5_batch_perturb_imbalance": "L5"}
CFG = {"ranknm256-midrank|none|scale|cos|pca50": "C1", "ranknm256-production|none|noscale|cos|pca30": "base"}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--rows", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    S, K = [], []
    for f in sorted(a.rows.glob("*/*/score.tsv")):
        d = pd.read_csv(f, sep="\t")
        d["level"] = d.level.map(LEV); d["config"] = d.config_id.map(CFG); d["bc"] = d.bc.str.replace("population_", "")
        S.append(d.drop(columns="config_id"))
        r = json.loads((f.parent / "record.json").read_text())
        k = {"level": LEV[r["level"]], "rep": r["replicate"], "bc": r["bc"].replace("population_", ""), "config": CFG[r["config_id"]],
             "baseline_reproduces_grid": r["baseline_reproduces_grid"], "cost_median_rel_err": r["cost_median_rel_err"],
             "cost_max_rel_err": r["cost_max_rel_err"], "mnn_weight": r["mnn_weight"], "seconds": r["seconds"]}
        for g, v in r["B_g_by_source_group"][-1].items():
            k[f"B_final_g_{g}"] = v
        k["B_g_q01_q50_q99"] = "/".join(f"{x:.3f}" for x in (r["B_g_quantiles"][-1][0], r["B_g_quantiles"][-1][2], r["B_g_quantiles"][-1][4]))
        K.append(k)
    D = pd.concat(S, ignore_index=True).rename(columns={"replicate": "rep"})
    D.to_csv(a.out / "growth_scores.tsv", sep="\t", index=False)
    keys = ["level", "rep", "bc", "config"]
    num = [c for c in D.columns if c not in keys + ["arm"] and pd.api.types.is_numeric_dtype(D[c])]
    b = D[D.arm == "baseline"].set_index(keys)[num]; g = D[D.arm == "B_g0uniform"].set_index(keys)[num]
    (g - b).reset_index().to_csv(a.out / "growth_delta.tsv", sep="\t", index=False)
    pd.DataFrame(K).sort_values(keys).to_csv(a.out / "growth_checks.tsv", sep="\t", index=False)
    print(len(D), "score rows;", len(K), "units")


if __name__ == "__main__":
    main()

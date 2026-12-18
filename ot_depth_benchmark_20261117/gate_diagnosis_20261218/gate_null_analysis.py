"""Read-only summary of gate_null.py (job 1248647). Truth (shared vs Case 3) is used ONLY to evaluate separation after
the fact; no threshold is chosen. python gate_null_analysis.py RES  ->  RES/gate_null_stats.tsv"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

LV = {"L5_batch_perturb_imbalance": "L5", "L6_cells0p25_source": "S25", "L6_cells0p25_target": "T25"}
CFG = {"ranknm256-midrank__none__scale__cos__pca50": "C1", "ranknm256-production__none__noscale__cos__pca30": "base"}
TS = ("1.0", "1.5", "2.0", "3.0", "4.0")


def auroc(pos, neg):
    pos, neg = np.asarray(pos), np.asarray(neg)
    return float(np.mean([(p > n) + 0.5 * (p == n) for p in pos for n in neg]))


def main(res: Path) -> None:
    rows = []
    for f in sorted((res / "out_gate_null" / "rows").glob("*/*/record.json")):
        r = json.loads(f.read_text())
        assert all(r["frozen_checks"].values())
        lv, rep, bc = f.parent.parent.name.split("__")
        base = {"cfg": CFG[f.parent.name], "lv": LV[lv], "rep": int(rep[3:]), "case": r["case"], "nS": r["n_source"], "nT": r["n_target"]}
        for t in TS:
            row = base | {"t": float(t), "full_obs": r["full"][f"t{t}"]["min"]}
            for side in ("source", "target"):
                m = r[f"matched_{side}"]
                O = np.array([d["obs"][f"t{t}"]["min"] for d in m["draws"]]); N = np.array([d["null"][f"t{t}"]["min"] for d in m["draws"]])
                row |= {f"{side}_a": m["a"], f"{side}_b": m["b"], f"{side}_O": O.mean(), f"{side}_N": N.mean(),
                        f"{side}_N_sd": N.std(), f"{side}_O_sd": O.std(), f"{side}_rho": O.mean() / N.mean() if N.mean() > 0 else np.nan}
            rows.append(row)
    d = pd.DataFrame(rows); d["shared"] = ~d.case.str.startswith("Case3")
    d.to_csv(res / "gate_null_stats.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
    t1 = d[d.t == 1.0]
    print(t1.groupby(["cfg", "lv", "case"])[["source_a", "source_b", "source_O", "source_N", "source_N_sd", "source_rho",
                                             "target_a", "target_b", "target_O", "target_N", "target_rho"]].mean().round(3).to_string())
    # separation (evaluation only): AUROC shared > Case 3, pooled over levels, per cfg x t x statistic; and per level overlap
    out = []
    for (cfg, t), g in d.groupby(["cfg", "t"]):
        for stat in ("full_obs", "source_rho", "target_rho", "source_O", "target_O"):
            x = g.dropna(subset=[stat])
            r_ = {"cfg": cfg, "t": t, "stat": stat, "auroc_pooled": auroc(x[x.shared][stat], x[~x.shared][stat])}
            for lv, h in x.groupby("lv"):
                r_[f"{lv}_min_shared"] = h[h.shared][stat].min(); r_[f"{lv}_max_case3"] = h[~h.shared][stat].max()
            r_["pooled_min_shared"] = x[x.shared][stat].min(); r_["pooled_max_case3"] = x[~x.shared][stat].max()
            out.append(r_)
    print(pd.DataFrame(out).round(3).to_string())


if __name__ == "__main__":
    main(Path(sys.argv[1]))

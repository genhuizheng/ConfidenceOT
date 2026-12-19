"""Gate-diagnosis fits re-scored with the unified metrics (ot_depth_benchmark_20261117/unified_metrics.py). Read-only.

    python unified_rescore.py [--res DIR]

Fits: out_repfit (prod_grid, W_full, B2_mass, A_full; L5 / S25 / T25 x 4 cases x 3 replicates x C1 / base) and the six
forced-ON W_full fits of out_gatesym (units where the swap-symmetric min gate opens but the source-only gate stays shut).
Rejection: M4-E effective labels (either side retains nothing -> both sides rejected; else the native gates);
the native-gate F1 is a diagnostic column. CMR: retained x retained block
(group_mass_m4e_block.tsv) with A_g = n_g / n, B_g = m_g / m.
Writes RES/unified_gate_per_fit.tsv, RES/unified_gate_groups.tsv, RES/unified_gate_vs_effective.tsv.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import unified_metrics as um  # noqa: E402

CFG = {"ranknm256-midrank__none__scale__cos__pca50": "C1", "ranknm256-production__none__noscale__cos__pca30": "base"}
LV = {"L5_batch_perturb_imbalance": "L5", "L6_cells0p25_source": "S25", "L6_cells0p25_target": "T25",
      "L0_matched": "L0"}


def score_dir(d: Path, truth: pd.DataFrame, case: str, key: dict):
    c = pd.read_csv(d / "cell_confidence.csv.gz")
    c = c[c.method == "M4-E"].merge(truth[["side", "observation_id", "group", "should_reject"]],
                                    on=["side", "observation_id"], how="left", validate="one_to_one")
    assert c.group.notna().all()
    s, t = c[c.side == "source"], c[c.side == "target"]
    M = pd.read_csv(d / "group_mass_m4e_block.tsv", sep="\t", index_col=0)
    return um.evaluate(case, s, t, M, key, gated=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", type=Path,
                    default=HERE.parents[1] / "results/ot_depth_benchmark_20261117/gate_diagnosis_20261218")
    a = ap.parse_args()
    R = a.res
    rows, groups = [], []
    for unit in sorted((R / "out_repfit" / "rows").iterdir()):
        level, rep, bc = unit.name.split("__")
        truth = pd.read_csv(R / "out_repfit" / "truth" / f"{unit.name}.tsv", sep="\t")
        for cdir in sorted(unit.iterdir()):
            for arm in sorted(p for p in cdir.iterdir() if (p / "DONE").exists() or (p / "cell_confidence.csv.gz").exists()):
                key = {"lv": LV.get(level, level), "rep": int(rep[3:]), "case": um.case_key(bc), "cfg": CFG[cdir.name],
                       "arm": {"prod_grid": "prod", "B2_mass": "B2"}.get(arm.name, arm.name), "source_dir": "out_repfit"}
                rr, gg = score_dir(arm, truth, bc, key); rows += rr; groups.append(gg)
    for d in sorted((R / "out_gatesym" / "rows").glob("*/*/W_full_on")):
        level, rep, bc = d.parents[1].name.split("__")
        truth = pd.read_csv(d / "truth.tsv", sep="\t")
        key = {"lv": LV.get(level, level), "rep": int(rep[3:]), "case": um.case_key(bc), "cfg": CFG[d.parent.name],
               "arm": "W_full_forced_on", "source_dir": "out_gatesym"}
        rr, gg = score_dir(d, truth, bc, key); rows += rr; groups.append(gg)
    per = pd.DataFrame(rows)
    per.to_csv(R / "unified_gate_per_fit.tsv", sep="\t", index=False)
    pd.concat(groups, ignore_index=True).to_csv(R / "unified_gate_groups.tsv", sep="\t", index=False)

    # native vs the effective readout used in repfit_units / gatesym_forced_on (f1_eff, rec_*_eff)
    old = pd.concat([pd.read_csv(R / "repfit_units.tsv", sep="\t"),
                     pd.read_csv(R / "gatesym_forced_on.tsv", sep="\t").assign(arm="W_full_forced_on")], ignore_index=True)
    old["case"] = old.case.map(lambda x: um.case_key(x) if x in um.CASE else
                               {"Case2_lost": "population_lost", "Case2_emerged": "population_emerged",
                                "Case1": "all_shared", "Case3": "populations_disjoint"}.get(x, x))
    f = per[per.primary.astype(bool)].pivot_table(index=["lv", "rep", "case", "cfg", "arm"], columns=["metric", "side"],
                                                  values="value", aggfunc="first")
    f.columns = [f"{m}_{s}" for m, s in f.columns]
    f = f.reset_index()
    m = f.merge(old, on=["lv", "rep", "case", "cfg", "arm"], how="left", suffixes=("", "_old"))
    m.to_csv(R / "unified_gate_vs_effective.tsv", sep="\t", index=False)
    print(len(per), "rows;", per.arm.value_counts().to_dict())


if __name__ == "__main__":
    main()

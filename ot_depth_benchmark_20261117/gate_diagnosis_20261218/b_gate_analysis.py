"""Local summary of b_gate.py (job 1249442): production vs weighted-B gate decisions on L0-L6, and their consistency under a
source / target swap. Read-only on downloaded records. No truth: the gate decision is label-free; the case name is only a
grouping column.

    python b_gate_analysis.py RES      (RES/out_bgate/rows/<level>__rep<r>__<bc>/<cfg>/record.json)

Writes RES/bgate_units.tsv and RES/bgate_summary.tsv (per level x case x config: open counts for prod, prod swapped, B,
B swapped, and how many units change decision under the swap).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

LV = {"L0_matched": "L0", "L1_depth": "L1", "L2_depth_dropout": "L2", "L3_batch": "L3", "L4_batch_perturb": "L4",
      "L5_batch_perturb_imbalance": "L5"} | {f"L6_cells{f}_{s}": f"{s[0].upper()}{ {'0p75': '75', '0p5': '50', '0p25': '25'}[f]}" for s in ("source", "target")
                                              for f in ("0p75", "0p5", "0p25")}
CFG = {"ranknm256-midrank__none__scale__cos__pca50": "C1", "ranknm256-production__none__noscale__cos__pca30": "base"}


def main(res: Path) -> None:
    rows = []
    for f in sorted((res / "out_bgate" / "rows").glob("*/*/record.json")):
        r = json.loads(f.read_text())
        level, rep, bc = f.parent.parent.name.split("__")
        d = {"lv": LV[level], "rep": int(rep[3:]), "case": bc, "cfg": CFG[f.parent.name], "n_s": r["n_source"], "n_t": r["n_target"]}
        for arm in ("prod", "prod_sw", "B", "B_sw"):
            for k in ("w", "obs", "ref", "dis", "score", "anchors"):
                d[f"{arm}_{k}"] = r[arm][k]
        d["B_eq_prod_equal_sizes"] = r.get("B_equals_prod_when_equal_sizes")
        rows.append(d)
    u = pd.DataFrame(rows)
    lv_order = list(LV.values())
    u["lv"] = pd.Categorical(u.lv, lv_order, ordered=True)
    u = u.sort_values(["lv", "case", "cfg", "rep"])
    u.to_csv(res / "bgate_units.tsv", sep="\t", index=False)
    for a in ("prod", "prod_sw", "B", "B_sw"):
        u[f"{a}_open"] = (u[f"{a}_w"] > 0).astype(int)
    u["prod_swap_flip"] = (u.prod_open != u.prod_sw_open).astype(int)
    u["B_swap_flip"] = (u.B_open != u.B_sw_open).astype(int)
    u["B_vs_prod_flip"] = (u.B_open != u.prod_open).astype(int)
    s = u.groupby(["lv", "case", "cfg"], observed=True)[
        ["prod_open", "prod_sw_open", "B_open", "B_sw_open", "prod_swap_flip", "B_swap_flip", "B_vs_prod_flip"]].sum().reset_index()
    s["n"] = u.groupby(["lv", "case", "cfg"], observed=True).size().to_numpy()
    s.to_csv(res / "bgate_summary.tsv", sep="\t", index=False)
    print("units", len(u), "| equal-size units where B != prod:",
          int((u.B_eq_prod_equal_sizes == False).sum()), "of", int(u.B_eq_prod_equal_sizes.notna().sum()))  # noqa: E712
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        print(s.to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))

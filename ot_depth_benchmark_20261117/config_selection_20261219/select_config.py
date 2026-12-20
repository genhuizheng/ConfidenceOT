"""Selection rule of PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md, Step 1 (fixed 2026-12-19, 83e441a, before any
selection result). Reads the collected unified rows and writes SELECTION_per_config.tsv and SELECTED_CONFIG.json.

    python select_config.py --unified UNIFIED_per_fit.tsv --status STATUS.tsv --out OUT

M4-E, effective readout. Levels: L0-L5 + L6 S75 / S50 / S25 / T75 / T50 / T25, never pooled. Replicate SD = pandas std
(ddof 1) of the per-replicate means, as summarize_local.py.
  R (min): Case 1 FRR = mean of source and target FRR, mean over the 12 levels.
  P (max): Case 2 F1, source-lost source side and target-emerged target side, mean of the 24 values.
  Q (max): Case 3 F1, disjoint source and target sides, mean of the 24 values.
  1. Pareto front on (R, P, Q) over the eligible configurations.
  2. P >= P* - sd(P*) within the front (P* = highest P on the front).
  3. R <= R* + sd(R*) (R* = lowest R in the set), then Q >= Q* - sd(Q*) (Q* = highest Q left).
  4. Highest worst-level Case 2 (min of the 24 replicate-mean values); ties: lowest worst-level Case 1 FRR (max over 12),
     then highest worst-level Case 3 (min over 24).
  5. Ties: smallest sd(P_r), then sd(R_r), then sd(Q_r).
Not used: CMR, M4-R. Eligible: every one of the 144 fits DONE (after one rerun of crashes).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

LEVELS = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"] + \
         [f"L6_cells{f}_{s}" for s in ("source", "target") for f in ("0p75", "0p5", "0p25")]


def values(u: pd.DataFrame) -> pd.DataFrame:
    """One row per configuration x replicate x level x quantity: R (Case 1 FRR, mean of sides), P (Case 2 F1, 2 values),
    Q (Case 3 F1, 2 values)."""
    f = u[(u.method == "M4-E") & (u.metric == "F1")]
    c1 = f[f.case == "all_shared"].groupby(["config_id", "replicate", "level"]).frr.agg(["mean", "size"])
    assert (c1["size"] == 2).all()
    R = c1["mean"].rename("value").reset_index().assign(q="R", item="case1")
    c2 = f[((f.case == "population_lost") & (f.side == "source")) | ((f.case == "population_emerged") & (f.side == "target"))]
    P = c2[["config_id", "replicate", "level", "value"]].assign(q="P", item=c2.case + ":" + c2.side)
    c3 = f[f.case == "populations_disjoint"]
    Q = c3[["config_id", "replicate", "level", "value"]].assign(q="Q", item="disjoint:" + c3.side)
    v = pd.concat([R, P, Q], ignore_index=True)
    assert v.value.notna().all(), "undefined F1 / FRR in a selection value"
    return v


def pareto_front(x: pd.DataFrame) -> pd.Series:
    """Non-dominated on (R min, P max, Q max)."""
    a = np.c_[-x.R.to_numpy(), x.P.to_numpy(), x.Q.to_numpy()]
    dom = np.zeros(len(a), bool)
    for i in range(len(a)):
        better_eq = (a >= a[i]).all(axis=1)
        strictly = (a > a[i]).any(axis=1)
        dom[i] = bool((better_eq & strictly).any())
    return pd.Series(~dom, index=x.index)


def select(v: pd.DataFrame, eligible: set[str]) -> tuple[pd.DataFrame, str]:
    per_rep = v.groupby(["config_id", "q", "replicate"]).value.mean().unstack("q")
    s = per_rep.groupby("config_id").agg(["mean", "std"])
    s.columns = [f"{q}" if st == "mean" else f"sd_{q}" for q, st in s.columns]
    cell = v.groupby(["config_id", "q", "level", "item"]).value.mean()      # replicate means
    s["worst_P"] = cell.xs("P", level="q").groupby("config_id").min()
    s["worst_R"] = cell.xs("R", level="q").groupby("config_id").max()
    s["worst_Q"] = cell.xs("Q", level="q").groupby("config_id").min()
    s["n_values"] = v.groupby("config_id").size()
    s["eligible"] = s.index.isin(eligible)
    s["dropped_at"] = np.where(s.eligible, "", "not eligible (failed fits)")
    e = s[s.eligible].copy()
    e["front"] = pareto_front(e)
    s["front"] = e.front.reindex(s.index).fillna(False).astype(bool)
    s.loc[s.eligible & ~s.front, "dropped_at"] = "1 Pareto"
    cand = e[e.front]
    top = cand.P.idxmax()
    cand = cand[cand.P >= cand.at[top, "P"] - cand.at[top, "sd_P"]]
    s.loc[s.front & ~s.index.isin(cand.index), "dropped_at"] = "2 Case 2 within 1 SD"
    best = cand.R.idxmin()
    keep = cand[cand.R <= cand.at[best, "R"] + cand.at[best, "sd_R"]]
    s.loc[cand.index.difference(keep.index), "dropped_at"] = "3a Case 1 FRR within 1 SD"
    cand = keep
    best = cand.Q.idxmax()
    keep = cand[cand.Q >= cand.at[best, "Q"] - cand.at[best, "sd_Q"]]
    s.loc[cand.index.difference(keep.index), "dropped_at"] = "3b Case 3 F1 within 1 SD"
    cand = keep
    order = cand.assign(nP=-cand.worst_P, nQ=-cand.worst_Q).sort_values(
        ["nP", "worst_R", "nQ", "sd_P", "sd_R", "sd_Q"], kind="stable")
    chosen = order.index[0]
    s.loc[order.index[1:], "dropped_at"] = "4-5 worst level / replicate SD"
    s.loc[chosen, "dropped_at"] = "SELECTED"
    s["stage4_order"] = pd.Series(range(1, len(order) + 1), index=order.index).reindex(s.index)
    return s.sort_values(["front", "P"], ascending=False), chosen


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--unified", type=Path, required=True)
    p.add_argument("--status", type=Path, required=True, help="STATUS.tsv: config_id, status per fit")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    st = pd.read_csv(a.status, sep="\t")
    n_units = st.groupby("config_id").size()
    assert n_units.nunique() == 1, n_units.value_counts()
    done = st[st.status == "DONE"].groupby("config_id").size().reindex(n_units.index, fill_value=0)
    eligible = set(done[done == n_units].index)
    u = pd.read_csv(a.unified, sep="\t", low_memory=False)
    v = values(u)
    full = v.groupby("config_id").size()
    eligible &= set(full[full == 3 * 12 * 5].index)
    s, chosen = select(v, eligible)
    a.out.mkdir(parents=True, exist_ok=True)
    s.to_csv(a.out / "SELECTION_per_config.tsv", sep="\t")
    v.groupby(["config_id", "q", "level", "item"]).value.agg(["mean", "std"]).reset_index().to_csv(
        a.out / "SELECTION_values_by_level.tsv", sep="\t", index=False)
    (a.out / "SELECTED_CONFIG.json").write_text(json.dumps({
        "config_id": chosen, "rule": "PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md Step 1 (83e441a)",
        "eligible": len(eligible), "front": int(s.front.sum()),
        "scores": s.loc[chosen, ["R", "sd_R", "P", "sd_P", "Q", "sd_Q", "worst_R", "worst_P", "worst_Q"]].to_dict()}, indent=1))
    print("selected", chosen)
    print(s[s.front].round(3).to_string())


if __name__ == "__main__":
    main()

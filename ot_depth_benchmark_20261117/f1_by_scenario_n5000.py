"""Rejection F1 by scenario x level x method on Splatter N = 5,000 (user request 2026-11-30), from existing outputs only.

    python ot_depth_benchmark_20261117/f1_by_scenario_n5000.py

Definition (unchanged, PLAN / realdata_benchmark/splatter_local/run_local_benchmark.score + summarize_local.py):
  per fit and side: tp = rejected cells that should be rejected, fp = rejected shared cells, fn = retained cells that
  should be rejected; precision = tp / (tp + fp); recall = tp / (tp + fn); F1 = 2 P R / (P + R), F1 = 0 when tp = 0 and
  the side has cells to reject, undefined (NaN) when it has none; FRR = fp / shared cells.
  Effective readout (frozen calibration v3): when the other side retains no cell, this side's retained cells count as
  unmatched (recall 1 if it has positives, precision = positives / cells, FRR 1).
Scenarios (the benchmark's cases): all shared (no positives: F1 undefined, FRR per side is the readout); source
unmatched (population lost: F1 on the source, FRR on the target); target unmatched (population emerged: F1 on the
target, FRR on the source); both sides unmatched (populations disjoint: every cell is a positive, F1 per side).
Methods: exact BOT, BOT, UOT (gate-free: they output no rejection, so by the definition F1 = 0 where positives exist and
FRR = 0), ConfidenceOT-BOT, ConfidenceOT-UOT (gates). External methods output no rejection decision either; CINEMA-OTW
drops source cells (zero weights) but its per-cell weights were not stored, so its F1 is not available.
Counts are recovered from the stored per-side fractions (rejected_fraction_{unmatched,shared}_{side}) and the number of
cells in absent populations (marginals of the independent coupling); with 5,000 cells per side the fractions are exact
ratios. For C1 the gates equal the v3 grid's (checked in RESULTS_SPLATTER_N5000.md), so Case 2 F1 here reproduces the
grid's case2_f1_eff (checked below). Mean and SD (ddof 1) over replicates 1-3.
Writes n5000_tacc_20261130/tables/F1_BY_SCENARIO_*.tsv and F1_BY_SCENARIO.md.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import summarize_n5000 as sm  # noqa: E402

R = sm.R; TAB = sm.TAB
NAME = {"emd": "Exact BOT", "sinkhorn": "BOT (entropic)", "uot": "UOT (entropic)", "confidenceot_bot": "ConfidenceOT-BOT",
        "confidenceot": "ConfidenceOT-UOT"}
GATED = ("confidenceot", "confidenceot_bot")
LV = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"]
LVS = {"L0_matched": "L0", "L1_depth": "L1", "L2_depth_dropout": "L2", "L3_batch": "L3", "L4_batch_perturb": "L4",
       "L5_batch_perturb_imbalance": "L5"}
CASE = {"all_shared": "All shared", "population_lost": "Source unmatched", "population_emerged": "Target unmatched",
        "populations_disjoint": "Both sides unmatched"}


def side_counts(row, side, u):
    n = int(row[f"n_{side}"]); pos = int(round(u * n)); neg = n - pos
    if row.solver in GATED:
        ru = row[f"rejected_fraction_unmatched_{side}"]; rs = row[f"rejected_fraction_shared_{side}"]
        tp = int(round((0 if pd.isna(ru) else ru) * pos)); fp = int(round((0 if pd.isna(rs) else rs) * neg))
    else:
        tp = fp = 0                                     # no rejection output
    return n, pos, neg, tp, fp


def raw(n, pos, neg, tp, fp):
    rec = tp / pos if pos else np.nan
    prec = tp / (tp + fp) if tp + fp else np.nan
    f1 = np.nan if not pos else (0.0 if tp == 0 else 2 * prec * rec / (prec + rec))
    frr = fp / neg if neg else np.nan
    return {"recall": rec, "precision": prec, "f1": f1, "frr": frr, "rejected_all": (tp + fp) == n}


def per_fit(m: pd.DataFrame, us: pd.DataFrame) -> pd.DataFrame:
    x = m[(m.stage == "s1") & m.solver.isin(list(NAME)) & m.level.isin(LV)].merge(us, on=["level", "case", "replicate"], how="left")
    rows = []
    for _, r in x.iterrows():
        c = {s: side_counts(r, s, r[f"unmatched_share_{s}"] if pd.notna(r[f"unmatched_share_{s}"]) else 0.0) for s in ("source", "target")}
        rw = {s: raw(*c[s]) for s in c}
        out = {"level": r.level, "case": r.case, "replicate": r.replicate, "cost": r.cost, "method": NAME[r.solver]}
        for s, o in (("source", "target"), ("target", "source")):
            n, pos, neg, tp, fp = c[s]
            if rw[o]["rejected_all"]:                    # effective readout
                rec = 1.0 if pos else np.nan; prec = pos / n if n else np.nan; frr = 1.0 if neg else np.nan
                f1 = np.nan if not pos else (0.0 if not np.isfinite(prec) or prec == 0 else 2 * prec * rec / (prec + rec))
            else:
                rec, prec, f1, frr = rw[s]["recall"], rw[s]["precision"], rw[s]["f1"], rw[s]["frr"]
            out |= {f"f1_{s}": f1, f"recall_{s}": rec, f"precision_{s}": prec, f"frr_{s}": frr}
        rows.append(out)
    return pd.DataFrame(rows)


def readout(f: pd.DataFrame) -> pd.DataFrame:
    """The scenario's readouts per fit: all shared -> FRR source / target (F1 undefined); source unmatched -> F1 source,
    FRR target; target unmatched -> F1 target, FRR source; both unmatched -> F1 source / target."""
    keep = {"all_shared": ["frr_source", "frr_target"], "population_lost": ["f1_source", "frr_target", "precision_source", "recall_source"],
            "population_emerged": ["f1_target", "frr_source", "precision_target", "recall_target"],
            "populations_disjoint": ["f1_source", "f1_target", "recall_source", "recall_target"]}
    rows = []
    for case, cols in keep.items():
        d = f[f.case == case]
        for col in cols:
            g = d.groupby(["cost", "method", "level"])[col].agg(["mean", "std", "count"]).reset_index()
            g.insert(0, "readout", col); g.insert(0, "scenario", CASE[case])
            rows.append(g)
    return pd.concat(rows, ignore_index=True)


def fmt(mu, sd):
    return "n/a" if pd.isna(mu) else f"{mu:.3f} ± {sd:.3f}" if pd.notna(sd) else f"{mu:.3f}"


def main():
    m = pd.read_csv(R / "METRICS_n5000.tsv", sep="\t", low_memory=False)
    t = pd.read_csv(R / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False)
    us = sm.unmatched_share(t)
    f = per_fit(m, us)
    f.round(4).to_csv(TAB / "F1_BY_SCENARIO_per_fit.tsv", sep="\t", index=False)
    r = readout(f)
    r.round(4).to_csv(TAB / "F1_BY_SCENARIO_long.tsv", sep="\t", index=False)

    # check against the v3 grid's case2_f1_eff (mean of the two directions), C1, both variants
    g = sm.f1_tables()
    for name in ("ConfidenceOT-UOT", "ConfidenceOT-BOT"):
        a = f[(f.cost == "C1") & (f.method == name)]
        c2 = pd.concat([a[a.case == "population_lost"].groupby("level").f1_source.mean(),
                        a[a.case == "population_emerged"].groupby("level").f1_target.mean()], axis=1).mean(1)
        ref = g[(g.cost == "C1") & (g.method == name)].set_index("level").case2_f1_eff
        print(name, "max |Case 2 F1 here - grid case2_f1_eff| =", float((c2.reindex(ref.index) - ref).abs().max()))

    # per-fit "comparable cases" summary: mean over every F1-defined readout (source / target unmatched, both disjoint
    # sides), L1-L5; plus the protocol's own primary (Case 2 F1, both directions)
    f15 = f[f.level != "L0_matched"]
    vals = []
    for (cost, meth), d in f15.groupby(["cost", "method"]):
        c2 = pd.concat([d[d.case == "population_lost"].f1_source, d[d.case == "population_emerged"].f1_target])
        c3 = pd.concat([d[d.case == "populations_disjoint"].f1_source, d[d.case == "populations_disjoint"].f1_target])
        fr = pd.concat([d[d.case == "all_shared"].frr_source, d[d.case == "all_shared"].frr_target])
        vals.append({"cost": cost, "method": meth, "case2_f1_mean_L1L5": c2.mean(), "case3_f1_mean_L1L5": c3.mean(),
                     "all_f1_readouts_mean_L1L5": pd.concat([c2, c3]).mean(), "all_shared_frr_mean_L1L5": fr.mean()})
    s = pd.DataFrame(vals)
    s.round(4).to_csv(TAB / "F1_BY_SCENARIO_overall.tsv", sep="\t", index=False)

    # Markdown: one table per cost x scenario x readout, rows = methods, columns L0-L5 (mean ± SD over 3 replicates)
    order = ["Exact BOT", "BOT (entropic)", "UOT (entropic)", "ConfidenceOT-BOT", "ConfidenceOT-UOT"]
    lines = ["# Rejection F1 by scenario, level and method (Splatter N = 5,000; mean ± SD over replicates 1-3)", "",
             "Generated by `f1_by_scenario_n5000.py`; definitions in its docstring. Gate-free methods output no rejection: "
             "F1 = 0 where cells must be rejected (by the definition) and FRR = 0. F1 is undefined in the all-shared scenario "
             "(no cells to reject); its readout is FRR. External OT methods also output no rejection decision (F1 = 0 by the "
             "same rule, not tabulated); CINEMA-OTW's per-cell weights were not stored (not available).", ""]
    for cost in ("C1", "C3", "C4", "C2"):
        lines.append(f"## {cost}")
        for scen in CASE.values():
            for col in r[r.scenario == scen].readout.unique():
                d = r[(r.cost == cost) & (r.scenario == scen) & (r.readout == col)]
                lines += ["", f"**{scen}: {col}**", "", "| Method | " + " | ".join(LVS[v] for v in LV) + " |", "|---|" + "---|" * len(LV)]
                for meth in order:
                    e = d[d.method == meth].set_index("level")
                    lines.append(f"| {meth} | " + " | ".join(fmt(e.loc[v, "mean"], e.loc[v, "std"]) if v in e.index else "n/a" for v in LV) + " |")
        lines.append("")
    lines += ["## External methods (60 units, L1-L5, each with its authors' preprocessing)", "",
              "| Method | All shared FRR | Source unmatched F1 | Target unmatched F1 | Both unmatched F1 |", "|---|---|---|---|---|",
              "| WOT, moscot balanced / unbalanced / temporal, CINEMA-OT tutorial / default | 0 (no rejection) | 0 (no rejection decision) | 0 (no rejection decision) | 0 (no rejection decision) |",
              "| CINEMA-OTW (source weights, zero = dropped) | n/a (per-cell weights not stored) | n/a (per-cell weights not stored) | not applicable (weights on the source only) | n/a |",
              "| CellOT, OT-CFM, SB-CFM (maps) | not applicable (no rejection) | not applicable | not applicable | not applicable |",
              "", "CINEMA-OT tutorial: 10 of 15 disjoint units did not finish (numerical non-convergence of its fallback; "
              "RESULTS_SPLATTER_N5000.md). Their threshold-free unmatched signals (mass AUROC) are in RESULTS_SPLATTER_N5000.md; "
              "AUROC is not F1.", "",
              "Both-sides-unmatched F1 uses the effective readout: when one side is wholly rejected, the other side's retained "
              "cells have no possible partner and count as unmatched (frozen calibration v3). Raw per-side recall is in the "
              "recall tables above.", "",
              "## Overall (L1-L5, mean over fits)", "", "| Cost | Method | Case 2 F1 (protocol primary) | Case 3 F1 (per side) | all F1 readouts | all-shared FRR |",
              "|---|---|---|---|---|---|"]
    for _, x in s.sort_values(["cost", "method"]).iterrows():
        lines.append(f"| {x.cost} | {x.method} | {x.case2_f1_mean_L1L5:.3f} | {x.case3_f1_mean_L1L5:.3f} | {x.all_f1_readouts_mean_L1L5:.3f} | {x.all_shared_frr_mean_L1L5:.3f} |")
    (TAB / "F1_BY_SCENARIO.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(s.round(3).to_string(index=False))


if __name__ == "__main__":
    main()

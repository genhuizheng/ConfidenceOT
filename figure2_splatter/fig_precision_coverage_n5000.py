"""Precision-coverage at N = 5,000 (user request 2026-12-17): the left and middle plots of the old Figure 2 panel f,
on their own, full scale only (the N = 200 plot is not drawn). Read-only on completed results; the drawing is the old
fig2_splatter.panel_e logic, unchanged.

    python figure2_splatter/fig_precision_coverage_n5000.py [--res DIR] [--out DIR]

Quantities (figure2_splatter/tacc/score_cell_level_cot.py, TACC job 1186980, C1 couplings and gates of the v3 grid,
M4-E, 15 units per case = L1-L5 x replicates 1-3, 5,000 query cells per unit):
  curve      query cells ordered by the gate's signed rejection margin (most confident first); for the first k cells,
             coverage = k / cells of the side, y = same-group mass / mass of the k rows (or columns) restricted to the
             other side's retained cells. The curve ends at the gate (rejected rows carry no matches).
  diamond    the gate: coverage = retained / cells, y = same-group share of the retained block (mean +- SD over units)
  dots       gate-free couplings (Exact BOT, BOT, UOT; S1 run, cost C1, L1-L5): correct_mass of the whole coupling,
             i.e. the curve's y at coverage 1 with every cell of both sides kept; drawn at x 0.975 / 1.0 / 1.025
Display rule (unchanged from the old panel): a curve point is drawn when at least 90% of the 15 units reach that
coverage (units stop at their own gate).
Checks written to source_data/pc_definition_checks.tsv:
  1. diamond y = Figure 2 panels d / e correct-group share of ConfidenceOT (COMPARE_ALL_long.tsv), per level (UOT / BOT)
  2. gate-free dot = COMPARE_ALL_long.tsv correct_share of the same method, per level
Writes OUT/FigurePC_n5000/ and OUT/source_data/pc_*.tsv.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ap = argparse.ArgumentParser()
ap.add_argument("--res", default=str(ROOT / "results/ot_depth_benchmark_20261117/n5000_l0l6_20261217"))
ap.add_argument("--out", default=str(HERE / "out_f1_20261217"))
args = ap.parse_args()
os.environ["OTDB_N5000_DIR"] = args.res
os.environ["FIG2_OUT"] = args.out
os.environ["FIG2_LEVELS"] = "L0L6"

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.path.insert(0, str(HERE))
import fig2_splatter as F  # noqa: E402

fs = F.fs
UOTV, BOTV = F.UOTV, F.BOTV
OUT = Path(args.out)
SRC = OUT / "source_data"
L15 = F.LV[1:6]
SPECS = (("Case2_source_unmatched", "population_lost", "source", "Source population lost: source cells as queries", 0.52),
         ("Case2_target_unmatched", "population_emerged", "target", "Target population emerged: target cells as queries", 2.62))
BB = {UOTV: "uot", BOTV: "balanced"}
GATEFREE = {"emd": "Exact BOT", "sinkhorn": "BOT (entropic)", "uot": "UOT (entropic)"}


def load():
    SRC.mkdir(parents=True, exist_ok=True)
    cur = pd.read_csv(F.DATA / "e_n5000_CELL_CURVES.tsv", sep="\t")
    gate = pd.read_csv(F.DATA / "e_n5000_CELL_GATE.tsv", sep="\t")
    qs = {c: s for c, _, s, _, _ in SPECS}
    cur = cur[[qs.get(c) == s for c, s in zip(cur.case, cur.query_side)]].copy()
    gate = gate[[qs.get(c) == s for c, s in zip(gate.case, gate.query_side)]].copy()
    m = pd.read_csv(F.R / "METRICS_n5000.tsv", sep="\t", low_memory=False)
    gf = m[(m.stage == "s1") & (m.cost == "C1") & m.solver.isin(list(GATEFREE)) & m.level.isin(L15)
           & m.case.isin(["population_lost", "population_emerged"])].copy()
    gf["method"] = gf.solver.map(GATEFREE)
    ca = pd.read_csv(F.T / "COMPARE_ALL_long.tsv", sep="\t")

    # curves: mean over units per coverage point, with the number of units reaching it and the display flag
    rows = []
    for case, _, side, _, _ in SPECS:
        for v in (UOTV, BOTV):
            d = cur[(cur.case == case) & (cur.backbone == BB[v])].copy()
            d["cov"] = d.coverage.round(2)
            p = d.pivot_table(index="cov", columns="unit", values="mass_correct")
            n_units = d.unit.nunique()
            for cv, r in p.iterrows():
                rows.append({"case": case, "query_side": side, "method": v, "coverage": cv, "units_reaching": int(r.notna().sum()),
                             "units": n_units, "shown": bool(r.notna().mean() >= 0.9), "mass_correct_mean": r.mean(),
                             "mass_correct_sd": r.std()})
    curves = pd.DataFrame(rows)
    curves.round(6).to_csv(SRC / "pc_curves_n5000.tsv", sep="\t", index=False)
    gate["method"] = gate.backbone.map({v: k for k, v in BB.items()})
    gate[["level", "replicate", "case", "query_side", "method", "cells", "retained", "coverage_gate", "mass_correct_gate"]].to_csv(
        SRC / "pc_gate_per_unit_n5000.tsv", sep="\t", index=False)
    gfr = gf.groupby(["case", "method"]).correct_mass.agg(["mean", "std", "count"]).reset_index()
    gf[["level", "replicate", "case", "method", "correct_mass"]].to_csv(SRC / "pc_gatefree_per_fit_n5000.tsv", sep="\t", index=False)

    # definition checks (per level means)
    chk = []
    for case, case_otdb, _, _, _ in SPECS:
        for v in (UOTV, BOTV):
            a = gate[(gate.case == case) & (gate.method == v)].groupby("level").mass_correct_gate.mean()
            b = ca[(ca.case == case_otdb) & (ca.method == v) & ca.level.isin(L15)].groupby("level").correct_share.mean()
            chk.append({"check": "diamond = panel d/e correct-group share", "case": case_otdb, "method": v,
                        "levels": len(a), "max_abs_diff": float((a - b.reindex(a.index)).abs().max())})
        for mth in GATEFREE.values():
            a = gf[(gf.case == case_otdb) & (gf.method == mth)].groupby("level").correct_mass.mean()
            b = ca[(ca.case == case_otdb) & (ca.method == mth) & ca.level.isin(L15)].groupby("level").correct_share.mean()
            chk.append({"check": "gate-free dot = panel d/e correct-group share", "case": case_otdb, "method": mth,
                        "levels": len(a), "max_abs_diff": float((a - b.reindex(a.index)).abs().max())})
    chk = pd.DataFrame(chk)
    chk.to_csv(SRC / "pc_definition_checks.tsv", sep="\t", index=False)
    print(chk.to_string(index=False))
    return curves, gate, gfr


def main():
    fs.apply()
    curves, gate, gfr = load()
    sh = fs.Sheet(4.70, 2.60, "FigurePC_n5000")
    sh.panel("a", 0.0, 0.0, 4.70, 2.60, "ConfidenceOT cell-level matching at N = 5,000: precision vs coverage (L1-L5)")
    for case, case_otdb, side, title, xa in SPECS:
        ax = sh.ax(xa, 0.40, 1.80, 1.45); fs.tidy(ax)
        for v, ls, mfc in ((UOTV, "-", fs.REJECT), (BOTV, (0, (3.0, 1.6)), "white")):
            c = curves[(curves.case == case) & (curves.method == v) & curves.shown]
            ax.plot(c.coverage, c.mass_correct_mean, color=fs.REJECT, lw=1.1, ls=ls, zorder=3)
            gg = gate[(gate.case == case) & (gate.method == v)]
            ax.errorbar(gg.coverage_gate.mean(), gg.mass_correct_gate.mean(), xerr=gg.coverage_gate.std(),
                        yerr=gg.mass_correct_gate.std(), color=fs.REJECT, marker="D", ms=3.4, mfc=mfc, mec=fs.REJECT,
                        mew=0.8, elinewidth=0.6, capsize=1.2, zorder=4, ls="none")
        for mth, xo in (("Exact BOT", 0.975), ("BOT (entropic)", 1.0), ("UOT (entropic)", 1.025)):
            r = gfr[(gfr.case == case_otdb) & (gfr.method == mth)].iloc[0]
            ax.errorbar(xo, r["mean"], yerr=r["std"], color=F.COL[mth], marker="o", ms=3.2, elinewidth=0.6, capsize=1.0,
                        ls="none", zorder=4, clip_on=False)
        ax.axvline(0.8, **fs.REF_KW, zorder=1)
        ax.set_xlim(0, 1.03); ax.set_ylim(0.6, 1.0); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0]); ax.set_xlabel("Coverage (share of query cells kept)")
        if xa < 1:
            ax.set_ylabel("Correct-group share\nof matched mass")
        ax.set_title(title, pad=4, fontsize=fs.FS_ANNOT + 0.2)
    h = [Line2D([], [], color=fs.REJECT, lw=1.1, marker="D", ms=3.0, label=f"{UOTV} (curve, gate)"),
         Line2D([], [], color=fs.REJECT, lw=1.1, ls=(0, (3.0, 1.6)), marker="D", ms=3.0, mfc="white", label=f"{BOTV} (curve, gate)")]
    h += [Line2D([], [], color=F.COL[m_], marker="o", ls="none", ms=3.0, label=f"{m_}, whole coupling") for m_ in GATEFREE.values()]
    sh.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.30 / sh.W, 2.40 / sh.H), ncol=3, frameon=False,
                  fontsize=fs.FS_LEGEND - 0.6, handlelength=1.8, columnspacing=0.9, handletextpad=0.35)
    sh.save(OUT)


if __name__ == "__main__":
    main()

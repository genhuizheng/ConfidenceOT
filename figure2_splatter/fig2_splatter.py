"""Figure 2 (redesign, 2026-12-01): Splatter N = 5,000 as a comparative OT benchmark. Read-only on completed results.

    python figure2_splatter/fig2_splatter.py

Panel a is the v2 design panel (report_20261118/fig2_v2_n5000.panel_a), unchanged except for its position.
Inputs (results/ot_depth_benchmark_20261117/n5000_tacc_20261130/ unless stated):
  tables/COMPARE_ALL_long.tsv         b-d: correct-group share per fit and method (compare_all_methods_n5000.py), flags; e: matched mass in the disjoint case (wrong_mass)
  tables/F1_BY_SCENARIO_per_fit.tsv   g: Rejection F1 / FRR per fit (PLAN definition, effective readout), cost C1
  METRICS_n5000.tsv                   f (gate-free mass-level reference at N = 5,000), g (global arm)
  figure2_splatter/data/e_n5000_CELL_CURVES.tsv, e_n5000_CELL_GATE.tsv   f: ConfidenceOT cell level (TACC job 1186980,
                                      tacc/score_cell_level_cot.py on the saved v3-grid couplings and gates)
  figure2_splatter/data/e_cell_level_n200.tsv   f: gate-free cell level at N = 200 (cell_level_n200.py)
Writes figure2_splatter/out/Figure2 (figure, panel crops, panels json) and figure2_splatter/out/source_data/*.tsv.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "report_20261118"))
import figstyle as fs  # noqa: E402
import fig2_v2_n5000 as v2  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

# results folder (OTDB_N5000_DIR, as summarize_n5000.py) and output folder (FIG2_OUT); defaults: the L0-L5 version
R = Path(os.environ.get("OTDB_N5000_DIR", str(ROOT / "results/ot_depth_benchmark_20261117/n5000_tacc_20261130")))
T = R / "tables"
DATA = HERE / "data"
OUT = Path(os.environ.get("FIG2_OUT", str(HERE / "out")))
SRC_DATA = OUT / "source_data"
LV = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"]
if os.environ.get("FIG2_LEVELS") == "L0L6":   # L6 = L5 + one side keeps 0.75 / 0.5 / 0.25 of its cells (user 2026-12-16)
    LV = LV + [f"L6_cells{f}_{s}" for s in ("source", "target") for f in ("0p75", "0p5", "0p25")]
LVS = [v.split("_")[0] if not v.startswith("L6") else f"L6\n{v.split('_')[2][0].upper()} {v.split('_')[1][5:].replace('p', '.')}"
       for v in LV]
UOTV, BOTV = "ConfidenceOT-UOT", "ConfidenceOT-BOT"
INTERNAL = ["Exact BOT", "BOT (entropic)", "UOT (entropic)", BOTV, UOTV]
EXTERNAL = ["WOT", "moscot balanced", "moscot temporal", "moscot unbalanced", "CINEMA-OT tutorial", "CINEMA-OT default"]
METHODS = INTERNAL + EXTERNAL
COL = dict(v2.MCOL) | {"WOT": "#8FB0C6", "moscot balanced": "#6E8E7D", "moscot temporal": "#A9C4A0",
                       "moscot unbalanced": "#3E6B55", "CINEMA-OT tutorial": "#BCA177", "CINEMA-OT default": "#E3D3A8"}
H = 9.05


class Shifted:
    """Proxy of a figstyle.Sheet that shifts every y coordinate (used to place the unchanged v2 panel a)."""

    def __init__(self, sh, dy):
        self.sh, self.dy, self.fig, self.W, self.H = sh, dy, sh.fig, sh.W, sh.H

    def ax(self, x, y, w, h, **kw):
        return self.sh.ax(x, y + self.dy, w, h, **kw)

    def text(self, x, y, s, **kw):
        return self.sh.text(x, y + self.dy, s, **kw)

    def panel(self, letter, x0, y0, x1, y1, title=None):
        return self.sh.panel(letter, x0, y0 + self.dy, x1, y1 + self.dy, title)


def mstd(v):
    v = pd.Series(v).dropna()
    return (v.mean(), v.std()) if len(v) else (np.nan, np.nan)


# ------------------------------------------------------------------------------------------------------------ data
def load_bars_dis(src=None, names=("b_c_d_correct_group_share.tsv", "e_disjoint_matched_mass.tsv")):
    """Correct-group share per case x method x level (b-d) and matched mass in the disjoint case (e), from
    COMPARE_ALL_long.tsv; written to src (default SRC_DATA) under `names`."""
    src = Path(src or SRC_DATA)
    src.mkdir(parents=True, exist_ok=True)
    ca = pd.read_csv(T / "COMPARE_ALL_long.tsv", sep="\t")
    ca["flag"] = ca.flag.fillna("")
    bars = []
    for case in ("all_shared", "population_lost", "population_emerged"):
        for m in METHODS:
            for lv in LV:
                d = ca[(ca.case == case) & (ca.method == m) & (ca.level == lv)]
                if d.empty:
                    bars.append({"case": case, "method": m, "level": lv, "status": "not run", "n": 0}); continue
                mu, sd = mstd(d.correct_share)
                ceil = int(d.flag.str.contains("marginals not met").sum())   # above the ceiling, or mass far from 1
                nconv = int(d.flag.str.contains("not converged").sum())
                fail = int(d.flag.str.startswith("numerical failure").sum())
                bars.append({"case": case, "method": m, "level": lv, "status": "ok", "n": int(d.correct_share.notna().sum()),
                             "correct_share_mean": mu, "correct_share_sd": sd, "transported_mass_mean": d["mass"].mean(),
                             "rows_marginals_not_met": ceil, "rows_not_converged": nconv, "rows_numerical_failure": fail})
    bars = pd.DataFrame(bars)
    bars.to_csv(src / names[0], sep="\t", index=False)
    dis = []   # Case 3: no correct group exists, so all matched mass is wrong (wrong_mass = matched mass)
    for m in METHODS:
        for lv in LV:
            d = ca[(ca.case == "populations_disjoint") & (ca.method == m) & (ca.level == lv)]
            if d.empty:
                dis.append({"method": m, "level": lv, "status": "not run", "n": 0, "fits": 0}); continue
            mu, sd = mstd(d.wrong_mass)
            # a fit without a result: CINEMA-OT tutorial's package Sinkhorn returned NaN and its declared fallback
            # never reached its tolerance before the job time limit (RESULTS_SPLATTER_N5000.md); "did not finish"
            dis.append({"method": m, "level": lv, "status": "ok" if d.wrong_mass.notna().any() else "did not finish",
                        "n": int(d.wrong_mass.notna().sum()), "fits": len(d), "wrong_mass_mean": mu, "wrong_mass_sd": sd,
                        "rows_did_not_finish": int(d.flag.str.startswith("numerical failure").sum()),
                        "rows_marginals_not_met": int(d.flag.str.contains("marginals not met").sum())})
    dis = pd.DataFrame(dis)
    dis.to_csv(src / names[1], sep="\t", index=False)
    return bars, dis


def load():
    bars, dis = load_bars_dis()

    cur = pd.read_csv(DATA / "e_n5000_CELL_CURVES.tsv", sep="\t")
    gate = pd.read_csv(DATA / "e_n5000_CELL_GATE.tsv", sep="\t")
    qs = {"Case2_source_unmatched": "source", "Case2_target_unmatched": "target", "Case1_all_shared": "source"}
    cur = cur[[qs.get(c) == s for c, s in zip(cur.case, cur.query_side)]]
    gate = gate[[qs.get(c) == s for c, s in zip(gate.case, gate.query_side)]]
    cur.to_csv(SRC_DATA / "e_cell_curves_n5000.tsv", sep="\t", index=False)
    gate.to_csv(SRC_DATA / "e_cell_gate_n5000.tsv", sep="\t", index=False)
    m = pd.read_csv(R / "METRICS_n5000.tsv", sep="\t", low_memory=False)
    gf = m[(m.stage == "s1") & (m.cost == "C1") & m.solver.isin(["emd", "sinkhorn", "uot"]) & m.level.isin(LV[1:6])   # L1-L5: the levels of the f curves
           & m.case.isin(["population_lost", "population_emerged"])]
    gf = gf.assign(method=gf.solver.map({"emd": "Exact BOT", "sinkhorn": "BOT (entropic)", "uot": "UOT (entropic)"}))
    gfr = gf.groupby(["case", "method"]).correct_mass.agg(["mean", "std", "count"]).reset_index()
    gfr.to_csv(SRC_DATA / "e_gatefree_mass_level_n5000.tsv", sep="\t", index=False)
    n2 = pd.read_csv(DATA / "e_cell_level_n200.tsv", sep="\t")
    n2.to_csv(SRC_DATA / "e_cell_level_n200.tsv", sep="\t", index=False)

    f1 = pd.read_csv(T / "F1_BY_SCENARIO_per_fit.tsv", sep="\t")
    f1 = f1[(f1.cost == "C1") & f1.method.isin([UOTV, BOTV])]
    f1.to_csv(SRC_DATA / "f_rejection_per_fit_C1.tsv", sep="\t", index=False)
    g = m[(m.stage == "s2") & (m.arm == "global") & (m.f == 0.1) & (m.cost == "C1") & m.solver.isin(["confidenceot", "confidenceot_bot"])]
    g = g.assign(method=g.solver.map({"confidenceot": UOTV, "confidenceot_bot": BOTV}))
    g[["level", "replicate", "method", "rejected_fraction_shared_source", "rejected_fraction_shared_target"]].to_csv(
        SRC_DATA / "f_global_arm_C1.tsv", sep="\t", index=False)
    return bars, dis, cur, gate, gfr, n2, f1, g


# --------------------------------------------------------------------------------------------------------- panels
def method_key(sh, y0=7.25, title="Methods (same colours in every panel)"):
    x0 = 3.25
    ax = sh.ax(x0, y0, 3.9, 1.72); ax.set_xlim(0, 3.9); ax.set_ylim(0, 1.72); fs.blank(ax)
    ax.text(0.0, 1.62, title, fontsize=fs.FS_TITLE, color=fs.INK, va="top")
    ax.text(0.0, 1.36, "Same cost, controlled (C1 representation, ε = 0.1)", fontsize=fs.FS_ANNOT, color=fs.INK, va="top")
    ax.text(2.02, 1.36, "Native pipelines (authors' preprocessing)", fontsize=fs.FS_ANNOT, color=fs.INK, va="top")
    for i, mth in enumerate(INTERNAL):
        y = 1.15 - i * 0.18
        bar_swatch(ax, 0.02, y, mth)
        ax.text(0.27, y, mth + {"Exact BOT": " (ε = 0)", UOTV: " (main)"}.get(mth, ""), fontsize=fs.FS_LEGEND - 0.3,
                va="center", color=fs.INK)
    for i, mth in enumerate(EXTERNAL):
        y = 1.15 - i * 0.18
        bar_swatch(ax, 2.04, y, mth)
        ax.text(2.29, y, mth, fontsize=fs.FS_LEGEND - 0.3, va="center", color=fs.INK)
    ax.add_patch(Rectangle((0.02, 0.02), 0.18, 0.1, fc=COL["moscot balanced"], ec=fs.INK, lw=0.4, hatch="xxxx"))
    ax.text(0.27, 0.07, "marginals not met (above the balanced ceiling, or plan mass far from 1)", fontsize=fs.FS_LEGEND - 0.3,
            va="center", color=fs.INK)
    ax.plot([0.02, 0.20], [0.25, 0.25], **fs.REF_KW)
    ax.text(0.27, 0.25, "independent coupling (0.2)", fontsize=fs.FS_LEGEND - 0.3, va="center", color=fs.INK)


def bar_swatch(ax, x, y, mth, w=0.18, h=0.1):
    c = COL[mth]
    if mth == BOTV:
        ax.add_patch(Rectangle((x, y - h / 2), w, h, fc="white", ec=c, lw=0.8, hatch="//////"))
    else:
        ax.add_patch(Rectangle((x, y - h / 2), w, h, fc=c, ec=c, lw=0.5))


def bars_panel(sh, bars, case, letter, y0, title):
    x0, x1, y1 = 0.0, 7.2, y0 + 1.18
    sh.panel(letter, x0, y0, x1, y1, title)
    ax = sh.ax(0.50, y0 + 0.26, 6.62, 0.70); fs.tidy(ax)
    d = bars[bars.case == case].set_index(["level", "method"])
    nm, gw = len(METHODS), 0.86
    w = gw / nm
    for i, lv in enumerate(LV):
        for j, mth in enumerate(METHODS):
            x = i + (j - (nm - 1) / 2) * w
            r = d.loc[(lv, mth)]
            if r.status != "ok" or pd.isna(r.correct_share_mean):
                continue
            c = COL[mth]
            hatch = "//////" if mth == BOTV else ("xxxx" if r.rows_marginals_not_met > 0 else None)
            fc = "white" if mth == BOTV else c
            ec = c if mth == BOTV else (fs.INK if hatch else c)
            ax.bar(x, r.correct_share_mean, w * 0.92, color=fc, edgecolor=ec, lw=0.4 if hatch and mth != BOTV else 0.6,
                   hatch=hatch, zorder=2)
            if pd.notna(r.correct_share_sd) and r.correct_share_sd > 0:
                ax.errorbar(x, r.correct_share_mean, yerr=r.correct_share_sd, color=fs.INK, lw=0.45, capsize=0.8, zorder=3)
        if all(d.loc[(lv, m_)].status == "not run" for m_ in EXTERNAL):   # external methods not run at this level
            xs = i + (np.arange(len(INTERNAL), nm) - (nm - 1) / 2) * w
            ax.text(xs.mean(), 0.06, "not run", ha="center", va="bottom", fontsize=fs.FS_ANNOT - 0.4, color=fs.INK, rotation=90)
    ax.set_xticks(range(len(LV))); ax.set_xticklabels(LVS, fontsize=fs.FS_TICK - (0.8 if len(LV) > 6 else 0))
    ax.set_xlim(-0.5, len(LV) - 0.5)
    ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("Correct-group share", labelpad=2)
    ax.axhline(0.2, **fs.REF_KW, zorder=1)
    for i in range(1, len(LV)):
        ax.axvline(i - 0.5, color=fs.GUIDE, lw=0.5, zorder=0)


def disjoint_panel(sh, dis, letter, y0, title):
    """Case 3 (no population shared): matched mass of every method; all of it joins different populations, 0 is ideal."""
    x0, x1, y1 = 0.0, 7.2, y0 + 1.18
    sh.panel(letter, x0, y0, x1, y1, title)
    ax = sh.ax(0.50, y0 + 0.26, 6.62, 0.70); fs.tidy(ax)
    d = dis.set_index(["level", "method"])
    nm, gw = len(METHODS), 0.86
    w = gw / nm
    for i, lv in enumerate(LV):
        for j, mth in enumerate(METHODS):
            x = i + (j - (nm - 1) / 2) * w
            r = d.loc[(lv, mth)]
            if r.status == "did not finish":
                ax.text(x, 0.04, "did not finish", ha="center", va="bottom", fontsize=fs.FS_ANNOT - 0.4, color=fs.INK, rotation=90)
                continue
            if r.status != "ok":
                continue
            c = COL[mth]
            bad = r.get("rows_marginals_not_met", 0) > 0
            fc, ec, hatch = ("white", c, "//////") if mth == BOTV else ((c, fs.INK, "xxxx") if bad else (c, c, None))
            top = min(r.wrong_mass_mean, 1.05)
            ax.bar(x, top, w * 0.92, color=fc, edgecolor=ec, lw=0.4 if bad else 0.6, hatch=hatch, zorder=2)
            if r.wrong_mass_mean > 1.05:   # a plan far above the uniform total: clipped at the axis, value written
                ax.text(x, 0.5, f"mean {r.wrong_mass_mean:.0f}", ha="center", va="center", fontsize=fs.FS_ANNOT - 0.4,
                        color=fs.INK, rotation=90, bbox=dict(fc="white", ec="none", pad=0.4), zorder=4)
            elif pd.notna(r.wrong_mass_sd) and r.wrong_mass_sd > 0:
                ax.errorbar(x, r.wrong_mass_mean, yerr=r.wrong_mass_sd, color=fs.INK, lw=0.45, capsize=0.8, zorder=3)
            if r.wrong_mass_mean < 0.005 and mth in INTERNAL and mth != UOTV:   # ConfidenceOT pair: one label for both
                rr = d.loc[(lv, UOTV)]
                both = max(r.wrong_mass_mean, rr.wrong_mass_mean) if rr.status == "ok" else r.wrong_mass_mean
                if both < 0.005:
                    lab = "0" if both == 0 else ("<0.001" if both < 0.001 else f"{both:.3f}")
                    ax.text(x + w / 2, 0.02, lab, ha="center", va="bottom", fontsize=fs.FS_ANNOT - 0.4, color=fs.INK,
                            rotation=0 if lab == "0" else 90)
                    continue
            if mth == UOTV and r.wrong_mass_mean < 0.005 and d.loc[(lv, BOTV)].status == "ok" and d.loc[(lv, BOTV)].wrong_mass_mean < 0.005:
                continue
            if r.wrong_mass_mean < 0.005:   # a near-zero bar is invisible: write the value (exact 0 vs below 0.001)
                lab = "0" if r.wrong_mass_mean == 0 else ("<0.001" if r.wrong_mass_mean < 0.001 else f"{r.wrong_mass_mean:.3f}")
                if bad:   # an empty plan (marginals not met), not a rejection
                    lab = "plan mass ≈ 0"
                ax.text(x, 0.02, lab, ha="center", va="bottom", fontsize=fs.FS_ANNOT - 0.4, color=fs.INK,
                        rotation=0 if lab == "0" else 90)
        if all(d.loc[(lv, m_)].status == "not run" for m_ in EXTERNAL):   # external methods not run at this level
            xs = i + (np.arange(len(INTERNAL), nm) - (nm - 1) / 2) * w
            ax.text(xs.mean(), 0.06, "not run", ha="center", va="bottom", fontsize=fs.FS_ANNOT - 0.4, color=fs.INK, rotation=90)
    ax.set_xticks(range(len(LV))); ax.set_xticklabels(LVS, fontsize=fs.FS_TICK - (0.8 if len(LV) > 6 else 0))
    ax.set_xlim(-0.5, len(LV) - 0.5)
    ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("Matched mass", labelpad=2)
    for i in range(1, len(LV)):
        ax.axvline(i - 0.5, color=fs.GUIDE, lw=0.5, zorder=0)


def panel_e(sh, cur, gate, gfr, n2):
    x0, y0, x1, y1 = 0.0, 0.0, 4.40, 2.28
    sh.panel("f", x0, y0, x1, y1, "Cell-level matching: precision vs coverage")
    # e1 / e2: N = 5,000 accuracy-coverage of the two ConfidenceOT versions (curves to their gate) + gate-free references
    specs = (("Case2_source_unmatched", "population_lost", "Lost population (source)", 0.36),
             ("Case2_target_unmatched", "population_emerged", "Emerged population (target)", 1.82))
    grid = np.round(np.linspace(0.01, 1.0, 100), 3)
    for case, case_otdb, title, xa in specs:
        ax = sh.ax(xa, 0.36, 1.04, 1.36); fs.tidy(ax)
        for v, ls, mfc in ((UOTV, "-", fs.REJECT), (BOTV, (0, (3.0, 1.6)), "white")):
            d = cur[(cur.case == case) & (cur.backbone == ("uot" if v == UOTV else "balanced"))].copy()
            d["cov"] = d.coverage.round(2)
            p = d.pivot_table(index="cov", columns="unit", values="mass_correct")
            ok = p.notna().mean(1) >= 0.9          # coverage points reached by >= 90% of the 15 units
            mu = p[ok].mean(1)
            ax.plot(mu.index, mu.values, color=fs.REJECT, lw=1.1, ls=ls, zorder=3)
            gg = gate[(gate.case == case) & (gate.backbone == ("uot" if v == UOTV else "balanced"))]
            ax.errorbar(gg.coverage_gate.mean(), gg.mass_correct_gate.mean(), xerr=gg.coverage_gate.std(),
                        yerr=gg.mass_correct_gate.std(), color=fs.REJECT, marker="D", ms=3.2, mfc=mfc, mec=fs.REJECT,
                        mew=0.8, elinewidth=0.6, capsize=1.2, zorder=4, ls="none")
        for mth, xo in (("Exact BOT", 0.975), ("BOT (entropic)", 1.0), ("UOT (entropic)", 1.025)):
            r = gfr[(gfr.case == case_otdb) & (gfr.method == mth)].iloc[0]
            ax.errorbar(xo, r["mean"], yerr=r["std"], color=COL[mth], marker="o", ms=3.0, elinewidth=0.6, capsize=1.0,
                        ls="none", zorder=4, clip_on=False)
        ax.axvline(0.8, **fs.REF_KW, zorder=1)
        ax.set_xlim(0, 1.03); ax.set_ylim(0.6, 1.0); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0]); ax.set_xlabel("Coverage (cells kept)")
        if xa < 1:
            ax.set_ylabel("Correct-group share of matched mass")
        ax.set_title(title, pad=7, fontsize=fs.FS_ANNOT + 0.2)
    # e3: N = 200 cell-level population correspondence (precision vs recall), every internal solver with couplings
    ax = sh.ax(3.46, 0.36, 0.88, 1.36); fs.tidy(ax)
    meths = [("Exact BOT", "o"), ("BOT (entropic)", "o"), ("UOT (entropic)", "o"), ("Partial OT (m 0.8)", "s"), (UOTV, "D")]
    pcol = dict(COL) | {"Partial OT (m 0.8)": "#7D3C98"}
    rows = []
    for mth, mk in meths:
        for case, fill in (("population_lost", True), ("population_emerged", False)):
            d = n2[(n2.method == mth) & (n2.case == case)]
            px, sx = mstd(d.corr_precision); py, sy = mstd(d.corr_recall)
            rows.append({"method": mth, "case": case, "precision": px, "precision_sd": sx, "recall": py, "recall_sd": sy,
                         "coverage": d.coverage.mean(), "F1": d.corr_F1.mean(), "fits": len(d)})
            ax.errorbar(px, py, xerr=sx, yerr=sy, color=pcol[mth], marker=mk, ms=3.0, mfc=pcol[mth] if fill else "white",
                        mec=pcol[mth], mew=0.8, elinewidth=0.5, capsize=0.8, ls="none", zorder=3)
    pd.DataFrame(rows).to_csv(SRC_DATA / "e_correspondence_n200_summary.tsv", sep="\t", index=False)
    ax.set_xlim(0.7, 1.0); ax.set_ylim(0.7, 1.0); ax.set_xticks([0.7, 0.8, 0.9, 1.0]); ax.set_yticks([0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Precision"); ax.set_ylabel("Recall", labelpad=1)
    ax.set_title("N = 200 (L0, L1)", pad=7, fontsize=fs.FS_ANNOT + 0.2)
    h = [Line2D([], [], color=pcol[m_], marker=mk, ls="none", ms=2.8, label=m_) for m_, mk in meths] +         [Line2D([], [], color=fs.INK, marker="o", ls="none", ms=2.8, label="filled: lost"),
         Line2D([], [], color=fs.INK, marker="o", ls="none", ms=2.8, mfc="white", label="open: emerged")]
    ax.legend(handles=h, loc="lower left", frameon=False, fontsize=5.0, handletextpad=0.1, borderaxespad=0.05,
              labelspacing=0.2, handlelength=1.0)


def panel_f(sh, f1, g):
    x0, y0, x1, y1 = 4.45, 0.0, 7.20, 2.28
    sh.panel("g", x0, y0, x1, y1, "ConfidenceOT rejection and depth robustness")
    x = np.arange(len(LV))
    specs = [("Unmatched population: F1", (4.88, 1.13), "f1"), ("All shared: false rejection", (6.20, 1.13), "frr"),
             ("No population shared: F1", (4.88, 0.27), "dis"), ("Target 10x shallower: rejected", (6.20, 0.27), "glob")]
    for title, (xa, ya), kind in specs:
        ax = sh.ax(xa, ya, 0.92, 0.55); fs.tidy(ax)
        for v in (UOTV, BOTV):
            d = f1[f1.method == v]
            if kind == "f1":
                series = ((d[d.case == "population_lost"], "f1_source", fs.SRC), (d[d.case == "population_emerged"], "f1_target", fs.TGT))
            elif kind == "frr":
                series = ((d[d.case == "all_shared"], "frr_source", fs.SRC), (d[d.case == "all_shared"], "frr_target", fs.TGT))
            elif kind == "dis":
                series = ((d[d.case == "populations_disjoint"], "f1_source", fs.SRC), (d[d.case == "populations_disjoint"], "f1_target", fs.TGT))
            else:
                gv = g[g.method == v]
                series = ((gv, "rejected_fraction_shared_source", fs.SRC), (gv, "rejected_fraction_shared_target", fs.TGT))
            for dd, col, c in series:
                q = dd.groupby("level")[col].agg(["mean", "std"]).reindex(LV)
                v2.vline(ax, x, q, c, v, lw=0.9)
        ax.set_xticks(x)
        if len(LV) > 6:   # 12 levels in a 0.92 in axis: L0 and L5 named, the L6 block (S .75/.5/.25, T .75/.5/.25) marked once
            ax.set_xticklabels(["L0", "", "", "", "", "L5"] + [""] * (len(LV) - 6), fontsize=fs.FS_TICK - 0.8)
            ax.axvspan(5.5, len(LV) - 0.5, color=fs.GUIDE, alpha=0.35, lw=0, zorder=0)
            ax.text((5.5 + len(LV) - 0.5) / 2, -0.02, "L6", transform=ax.get_xaxis_transform(), ha="center", va="top",
                    fontsize=fs.FS_TICK - 0.8, color=fs.INK)
        else:
            ax.set_xticklabels(LVS, fontsize=fs.FS_TICK - 0.8)
        ax.tick_params(axis="y", labelsize=fs.FS_TICK - 0.8)
        small = kind == "frr" and len(LV) == 6   # L6 false rejection reaches 0.95: full scale with L6
        ax.set_ylim(0, 0.4 if small else 1.05)
        ax.set_yticks([0, 0.2, 0.4] if small else [0, 0.5, 1.0])
        ax.set_title(title, pad=2, fontsize=fs.FS_ANNOT - 0.1)
    h = [Line2D([], [], color=fs.SRC, lw=1.0, label="source side"), Line2D([], [], color=fs.TGT, lw=1.0, label="target side"),
         Line2D([], [], color=fs.INK, lw=1.0, marker="D", ms=2.6, label=UOTV),
         Line2D([], [], color=fs.INK, lw=1.0, ls=(0, (3.0, 1.6)), marker="D", ms=2.6, mfc="white", label=BOTV)]
    sh.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(4.62 / sh.W, 2.16 / sh.H), ncol=2, frameon=False,
                  fontsize=fs.FS_LEGEND - 0.8, handlelength=1.7, columnspacing=0.8, handletextpad=0.3)


def main():
    fs.apply()
    bars, dis, cur, gate, gfr, n2, f1, g = load()
    sh = fs.Sheet(7.2, H, "Figure2")
    v2.panel_a(Shifted(sh, H - 5.40))
    method_key(sh)
    bars_panel(sh, bars, "all_shared", "b", 5.98, "All populations shared: correct-group share of the matched mass")
    bars_panel(sh, bars, "population_lost", "c", 4.78, "Source population unmatched (lost from the target)")
    bars_panel(sh, bars, "population_emerged", "d", 3.58, "Target population unmatched (emerged in the target)")
    disjoint_panel(sh, dis, "e", 2.38, "No population shared: matched mass (every match joins different populations; 0 is ideal)")
    panel_e(sh, cur, gate, gfr, n2)
    panel_f(sh, f1, g)
    sh.save(OUT)


if __name__ == "__main__":
    main()

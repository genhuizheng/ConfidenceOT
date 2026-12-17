"""Figure 2 (v2, 2026-11-30) - Splatter N = 5,000: matching and rejection, ConfidenceOT-UOT and ConfidenceOT-BOT kept
apart, against gate-free OT and external OT methods. Read-only on the result tables; writes out/Figure2_v2/ (the
v1 Figure 2 in out/Figure2/ is not touched).

Sources (all under results/ot_depth_benchmark_20261117/n5000_tacc_20261130/, built by ot_depth_benchmark_20261117/
summarize_n5000.py, f1_by_scenario_n5000.py, compare_all_methods_n5000.py, score_confidenceot_ext.py; commits 4277eb8,
daa6760, 18e6cfe):
  tables/F1_BY_SCENARIO_per_fit.tsv   per-fit Rejection F1 / FRR (PLAN definition, effective readout), cost C1
  tables/COMPARE_ALL_long.tsv         per-fit matching readouts (correct share on the method's support, wrong-group mass)
  METRICS_n5000.tsv                   S1 / S2 metrics (within-group depth correlation of gate-free solvers; global arm)
  METRICS_ext.tsv                     external methods (within-group depth correlation)
  confidenceot_ext/CONFIDENCEOT_C1_EXT_METRICS.tsv  both ConfidenceOT versions on the 60 units (retained-block depth corr)
  TRANSITIONS_n5000.tsv               group shares (reject-all reference F1)
"""
from __future__ import annotations

import os

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import figstyle as fs  # noqa: E402
import fig2_splatter as f2  # noqa: E402  (panel a: benchmark design schematic)
from matplotlib.lines import Line2D  # noqa: E402

REPO = HERE.parent
R = REPO / "results/ot_depth_benchmark_20261117/n5000_tacc_20261130"
T = R / "tables"
OUT = fs.OUT / "Figure2_v2"
DATA = OUT / "data"
LV = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"]
LVS = ["L0", "L1", "L2", "L3", "L4", "L5"]
L15 = LV[1:]
UOTV, BOTV = "ConfidenceOT-UOT", "ConfidenceOT-BOT"
EXACT_COL = "#7A6A53"   # exact balanced OT (new meaning, not in the palette)
MCOL = {"Exact BOT": EXACT_COL, "BOT (entropic)": fs.METHOD["Balanced OT"], "UOT (entropic)": fs.METHOD["UOT"],
        BOTV: fs.METHOD["ConfidenceOT"], UOTV: fs.METHOD["ConfidenceOT"]}
VSTYLE = {UOTV: dict(ls="-", marker="D", mfc=None), BOTV: dict(ls=(0, (3.0, 1.6)), marker="D", mfc="white")}
MS = 2.6


def msd(d, col, by="level"):
    g = d.groupby(by)[col].agg(["mean", "std", "count"])
    return g.reindex(LV) if by == "level" else g


def vline(ax, x, g, color, v, lw=1.0, label=None):
    st = VSTYLE[v]
    ax.errorbar(x, g["mean"], yerr=g["std"].fillna(0), color=color, lw=lw, ls=st["ls"], marker=st["marker"], ms=MS,
                mfc=st["mfc"] or color, mec=color, mew=0.7, elinewidth=0.6, capsize=1.2, label=label, zorder=3)


# ------------------------------------------------------------------------------------------------------------ data
def load():
    DATA.mkdir(parents=True, exist_ok=True)
    f1 = pd.read_csv(T / "F1_BY_SCENARIO_per_fit.tsv", sep="\t")
    f1 = f1[f1.cost == "C1"]
    ca = pd.read_csv(T / "COMPARE_ALL_long.tsv", sep="\t")
    m = pd.read_csv(R / "METRICS_n5000.tsv", sep="\t", low_memory=False)
    e = pd.read_csv(R / "METRICS_ext.tsv", sep="\t", low_memory=False)
    e = e[e.solver.isna() | (e.solver == e.method)]
    c = pd.read_csv(R / "confidenceot_ext" / "CONFIDENCEOT_C1_EXT_METRICS.tsv", sep="\t")
    t = pd.read_csv(R / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False)

    # b: F1 lost (source) / emerged (target) per version; FRR all shared per side; reject-all reference F1
    rows = []
    for v in (UOTV, BOTV):
        x = f1[f1.method == v]
        for case, col, lab in (("population_lost", "f1_source", "lost_F1_source"), ("population_emerged", "f1_target", "emerged_F1_target"),
                               ("all_shared", "frr_source", "allshared_FRR_source"), ("all_shared", "frr_target", "allshared_FRR_target")):
            g = msd(x[x.case == case], col)
            rows.append(g.assign(method=v, readout=lab))
    b = pd.concat(rows).reset_index()
    ind = t[(t.stage == "s1") & (t.solver == "independent") & (t.cost == "C1")]
    ref = []
    for (lv, case, rep), d in ind.groupby(["level", "case", "replicate"]):
        if case not in ("population_lost", "population_emerged"):
            continue
        a_ = d.groupby("source_group").mass.sum(); b_ = d.groupby("target_group").mass.sum()
        a_, b_ = a_ / a_.sum(), b_ / b_.sum()
        idx = a_.index.union(b_.index); a_, b_ = a_.reindex(idx, fill_value=0), b_.reindex(idx, fill_value=0)
        p = a_[(a_ > 0) & (b_ == 0)].sum() if case == "population_lost" else b_[(b_ > 0) & (a_ == 0)].sum()
        ref.append({"level": lv, "case": case, "replicate": rep, "reject_all_f1": 2 * p / (1 + p)})
    ref = pd.DataFrame(ref)
    b.to_csv(DATA / "b_rejection_f1_frr_C1.tsv", sep="\t", index=False)
    ref.to_csv(DATA / "b_reject_all_reference.tsv", sep="\t", index=False)

    # c: matching accuracy on the retained support, five methods, lost / emerged
    ci = ca[ca.method.isin(list(MCOL)) & ca.case.isin(["population_lost", "population_emerged"])]
    cc = ci.groupby(["case", "method", "level"]).correct_share.agg(["mean", "std", "count"]).reset_index()
    cc.to_csv(DATA / "c_matching_retained_support.tsv", sep="\t", index=False)

    # d: disjoint populations, wrong-group mass (share of the uniform total), L1-L5 (L0 for internal methods excluded so
    # internal and external methods cover the same units)
    dj = ca[(ca.case == "populations_disjoint") & ca.level.isin(L15)]
    d = dj.groupby("method").wrong_mass.agg(["mean", "std", "count"]).reset_index()
    d["failed_rows"] = dj.groupby("method").flag.apply(lambda s: int(s.fillna("").str.startswith("numerical failure").sum())).values
    d.to_csv(DATA / "d_disjoint_wrong_mass.tsv", sep="\t", index=False)

    # e: accuracy with an unmatched population vs within-group depth correlation, L1-L5, both Case 2 directions
    acc = ca[ca.case.isin(["population_lost", "population_emerged"]) & ca.level.isin(L15)]
    acc_lv = acc.groupby(["method", "level"]).correct_share.mean()
    dep = []
    s1 = m[(m.stage == "s1") & (m.cost == "C1") & m.case.isin(["population_lost", "population_emerged"]) & m.level.isin(L15)
           & m.solver.isin(["emd", "sinkhorn", "uot"])]
    nm = {"emd": "Exact BOT", "sinkhorn": "BOT (entropic)", "uot": "UOT (entropic)"}
    dep.append(s1.assign(method=s1.solver.map(nm))[["method", "level", "depth_corr_count_within"]])
    ce = c[c.case.str.startswith("Case2")].assign(method=c.backbone.map({"uot": UOTV, "balanced": BOTV}))
    dep.append(ce.rename(columns={"retained_depth_corr_count_within": "depth_corr_count_within"})[["method", "level", "depth_corr_count_within"]])
    en = {"wot": "WOT", "moscot_bal": "moscot balanced", "moscot_unbal": "moscot unbalanced", "moscot_temporal": "moscot temporal",
          "cinemaot_tutorial": "CINEMA-OT tutorial", "cinemaot_default": "CINEMA-OT default"}
    ee = e[e.case.str.startswith("Case2") & e.method.isin(list(en))]
    dep.append(ee.assign(method=ee.method.map(en))[["method", "level", "depth_corr_count_within"]])
    dep_lv = pd.concat(dep).groupby(["method", "level"]).depth_corr_count_within.mean()
    j = pd.concat([acc_lv.rename("accuracy"), dep_lv.rename("depth_corr_within")], axis=1).dropna().reset_index()
    ev = j.groupby("method").agg(acc_mean=("accuracy", "mean"), acc_min=("accuracy", "min"), acc_max=("accuracy", "max"),
                                 dep_mean=("depth_corr_within", "mean"), dep_min=("depth_corr_within", "min"),
                                 dep_max=("depth_corr_within", "max"), levels=("level", "nunique")).reset_index()
    tm = ca[ca.case.isin(["population_lost", "population_emerged"]) & ca.level.isin(L15)].groupby("method").mass.mean()
    ev["transported_mass_mean"] = ev.method.map(tm)
    ev.to_csv(DATA / "e_accuracy_vs_depth.tsv", sep="\t", index=False)
    j.to_csv(DATA / "e_accuracy_vs_depth_by_level.tsv", sep="\t", index=False)

    # f: global arm f = 0.1 (whole target thinned to 10% of its counts, every population shared)
    g = m[(m.stage == "s2") & (m.arm == "global") & (m.f == 0.1) & (m.cost == "C1") & m.solver.isin(["confidenceot", "confidenceot_bot"])]
    g = g.assign(method=g.solver.map({"confidenceot": UOTV, "confidenceot_bot": BOTV}))
    fr = []
    for v in (UOTV, BOTV):
        for side in ("source", "target"):
            q = msd(g[g.method == v], f"rejected_fraction_shared_{side}")
            fr.append(q.assign(method=v, side=side))
    fdat = pd.concat(fr).reset_index()
    fdat.to_csv(DATA / "f_global_arm_rejected_shared.tsv", sep="\t", index=False)
    return b, ref, cc, d, ev, fdat


# ---------------------------------------------------------------------------------------------------------- panels
def panel_a(sh):
    """Benchmark design, checked against the generator (realdata_benchmark/splatter_n5000/20_generate_n5000.R, param set
    splatter_default, paired) and the N = 5,000 data: 5 groups, 10,000 genes, 5,000 cells per side, 3 simulations per
    level; the unmatched population is Group 5 in Case 2; Case 3 source G1-G2 vs target G3-G5. Levels (cumulative): L0 no
    technical difference; L1 target library size x 0.5 (median nCount target / source 0.50); L2 + Splatter dropout on both
    sides (0.48); L3 + source / target batch effect (Splatter batch factors); L4 + Group 1 perturbed on the target
    (993 of 10,000 genes); L5 + target proportions 0.40 / 0.25 / 0.15 / 0.12 / 0.08 (source 0.2 each)."""
    import glyphs as g
    from matplotlib.patches import Circle, Rectangle
    x0, y0, x1, y1 = 0.0, 3.62, 3.05, 5.40
    sh.panel("a", x0, y0, x1, y1, "Benchmark design (Splatter, known truth; schematic)")
    ax = sh.ax(0.04, 3.64, 3.00, 1.48); ax.set_xlim(0, 3.00); ax.set_ylim(0, 1.48); fs.blank(ax)
    # ---------------- cases: which groups each side holds; red ring = no counterpart (must be rejected)
    xs0, xt0, dx, r = 0.78, 1.15, 0.066, 0.022
    g.label(ax, xs0 + 2 * dx, 1.40, "Source", color=fs.SRC, size=fs.FS_ANNOT)
    g.label(ax, xt0 + 2 * dx, 1.40, "Target", color=fs.TGT, size=fs.FS_ANNOT)
    cases = [("Case 1", "all shared", [1, 2, 3, 4, 5], [1, 2, 3, 4, 5]),
             ("Case 2", "population lost", [1, 2, 3, 4, 5], [1, 2, 3, 4]),
             ("Case 2", "population emerged", [1, 2, 3, 4], [1, 2, 3, 4, 5]),
             ("Case 3", "none shared", [1, 2], [3, 4, 5])]
    for i, (c, sub, s_, t_) in enumerate(cases):
        y = 1.22 - i * 0.255
        g.label(ax, 0.0, y + 0.05, c, ha="left", size=fs.FS_ANNOT)
        g.label(ax, 0.0, y - 0.065, sub, ha="left", color=fs.INK)
        for x_, mine, other in ((xs0, s_, t_), (xt0, t_, s_)):
            for k in range(1, 6):
                cx = x_ + (k - 1) * dx
                if k in mine:
                    g.cell(ax, cx, y, r, fs.POP[k - 1], nucleus=False)
                    if k not in other:
                        ax.add_patch(Circle((cx, y), r + 0.006, fc="none", ec=fs.REJECT, lw=0.75, zorder=5))
                else:
                    ax.add_patch(Circle((cx, y), r, fc="white", ec=fs.NEUTRAL, lw=0.5, ls=(0, (1.2, 1.0)), zorder=4))
        if i < 3:
            g.rule(ax, 0.0, 1.47, y - 0.128)
    # group key and the rejection key
    for k in range(5):
        g.cell(ax, 0.03 + k * 0.215, 0.20, 0.022, fs.POP[k], nucleus=False)
        g.label(ax, 0.068 + k * 0.215, 0.20, f"G{k + 1}", ha="left", color=fs.INK)
    g.cell(ax, 0.03, 0.065, 0.022, fs.POP[4], nucleus=False)
    ax.add_patch(Circle((0.03, 0.065), 0.030, fc="none", ec=fs.REJECT, lw=0.8, zorder=5))
    g.label(ax, 0.075, 0.065, "no counterpart: should be rejected", ha="left", color=fs.INK)
    # ---------------- technical levels (cumulative)
    xl, xi, xt = 1.55, 1.79, 1.93
    g.label(ax, xl, 1.40, "Technical levels (cumulative)", ha="left", size=fs.FS_ANNOT)
    rows = [("L0", ["no technical difference"], 1.22), ("L1", ["target depth × 0.5"], 1.045),
            ("L2", ["+ dropout (both sides)"], 0.87), ("L3", ["+ batch effect"], 0.695),
            ("L4", ["+ Group 1 perturbed on the", "target (10% of genes)"], 0.50),
            ("L5", ["+ target proportions", "40 / 25 / 15 / 12 / 8%"], 0.255)]
    l6 = os.environ.get("FIG2_LEVELS") == "L0L6"   # L6 = L5 + one side keeps 0.75 / 0.5 / 0.25 of its cells (2026-12-16)
    if l6:
        rows = [(l, t, yy) for (l, t, _), yy in zip(rows, (1.25, 1.10, 0.95, 0.80, 0.63, 0.43))] + \
               [("L6", ["+ source or target keeps", "75 / 50 / 25% of its cells"], 0.215)]
    s = 0.062
    for l, txt, y in rows:
        g.label(ax, xl, y, l, ha="left", size=fs.FS_ANNOT)
        if l in ("L0", "L1"):
            ht = 2 * s if l == "L0" else s
            ax.add_patch(Rectangle((xi - 0.06, y - s), 0.05, 2 * s, fc=g.tint(fs.SRC, 0.8), ec="none"))
            ax.add_patch(Rectangle((xi + 0.01, y - s), 0.05, ht, fc=g.tint(fs.TGT, 0.8), ec="none"))
            ax.plot([xi - 0.08, xi + 0.08], [y - s, y - s], color=fs.INK, lw=0.45)
        elif l == "L2":
            g.matrix_icon(ax, xi, y, s, fs.TGT, rows=4, cols=5, seed=4, holes=0.4)
        elif l == "L3":
            rng = np.random.default_rng(3)
            ax.scatter(xi - 0.035 + rng.normal(0, 0.016, 10), y + 0.025 + rng.normal(0, 0.016, 10), s=2.2, color=fs.SRC, lw=0)
            ax.scatter(xi + 0.035 + rng.normal(0, 0.016, 10), y - 0.025 + rng.normal(0, 0.016, 10), s=2.2, color=fs.TGT, lw=0)
        elif l == "L4":
            g.cell(ax, xi - 0.045, y, 0.026, fs.POP[0], nucleus=False)
            g.arrow(ax, xi - 0.012, y, xi + 0.022, y, color=fs.POP[0], lw=0.6, ms=4)
            g.cell(ax, xi + 0.055, y, 0.026, fs.POP[0], nucleus=False)
        elif l == "L6":   # one side with fewer cells: dots, source full, target a quarter (one of the six L6 levels)
            for k in range(4):
                for r_ in range(2):
                    ax.scatter(xi - 0.075 + 0.022 * k, y + 0.03 - 0.06 * r_, s=2.4, color=fs.SRC, lw=0)
            ax.scatter(xi + 0.06, y + 0.0, s=2.4, color=fs.TGT, lw=0)
            ax.scatter(xi + 0.04, y + 0.0, s=2.4, color=fs.TGT, lw=0)
        else:   # proportions to scale: source 0.2 each (top), target 0.40 / 0.25 / 0.15 / 0.12 / 0.08 (bottom)
            for row_y, props, col in ((y + 0.045, [0.2] * 5, fs.SRC), (y - 0.045, [0.40, 0.25, 0.15, 0.12, 0.08], fs.TGT)):
                ax.plot([xi - 0.118, xi - 0.118], [row_y - 0.026, row_y + 0.026], color=col, lw=1.4, solid_capstyle="butt")
                xx = xi - 0.08
                for k, f in enumerate(props):
                    ax.add_patch(Rectangle((xx, row_y - 0.026), 0.16 * f, 0.052, fc=fs.POP[k], ec="white", lw=0.3)); xx += 0.16 * f
        lead = fs.FS_ANNOT * 1.32 / 72
        for j, line in enumerate(txt):
            g.label(ax, xt, y + (len(txt) - 1) * lead / 2 - j * lead, line, ha="left")
    g.label(ax, 3.00, 0.065, "5,000 cells/side to L5; 3 simulations/level" if l6 else
            "5,000 cells per side, 3 simulations per level", ha="right", color=fs.INK)


def panel_b(sh, b, ref):
    x0, y0, x1, y1 = 3.15, 3.62, 7.20, 5.40
    sh.panel("b", x0, y0, x1, y1, "Rejection of unmatched populations (N = 5,000, main configuration)")
    x = np.arange(len(LV))
    ax = sh.ax(3.58, 3.92, 1.95, 0.86); fs.tidy(ax)
    rf = ref.groupby(["level", "case"]).reject_all_f1.mean().unstack().reindex(LV)
    for case, col in (("population_lost", fs.SRC), ("population_emerged", fs.TGT)):
        ax.plot(x, rf[case], color=col, lw=0.6, ls=":", zorder=1)
    for v in (UOTV, BOTV):
        for lab, col in (("lost_F1_source", fs.SRC), ("emerged_F1_target", fs.TGT)):
            vline(ax, x, b[(b.method == v) & (b.readout == lab)].set_index("level").reindex(LV), col, v)
    ax.set_xticks(x); ax.set_xticklabels(LVS); ax.set_ylim(0, 1.04); ax.set_yticks([0, 0.5, 1.0])
    ax.set_ylabel("Rejection F1"); ax.set_xlabel("Technical level")
    ax.set_title("Population without a counterpart", pad=2)
    ax2 = sh.ax(6.02, 3.92, 1.10, 0.86); fs.tidy(ax2)
    for v in (UOTV, BOTV):
        for lab, col in (("allshared_FRR_source", fs.SRC), ("allshared_FRR_target", fs.TGT)):
            vline(ax2, x, b[(b.method == v) & (b.readout == lab)].set_index("level").reindex(LV), col, v, lw=0.9)
    ax2.set_xticks(x); ax2.set_xticklabels(LVS); ax2.set_ylim(0, 0.36); ax2.set_yticks([0, 0.1, 0.2, 0.3])
    ax2.set_ylabel("False rejection rate"); ax2.set_xlabel("Technical level")
    ax2.set_title("All populations shared", pad=2)
    h = [Line2D([], [], color=fs.SRC, lw=1.0, label="lost population (source side)"),
         Line2D([], [], color=fs.TGT, lw=1.0, label="emerged population (target side)"),
         Line2D([], [], color=fs.INK, lw=1.0, marker="D", ms=MS, label=UOTV),
         Line2D([], [], color=fs.INK, lw=1.0, ls=(0, (3.0, 1.6)), marker="D", ms=MS, mfc="white", label=BOTV),
         Line2D([], [], color=fs.INK, lw=0.6, ls=":", label="reject-all reference")]
    sh.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(3.40 / sh.W, 5.27 / sh.H), ncol=3, frameon=False,
                  handlelength=1.9, columnspacing=1.0, handletextpad=0.4, fontsize=fs.FS_LEGEND - 0.4)


def panel_c(sh, cc):
    x0, y0, x1, y1 = 0.0, 1.80, 4.15, 3.56
    sh.panel("c", x0, y0, x1, y1, "Matching accuracy on retained cells (same cost, five solvers)")
    x = np.arange(len(LV))
    order = ["Exact BOT", "BOT (entropic)", "UOT (entropic)", BOTV, UOTV]
    for k, (case, title) in enumerate((("population_lost", "Population lost"), ("population_emerged", "Population emerged"))):
        ax = sh.ax(0.46 + k * 1.86, 2.10, 1.55, 0.95); fs.tidy(ax)
        for mth in order:
            g = cc[(cc.case == case) & (cc.method == mth)].set_index("level").reindex(LV)
            if mth in (UOTV, BOTV):
                vline(ax, x, g, MCOL[mth], mth, lw=1.15)
            else:
                ax.errorbar(x, g["mean"], yerr=g["std"].fillna(0), color=MCOL[mth], lw=0.9, marker="o", ms=2.2,
                            elinewidth=0.6, capsize=1.0, zorder=2)
        ax.set_xticks(x); ax.set_xticklabels(LVS); ax.set_ylim(0.6, 1.0); ax.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0])
        ax.set_xlabel("Technical level"); ax.set_title(title, pad=2)
        if k == 0:
            ax.set_ylabel("Correct-group share")
    h = [Line2D([], [], color=MCOL[m_], lw=1.0, marker="o", ms=2.2, label=m_) for m_ in order[:3]] + \
        [Line2D([], [], color=MCOL[UOTV], lw=1.15, marker="D", ms=MS, label=UOTV),
         Line2D([], [], color=MCOL[BOTV], lw=1.15, ls=(0, (3.0, 1.6)), marker="D", ms=MS, mfc="white", label=BOTV)]
    sh.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.30 / sh.W, 3.36 / sh.H), ncol=5, frameon=False,
                  handlelength=1.6, columnspacing=0.8, handletextpad=0.35, fontsize=fs.FS_LEGEND - 0.4)


def panel_d(sh, d):
    x0, y0, x1, y1 = 4.25, 1.80, 7.20, 3.56
    sh.panel("d", x0, y0, x1, y1, "No population shared: mass matched to a wrong group")
    order = ["Exact BOT", "BOT (entropic)", "UOT (entropic)", BOTV, UOTV, "WOT", "moscot balanced", "moscot temporal",
             "moscot unbalanced", "CINEMA-OT tutorial", "CINEMA-OT default"]
    d = d.set_index("method").reindex(order)
    ax = sh.ax(5.70, 1.98, 1.30, 1.30); fs.tidy(ax)
    y = np.arange(len(order))
    cols = [MCOL.get(m_, fs.NEUTRAL) for m_ in order]
    hatch = ["////" if m_ == BOTV else "" for m_ in order]
    for yi, (m_, r) in enumerate(d.iterrows()):
        ax.barh(yi, r["mean"], height=0.62, color="white" if m_ == BOTV else cols[yi], edgecolor=cols[yi], lw=0.7,
                hatch=hatch[yi])
        lab = f"{r['mean']:.2f}" if r["mean"] >= 0.005 else "0"
        ax.text(r["mean"] + 0.03, yi, lab, va="center", ha="left", fontsize=fs.FS_ANNOT - 0.3, color=fs.INK)
    names = [m_ + (f" ({int(d.loc[m_, 'count'])}/15)" if d.loc[m_, "failed_rows"] else "") for m_ in order]
    ax.set_yticks(y); ax.set_yticklabels(names, fontsize=fs.FS_TICK - 0.4); ax.invert_yaxis()
    ax.set_xlim(0, 1.18); ax.set_xticks([0, 0.5, 1.0]); ax.set_xlabel("Wrong-group mass (of total 1)")
    ax.axhline(4.5, color=fs.GUIDE, lw=0.6, zorder=0)


def panel_e(sh, ev):
    x0, y0, x1, y1 = 0.0, 0.0, 4.00, 1.74
    sh.panel("e", x0, y0, x1, y1, "Accuracy with an unmatched population vs depth preference")
    ax = sh.ax(0.46, 0.34, 3.30, 1.08); fs.tidy(ax)
    ev = ev.set_index("method")
    for m_, r in ev.iterrows():
        col = MCOL.get(m_, fs.NEUTRAL)
        gate = m_ in (UOTV, BOTV)
        ax.plot([r.dep_min, r.dep_max], [r.acc_mean, r.acc_mean], color=col, lw=0.6, alpha=0.8, zorder=1)
        ax.plot([r.dep_mean, r.dep_mean], [r.acc_min, r.acc_max], color=col, lw=0.6, alpha=0.8, zorder=1)
        ax.plot(r.dep_mean, r.acc_mean, marker="D" if gate else "o", ms=3.4 if gate else 3.0, color=col,
                mfc="white" if m_ == BOTV else col, mec=col, mew=0.8, ls="none", zorder=4)
    # label positions (data units) chosen so no two labels or a label and a point overlap; thin leader where offset
    pos = {UOTV: (0.115, 0.995, "left"), BOTV: (0.115, 0.905, "left"), "moscot unbalanced": (0.60, 0.985, "right"),
           "WOT": (0.035, 0.875, "left"), "UOT (entropic)": (0.115, 0.825, "left"), "BOT (entropic)": (0.115, 0.735, "left"),
           "Exact BOT": (0.285, 0.82, "left"), "moscot temporal": (0.727, 0.865, "center"), "moscot balanced": (0.67, 0.715, "center"),
           "CINEMA-OT tutorial": (0.365, 0.645, "left"), "CINEMA-OT default": (0.095, 0.26, "left")}
    for m_, r in ev.iterrows():
        tx, ty, ha = pos.get(m_, (r.dep_mean + 0.012, r.acc_mean, "left"))
        ax.text(tx, ty, m_, fontsize=fs.FS_ANNOT - 0.4, color=fs.INK, ha=ha, va="center", zorder=5)
        lx = tx - 0.006 if ha == "left" else (tx + 0.006 if ha == "right" else tx)
        if abs(ty - r.acc_mean) > 0.02 or abs(lx - r.dep_mean) > 0.03:
            ly = ty - 0.018 * np.sign(ty - r.acc_mean) if ha == "center" else ty
            ax.plot([r.dep_mean, lx], [r.acc_mean, ly], color=fs.RULE, lw=0.35, zorder=2)
    ax.set_xlim(-0.03, 0.85); ax.set_ylim(0.2, 1.03); ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8]); ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Within-group depth correlation"); ax.set_ylabel("Correct-group share")


def panel_f(sh, fdat):
    x0, y0, x1, y1 = 4.10, 0.0, 7.20, 1.74
    sh.panel("f", x0, y0, x1, y1, "Failure: target uniformly 10x shallower, all shared")
    x = np.arange(len(LV))
    ax = sh.ax(4.62, 0.34, 1.50, 1.06); fs.tidy(ax)
    for v in (UOTV, BOTV):
        for side, col in (("source", fs.SRC), ("target", fs.TGT)):
            vline(ax, x, fdat[(fdat.method == v) & (fdat.side == side)].set_index("level").reindex(LV), col, v, lw=1.0)
    ax.set_xticks(x); ax.set_xticklabels(LVS); ax.set_ylim(0, 1.04); ax.set_yticks([0, 0.5, 1.0])
    ax.set_xlabel("Technical level"); ax.set_ylabel("Shared cells rejected")
    h = [Line2D([], [], color=fs.SRC, lw=1.0, label="source side"), Line2D([], [], color=fs.TGT, lw=1.0, label="target side"),
         Line2D([], [], color=fs.INK, lw=1.0, marker="D", ms=MS, label="UOT version"),
         Line2D([], [], color=fs.INK, lw=1.0, ls=(0, (3.0, 1.6)), marker="D", ms=MS, mfc="white", label="BOT version")]
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(1.03, 1.0), frameon=False, handlelength=1.8,
              fontsize=fs.FS_LEGEND - 0.4, handletextpad=0.4)


# -------------------------------------------------------------------------------------------------------- captions
def write_text(b, ref, cc, d, ev, fdat):
    def bv(v, lab, lv):
        r = b[(b.method == v) & (b.readout == lab) & (b.level == lv)].iloc[0]
        return f"{r['mean']:.3f} ± {r['std']:.3f}"
    cap = f"""# Figure 2 (v2). Splatter benchmark, N = 5,000 cells per side: matching and rejection

Splatter simulations with known truth (5 populations; 5,000 cells per side; 3 independent simulations per level).
Levels add technical effects cumulatively: L0 none, L1 target depth x 0.5, L2 + dropout, L3 + batch, L4 + perturbation,
L5 + unequal target proportions. All panels use the main configuration (C1, `ranknm256-midrank|none|scale|cos|pca50`,
frozen calibration v3, M4-E, acceptance 0.99) except the external methods in d / e, which use their authors'
preprocessing and settings. ConfidenceOT has two versions, shown separately: ConfidenceOT-UOT (unbalanced backbone; solid
lines, filled diamonds; the main version) and ConfidenceOT-BOT (balanced backbone; dashed lines, open diamonds). Means
± SD over the 3 simulations unless stated.

**a**, Benchmark design (schematic). Five Splatter groups (G1-G5), 10,000 genes, 5,000 cells per side, 3 independent
simulations per level. Cases: all populations shared; G5 lost from the target (G5 source cells have no counterpart) or
emerged in the target (G5 target cells have no counterpart); no population shared (source G1-G2, target G3-G5). Red
rings mark the cells without a counterpart, the positives of the rejection F1 in b. Technical levels are cumulative: L0
no technical difference; L1 target library size halved (median nCount target / source 0.50); L2 + Splatter dropout on
both sides (0.48); L3 + a source / target batch effect (Splatter batch factors); L4 + Group 1 perturbed on the target
(993 of 10,000 genes); L5 + target group proportions 0.40 / 0.25 / 0.15 / 0.12 / 0.08 (icon to scale; top bar source,
0.2 each; bottom bar target), so the emerged G5 is 8% of the target at L5.

**b**, Left: Rejection F1 for the population without a counterpart: lost population on the source side (blue) and
emerged population on the target side (orange). F1 is computed per fit on the side holding that population (PLAN
definition, effective readout). Dotted lines: F1 of rejecting the whole side (reference). ConfidenceOT-UOT lost /
emerged F1 at L1 {bv(UOTV, 'lost_F1_source', 'L1_depth')} / {bv(UOTV, 'emerged_F1_target', 'L1_depth')}, at L5
{bv(UOTV, 'lost_F1_source', 'L5_batch_perturb_imbalance')} / {bv(UOTV, 'emerged_F1_target', 'L5_batch_perturb_imbalance')};
ConfidenceOT-BOT at L5 {bv(BOTV, 'lost_F1_source', 'L5_batch_perturb_imbalance')} /
{bv(BOTV, 'emerged_F1_target', 'L5_batch_perturb_imbalance')}. Right: false rejection rate when every population is
shared (F1 is undefined there), per side. Gate-free OT and the external methods output no rejection decision and have
no F1.

**c**, Correct-group share of the matched mass on the support each method keeps: the whole coupling for exact balanced
OT (ε = 0), entropic balanced OT (BOT) and entropic unbalanced OT (UOT); retained x retained cells for the two
ConfidenceOT versions (the uniform mass on rejected rows is not counted). Same cost and ε = 0.1 for all entropic
solvers. Balanced plans must place the lost or emerged population's mass on other groups, which caps them near 0.8.

**d**, No population shared (Case 3, L1-L5, 15 fits per method): different-group mass as a share of the uniform total
(for ConfidenceOT, the false asserted mass on retained x retained). Bars: mean. CINEMA-OT tutorial: 5 of 15 units; on the
other 10 its package solver returned NaN (numerical failure). moscot unbalanced and UOT transport only part of the mass.

**e**, Each method's mean over L1-L5 of the correct-group share with one population unmatched (both Case 2 directions;
y) against its within-group depth correlation (coupling-weighted correlation of log nCount between matched cells of the
same group; x). Lines: range of the level means. ConfidenceOT values from retained x retained (60 units). moscot
unbalanced transports {ev.set_index('method').loc['moscot unbalanced', 'transported_mass_mean']:.2f} of the mass on
average; UOT {ev.set_index('method').loc['UOT (entropic)', 'transported_mass_mean']:.2f}. Depth correlation among
equivalent partners is not a mismatch (correctness is the y axis).

**f**, Failure mode: the whole target thinned to 10% of its counts with every population shared (S2b global arm,
f = 0.1). Fraction of shared cells rejected by the gate, source (blue) and target (orange). From L1 on (target depth
about 1/20 of the source) both versions reject 0.90-1.00 of the source although every cell has a counterpart. From L3
on the source is rejected entirely and the target keeps its cells, which then have no partner (asserted mass 0). At L0
(10-fold gap only) the source is kept and about 0.16 of the target is rejected.

Data: `out/Figure2_v2/data/`. Sources and code: `sources.md`.
"""
    (OUT / "caption.md").write_text(cap, encoding="utf-8")
    src = """# Figure 2 (v2) sources

| Panel | File (results/ot_depth_benchmark_20261117/n5000_tacc_20261130/) | Columns / filter | Built by |
|---|---|---|---|
| b | tables/F1_BY_SCENARIO_per_fit.tsv; TRANSITIONS_n5000.tsv | cost C1; f1_source (population_lost), f1_target (population_emerged), frr_source / frr_target (all_shared); reject-all from group shares | f1_by_scenario_n5000.py |
| c | tables/COMPARE_ALL_long.tsv | methods Exact BOT, BOT, UOT, ConfidenceOT-BOT/-UOT (C1); correct_share; population_lost / emerged | compare_all_methods_n5000.py |
| d | tables/COMPARE_ALL_long.tsv | populations_disjoint, L1-L5; wrong_mass; flag | compare_all_methods_n5000.py |
| e | tables/COMPARE_ALL_long.tsv; METRICS_n5000.tsv; METRICS_ext.tsv; confidenceot_ext/CONFIDENCEOT_C1_EXT_METRICS.tsv | Case 2, L1-L5; correct_share; depth_corr_count_within (gate-free, external), retained_depth_corr_count_within (ConfidenceOT) | summarize_n5000.py, score_confidenceot_ext.py |
| f | METRICS_n5000.tsv | stage s2, arm global, f 0.1, cost C1, confidenceot / confidenceot_bot; rejected_fraction_shared_{source,target} | run_splatter.py (TACC job 1176013) |

Code: report_20261118/fig2_v2_n5000.py. Repository commits of the inputs: 4277eb8, daa6760, 18e6cfe. Panel a is the v1
schematic (fig2_splatter.panel_a).
"""
    (OUT / "sources.md").write_text(src, encoding="utf-8")


def main():
    fs.apply()
    b, ref, cc, d, ev, fdat = load()
    sh = fs.Sheet(7.2, 5.4, "Figure2_v2")
    panel_a(sh)
    panel_b(sh, b, ref); panel_c(sh, cc); panel_d(sh, d); panel_e(sh, ev); panel_f(sh, fdat)
    sh.save()
    write_text(b, ref, cc, d, ev, fdat)


if __name__ == "__main__":
    main()

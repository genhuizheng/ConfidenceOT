"""Figures of the Splatter N = 5,000 results (user request 2026-11-30): one panel per file (PNG, PDF, SVG), nbt style.

    python ot_depth_benchmark_20261117/fig_n5000.py

Inputs: n5000_tacc_20261130/{METRICS,TRANSITIONS}_n5000.tsv (summarize_n5000.py), the local N = 200 metrics (the final
runs: splatter/, splatter_s2b/ rerun, splatter_best/, splatter_cotbot/; no coupling file is read, so the invalidated
N = 200 S1 couplings play no part), METRICS_ext.tsv (external methods) and, when present,
confidenceot_ext/CONFIDENCEOT_C1_EXT_METRICS.tsv (score_confidenceot_ext.py).
Matching readout: correct_mass for the coupling solvers; for ConfidenceOT the correct share on retained x retained
(1 - false_asserted_share), never its full coupling (uniform mass on rejected rows). Means over replicates, error bars SEM.
Writes n5000_tacc_20261130/figures/.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "realdata_benchmark" / "v3_grid" / "figures"))
import nbt_style as ns  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import summarize_n5000 as sm  # noqa: E402

R = sm.R
FIG = R / "figures"
SOLV = ["emd", "sinkhorn", "uot", "partial", "confidenceot", "confidenceot_bot"]
LABEL = {"independent": "Independent", "emd": "Exact BOT", "sinkhorn": "BOT (entropic)", "uot": "UOT (entropic)",
         "partial": "Partial OT (m 0.8)", "confidenceot": "ConfidenceOT-UOT", "confidenceot_bot": "ConfidenceOT-BOT"}
FIVE = ["emd", "sinkhorn", "uot", "confidenceot_bot", "confidenceot"]
FIVENAME = {"emd": "Exact BOT", "sinkhorn": "BOT (entropic)", "uot": "UOT (entropic)", "confidenceot_bot": "ConfidenceOT-BOT",
            "confidenceot": "ConfidenceOT-UOT"}
VARIANT = {"confidenceot": "ConfidenceOT-UOT", "confidenceot_bot": "ConfidenceOT-BOT"}
COL = {"independent": ns.NEUTRAL, "emd": "#37536B", "sinkhorn": "#6E8E7D", "uot": "#B4702A", "partial": "#7D3C98",
       "confidenceot": "#C0392B", "confidenceot_bot": "#E8968A"}
COSTS = ["C1", "C2", "C3", "C4"]
COSTNAME = {"C1": "C1 rank-cosine (main)", "C2": "C2 log1p-PCA sqeuc", "C3": "C3 rank512 cosine", "C4": "C4 logCPM cosine"}
LV = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"]
LVS = {"L0_matched": "L0", "L1_depth": "L1", "L2_depth_dropout": "L2", "L3_batch": "L3", "L4_batch_perturb": "L4",
       "L5_batch_perturb_imbalance": "L5", "A4_perturb_only": "A4", "A5_imbalance_only": "A5"}
LV_ALL = LV + ["A4_perturb_only", "A5_imbalance_only"]
GATE = ("confidenceot", "confidenceot_bot")


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def matching(m: pd.DataFrame) -> pd.Series:
    """correct_mass, or the retained-block correct share for the gate methods."""
    return np.where(m.solver.isin(GATE), 1 - m.false_asserted_share, m.correct_mass)


def legend(solvers, name, extra=()):
    fig, ax = plt.subplots(figsize=(1.7, 0.2 + 0.13 * (len(solvers) + len(extra))))
    for s in solvers:
        ax.plot([], [], color=COL[s], lw=1.0, marker="o", ms=2.6, label=LABEL[s])
    for lab, kw in extra:
        ax.plot([], [], label=lab, **kw)
    ax.legend(frameon=False, loc="center"); ax.axis("off")
    save(fig, name)


# ------------------------------------------------------------------------------------------- A: N = 200 vs N = 5,000
def size_scatter(d, x, y, title, name, xlab, ylab, lim=(0, 1)):
    fig, ax = plt.subplots(figsize=(1.95, 1.95))
    ax.plot(lim, lim, **ns.REF_KW, zorder=1)
    for s in SOLV:
        e = d[d.solver == s]
        ax.scatter(e[x], e[y], s=7, color=COL[s], lw=0, alpha=0.85, zorder=2)
    ax.set_xlim(*lim); ax.set_ylim(*lim); ax.set_xlabel(xlab); ax.set_ylabel(ylab); ax.set_title(title)
    ns.tidy(ax); save(fig, name)


def panels_size(m5, m2):
    k = ["level", "case", "cost", "solver"]
    a = m5[m5.stage == "s1"].assign(match=lambda d: matching(d)).groupby(k)[["match", "depth_corr_count_within"]].mean()
    b = m2[m2.stage == "s1"].assign(match=lambda d: matching(d)).groupby(k)[["match", "depth_corr_count_within"]].mean()
    j = a.join(b, rsuffix="_200", how="inner").reset_index()
    sh = j[j.case == "all_shared"]
    size_scatter(sh, "match_200", "match", "Native, all populations shared", "A1_size_matching_all_shared",
                 "Correct matching, N = 200", "Correct matching, N = 5,000")
    size_scatter(sh, "depth_corr_count_within_200", "depth_corr_count_within", "Native, all populations shared",
                 "A2_size_within_depth_corr", "Within-group depth corr., N = 200", "Within-group depth corr., N = 5,000",
                 lim=(-0.05, 0.65))
    # S2 / S2b conflict arm: Group1/2 correct share (coupling solvers; the gate is read in panels D)
    t5 = pd.read_csv(R / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False)
    _, t2 = sm.n200()
    kk = ["level", "arm", "f", "cost", "solver"]
    s5 = sm.shares(t5[t5.stage == "s2"], ["replicate"] + kk).groupby(kk).correct.mean()
    s2 = sm.shares(t2, ["replicate"] + kk).groupby(kk).correct.mean()
    c = pd.concat([s5.rename("n5000"), s2.rename("n200")], axis=1).dropna().reset_index()
    c = c[(c.arm == "conflict") & ~c.solver.isin(GATE + ("independent",))]
    fig, ax = plt.subplots(figsize=(1.95, 1.95))
    ax.plot((0, 1), (0, 1), **ns.REF_KW, zorder=1)
    for s in ["emd", "sinkhorn", "uot", "partial"]:
        e = c[c.solver == s]
        ax.scatter(e.n200, e.n5000, s=5, color=COL[s], lw=0, alpha=0.8, zorder=2)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xlabel("Group1/2 correct share, N = 200"); ax.set_ylabel("Group1/2 correct share, N = 5,000")
    ax.set_title("Conflict arm, every level, f and cost"); ns.tidy(ax); save(fig, "A3_size_conflict_correct")
    return j


# ------------------------------------------------------------------------------- B: balanced vs UOT across L0-L5
def per_rep_s2_correct(t5):
    kk = ["replicate", "level", "arm", "f", "cost", "solver"]
    return sm.shares(t5[t5.stage == "s2"], kk)


def ceiling(t5) -> pd.Series:
    """Per level: the largest correct-group mass a balanced plan can carry, sum_g min(a_g, b_g), from the group
    proportions (marginals of the independent coupling, S1 all_shared), mean over replicates."""
    t = t5[(t5.stage == "s1") & (t5.case == "all_shared") & (t5.solver == "independent") & (t5.cost == "C1")]
    out = {}
    for (lv, rep), d in t.groupby(["level", "replicate"]):
        a = d.groupby("source_group").mass.sum(); b = d.groupby("target_group").mass.sum()
        out[(lv, rep)] = pd.concat([a / a.sum(), b / b.sum()], axis=1).min(1).sum()
    return pd.Series(out).groupby(level=0).mean()


def level_lines(d, y, title, name, ylab, solvers=("sinkhorn", "uot"), ylim=(0, 1.02), ref=None, cap=None):
    fig, ax = plt.subplots(figsize=(2.1, 1.75))
    x = np.arange(len(LV))
    if cap is not None:
        ax.plot(x, cap.reindex(LV).values, color=ns.RULE, ls=":", lw=ns.LW_REF, zorder=1)
    for s in solvers:
        e = d[d.solver == s].groupby("level")[y].agg(["mean", "sem"]).reindex(LV)
        ax.errorbar(x, e["mean"], yerr=e["sem"].fillna(0), color=COL[s], lw=ns.LW_MAIN, marker="o", ms=2.6, capsize=1.2,
                    elinewidth=ns.LW_ERR)
    if ref is not None:
        ax.axhline(ref, **ns.REF_KW)
    ax.set_xticks(x); ax.set_xticklabels([LVS[v] for v in LV]); ax.set_ylim(*ylim)
    ax.set_xlabel("Simulation level"); ax.set_ylabel(ylab); ax.set_title(title)
    ns.tidy(ax); save(fig, name)


def panels_bal_uot(m5, t5):
    s1 = m5[(m5.stage == "s1") & (m5.case == "all_shared")]
    sh = per_rep_s2_correct(t5)
    cap = ceiling(t5)
    for c in COSTS:
        level_lines(s1[s1.cost == c], "correct_mass", f"Native, all shared: {COSTNAME[c]}", f"B1_native_bal_vs_uot_{c}",
                    "Correct matching mass", ref=0.2, cap=cap, solvers=("emd", "sinkhorn", "uot", "partial"))
        for arm in ("conflict", "aligned"):
            d = sh[(sh.arm == arm) & (sh.f == 0.1) & (sh.cost == c)]
            level_lines(d, "correct", f"{arm.capitalize()} arm, f = 0.1: {COSTNAME[c]}", f"B2_{arm}_f0.1_bal_vs_uot_{c}",
                        "Group1/2 correct share", ref=0.2)
    # population imbalance: UOT minus entropic balanced, native all_shared, every level incl. A4 / A5
    p = s1[s1.solver.isin(["sinkhorn", "uot"])].pivot_table(index=["level", "replicate", "cost"], columns="solver",
                                                           values="correct_mass").reset_index()
    p["diff"] = p.uot - p.sinkhorn
    fig, ax = plt.subplots(figsize=(2.3, 1.75))
    x = np.arange(len(LV_ALL)); w = 0.2
    for i, c in enumerate(COSTS):
        e = p[p.cost == c].groupby("level")["diff"].agg(["mean", "sem"]).reindex(LV_ALL)
        ax.bar(x + (i - 1.5) * w, e["mean"], w, yerr=e["sem"].fillna(0), color=ns.COMPARATOR[list(ns.COMPARATOR)[i]],
               error_kw=dict(lw=ns.LW_ERR, capsize=1.0), label=c)
    ax.axhline(0, **ns.REF_KW)
    ax.set_xticks(x); ax.set_xticklabels([LVS[v] for v in LV_ALL])
    ax.set_xlabel("Simulation level"); ax.set_ylabel("UOT minus balanced, correct mass")
    ax.set_title("Native, all shared"); ax.legend(frameon=False, ncol=4, loc="lower left", handlelength=0.8, columnspacing=0.6)
    ns.tidy(ax); save(fig, "B3_native_uot_minus_balanced")


# ------------------------------------------------------------- C: matching accuracy vs within-group depth correlation
def panels_acc_depth(m5):
    """Native all shared: matching accuracy on the retained support vs the depth correlation on the same support (all
    pairs; in these units depth is independent of group, so it equals the within-group value of the gate-free solvers to
    0.01), five methods incl. both ConfidenceOT variants and partial OT."""
    s1 = m5[(m5.stage == "s1") & (m5.case == "all_shared") & m5.solver.isin(FIVE + ["partial"])].copy()
    s1["acc"] = matching(s1)
    s1["dc"] = np.where(s1.solver.isin(GATE), s1.asserted_depth_corr_count, s1.depth_corr_count)
    g = s1.groupby(["level", "cost", "solver"])[["acc", "dc"]].mean().reset_index()
    for c in COSTS:
        d = g[g.cost == c]
        fig, ax = plt.subplots(figsize=(1.95, 1.85))
        for s in FIVE + ["partial"]:
            e = d[d.solver == s]
            ax.scatter(e.dc, e.acc, s=9, color=COL[s], lw=0, zorder=2, marker="D" if s in GATE else "o")
        ax.set_xlim(-0.05, 0.65); ax.set_ylim(0.6, 1.01)
        ax.set_xlabel("Depth correlation on retained support"); ax.set_ylabel("Matching accuracy (retained support)")
        ax.set_title(f"{COSTNAME[c]}, 8 levels"); ns.tidy(ax); save(fig, f"C_accuracy_vs_depth_corr_{c}")


# -------------------------------------------------------------------- D: ConfidenceOT rejection, success and failure
def heat(M, title, name, truth_row=None, clabel="Rejected fraction"):
    fig, ax = plt.subplots(figsize=(0.36 * M.shape[1] + 1.2, 0.22 * M.shape[0] + 0.95))
    im = ax.imshow(M.values.astype(float), aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=45, ha="right")
    ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index)
    for i in range(M.shape[0]):
        for jx in range(M.shape[1]):
            v = M.values[i, jx]
            if np.isfinite(v):
                r_, g_, b_, _ = im.cmap(im.norm(v))
                ax.text(jx, i, f"{v:.2f}", ha="center", va="center", fontsize=ns.FS_ANNOT,
                        color="white" if 0.299 * r_ + 0.587 * g_ + 0.114 * b_ < 0.5 else ns.INK)
    if truth_row is not None:
        sec = ax.secondary_xaxis("top"); sec.set_xticks(range(M.shape[1])); sec.set_xticklabels(truth_row)
        sec.tick_params(length=0); sec.set_xlabel("Ground truth (1 = should reject)")
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label(clabel); cb.outline.set_linewidth(ns.LW_AXIS)
    ax.set_title(title, pad=16 if truth_row is not None else 4)
    save(fig, name)


def panels_gate(m5):
    """Both ConfidenceOT variants, each in its own files (suffix _COT-UOT / _COT-BOT); one quantity per heatmap: the
    rejected fraction, with the ground truth (1 = should reject, 0 = shared) above each column."""
    for sv, tag in (("confidenceot", "COT-UOT"), ("confidenceot_bot", "COT-BOT")):
        vn = VARIANT[sv]
        s1 = m5[(m5.stage == "s1") & (m5.solver == sv)]
        for case, side in (("population_lost", "source"), ("population_emerged", "target")):
            d = s1[s1.case == case].groupby(["level", "cost"])[[f"rejected_fraction_unmatched_{side}", f"rejected_fraction_shared_{side}"]].mean()
            M = pd.concat({"unmatched": d[f"rejected_fraction_unmatched_{side}"].unstack(),
                           "shared": d[f"rejected_fraction_shared_{side}"].unstack()}, axis=1)
            M = M.swaplevel(axis=1)[[(c, k) for c in COSTS for k in ("unmatched", "shared")]].reindex(LV_ALL)
            M.columns = [f"{c} {k}" for c, k in M.columns]; M.index = [LVS[v] for v in M.index]
            heat(M, f"{vn}, {case.replace('_', ' ')}, {side}", f"D1_gate_{case}_{side}_{tag}", truth_row=["1", "0"] * len(COSTS))
        a_ = s1[s1.case == "all_shared"].copy()
        a_["rej"] = a_[["rejected_fraction_shared_source", "rejected_fraction_shared_target"]].mean(1)
        M = a_.groupby(["level", "cost"]).rej.mean().unstack()[COSTS].reindex(LV_ALL); M.index = [LVS[v] for v in M.index]
        heat(M, f"{vn}, all shared, both sides", f"D2_gate_all_shared_{tag}", truth_row=["0"] * len(COSTS))
        s2 = m5[(m5.stage == "s2") & (m5.solver == sv)]
        g = s2[(s2.arm == "global") & (s2.f == 0.1)].groupby(["level", "cost"]).rejected_fraction_shared_source.mean().unstack()[COSTS]
        g = g.reindex(LV_ALL); g.index = [LVS[v] for v in g.index]
        heat(g, f"{vn}, global arm f = 0.1, source", f"D3_gate_global_f0.1_{tag}", truth_row=["0"] * len(COSTS))
        c = s2[(s2.arm == "conflict") & (s2.level == "L0_matched")]
        for side in ("source", "target"):
            M = c.groupby(["f", "cost"])[f"rejected_fraction_shared_{side}"].mean().unstack()[COSTS].sort_index(ascending=False)
            M.index = [f"f = {v:g}" for v in M.index]
            heat(M, f"{vn}, conflict arm L0, shared {side}", f"D4_gate_conflict_L0_{side}_{tag}", truth_row=["0"] * len(COSTS))
    # false asserted share on retained x retained, conflict arm L0, by f: both variants, solid UOT, dashed BOT
    s2 = m5[(m5.stage == "s2") & (m5.arm == "conflict") & (m5.level == "L0_matched")]
    fig, ax = plt.subplots(figsize=(2.1, 1.75))
    for i, cst in enumerate(COSTS):
        for sv, ls in (("confidenceot", "-"), ("confidenceot_bot", "--")):
            e = s2[(s2.cost == cst) & (s2.solver == sv)].groupby("f").false_asserted_share.agg(["mean", "sem"])
            ax.errorbar(e.index, e["mean"], yerr=e["sem"].fillna(0), color=ns.COMPARATOR[list(ns.COMPARATOR)[i]], lw=ns.LW_MAIN,
                        ls=ls, marker="o", ms=2.4, capsize=1.2, elinewidth=ns.LW_ERR,
                        label=f"{cst} {'UOT' if sv == 'confidenceot' else 'BOT'}")
    ax.set_xscale("log"); ax.set_xticks([0.1, 0.25, 0.5, 1.0]); ax.set_xticklabels(["0.1", "0.25", "0.5", "1"]); ax.invert_xaxis()
    ax.set_ylim(0, 0.2); ax.set_xlabel("Thinning factor f"); ax.set_ylabel("False asserted share (retained block)")
    ax.set_title("ConfidenceOT-UOT / -BOT, conflict arm L0"); ax.legend(frameon=False, ncol=2, handlelength=1.4)
    ns.tidy(ax); save(fig, "D5_gate_conflict_false_asserted")


# ------------------------------------------------------------- F: five-way comparison (both ConfidenceOT variants)
def five_lines(fw, y, title, name, ylab, methods=FIVE, ylim=(0, 1.02), ref=None, levels=LV_ALL):
    fig, ax = plt.subplots(figsize=(2.2, 1.75))
    x = np.arange(len(levels))
    for s in methods:
        e = fw[fw.method == FIVENAME[s]].set_index("level")[y].reindex(levels)
        ax.plot(x, e.values, color=COL[s], lw=ns.LW_MAIN, marker="D" if s in GATE else "o", ms=2.6,
                ls="--" if s == "confidenceot_bot" else "-")
    if ref is not None:
        ax.axhline(ref, **ns.REF_KW)
    ax.set_xticks(x); ax.set_xticklabels([LVS[v] for v in levels]); ax.set_ylim(*ylim)
    ax.set_xlabel("Simulation level"); ax.set_ylabel(ylab); ax.set_title(title)
    ns.tidy(ax); save(fig, name)


def panels_five():
    fw = pd.read_csv(R / "tables" / "FIVE_WAY_N5000.tsv", sep="\t")
    for c in COSTS:
        f = fw[fw.cost == c]
        n = f[f.stage == "s1"]
        for case in ("all_shared", "population_lost", "population_emerged"):
            five_lines(n[n.case == case], "matching_accuracy_retained", f"{case.replace('_', ' ')}: {c}",
                       f"F1_matching_retained_{case}_{c}", "Matching accuracy (retained support)", ylim=(0.6, 1.01))
        cf = f[(f.stage == "s2") & (f.arm == "conflict") & (f.f == 0.1)]
        five_lines(cf, "matching_accuracy_retained", f"Conflict arm f = 0.1: {c}", f"F1_matching_retained_conflict_f0.1_{c}",
                   "Matching accuracy (retained support)", ylim=(0.4, 1.01))
        # rejection coverage, the two variants only: recall on the side with the absent population, and false rejection
        for case, side in (("population_lost", "source"), ("population_emerged", "target")):
            d = n[n.case == case]
            fig, ax = plt.subplots(figsize=(2.2, 1.75))
            x = np.arange(len(LV_ALL))
            for sv in ("confidenceot_bot", "confidenceot"):
                e = d[d.method == FIVENAME[sv]].set_index("level").reindex(LV_ALL)
                ls = "--" if sv == "confidenceot_bot" else "-"
                ax.plot(x, e[f"rejection_recall_{side}"], color=COL[sv], lw=ns.LW_MAIN, ls=ls, marker="D", ms=2.6)
                ax.plot(x, e[f"false_rejection_{side}"], color=COL[sv], lw=ns.LW_COMP, ls=ls, marker="o", ms=2.2, mfc="white")
            ax.set_xticks(x); ax.set_xticklabels([LVS[v] for v in LV_ALL]); ax.set_ylim(0, 1.02)
            ax.set_xlabel("Simulation level"); ax.set_ylabel(f"Rejected fraction, {side}")
            ax.set_title(f"{case.replace('_', ' ')}: {c}")
            ns.tidy(ax); save(fig, f"F2_rejection_{case}_{c}")
        a_ = n[n.case == "all_shared"].copy()
        a_["retained_cell_fraction"] = a_[["retained_cell_fraction_source", "retained_cell_fraction_target"]].mean(1)
        five_lines(a_, "retained_cell_fraction", f"All shared, retained cells: {c}", f"F3_retained_fraction_all_shared_{c}",
                   "Retained cell fraction (mean of sides)", ylim=(0.4, 1.02))
        five_lines(a_, "transported_mass", f"All shared, transported mass: {c}", f"F4_transported_mass_all_shared_{c}",
                   "Total transported mass", ylim=(0.4, 1.05))
    fig, ax = plt.subplots(figsize=(1.9, 0.2 + 0.13 * 7))
    for s in FIVE:
        ax.plot([], [], color=COL[s], lw=1.0, marker="D" if s in GATE else "o", ms=2.6,
                ls="--" if s == "confidenceot_bot" else "-", label=FIVENAME[s])
    ax.plot([], [], color=ns.INK, lw=ns.LW_MAIN, marker="D", ms=2.6, label="Rejection recall (F2)")
    ax.plot([], [], color=ns.INK, lw=ns.LW_COMP, marker="o", ms=2.2, mfc="white", label="False rejection (F2)")
    ax.legend(frameon=False, loc="center"); ax.axis("off")
    save(fig, "legend_five_way")


# --------------------------------------------------------------------------------- E: external method comparison
EXT = ["wot", "moscot_bal", "moscot_unbal", "moscot_temporal", "cinemaot_tutorial", "cinemaot_default", "confidenceot_c1_uot",
       "confidenceot_c1_balanced"]
EXTLAB = {"wot": "WOT", "moscot_bal": "moscot balanced", "moscot_unbal": "moscot unbalanced", "moscot_temporal": "moscot temporal",
          "cinemaot_tutorial": "CINEMA-OT tutorial", "cinemaot_default": "CINEMA-OT default", "cinemaotw": "CINEMA-OTW",
          "confidenceot_c1_uot": "ConfidenceOT-UOT (C1)", "confidenceot_c1_balanced": "ConfidenceOT-BOT (C1)"}


def dot_methods(d, y, methods, title, name, xlab, xlim=(0, 1), ref=None):
    fig, ax = plt.subplots(figsize=(2.4, 0.3 + 0.2 * len(methods)))
    lv5 = LV[1:]
    for i, mth in enumerate(methods):
        e = d[d.method == mth]
        v = e.groupby("level")[y].mean().reindex(lv5)
        ax.plot([v.min(), v.max()], [i, i], color=ns.GUIDE, lw=1.6, zorder=1, solid_capstyle="round")
        hi = mth.startswith("confidenceot")
        col = COL["confidenceot"] if mth.endswith("_uot") else COL["confidenceot_bot"] if hi else ns.NEUTRAL
        ax.scatter(v.values, [i] * len(v), s=10 if hi else 7, color=col, lw=0, zorder=2, marker="D" if hi else "o")
        ax.scatter(v.values[-1:], [i], s=12, facecolor="none", edgecolor=ns.INK, lw=0.5, zorder=3)
    if ref is not None:
        ax.axvline(ref, **ns.REF_KW)
    ax.set_yticks(range(len(methods))); ax.set_yticklabels([EXTLAB[m] for m in methods]); ax.invert_yaxis()
    ax.set_xlim(*xlim); ax.set_xlabel(xlab); ax.set_title(title)
    ns.tidy(ax); save(fig, name)


def panels_ext():
    e = pd.read_csv(R / "METRICS_ext.tsv", sep="\t", low_memory=False)
    e = e[e.solver.isna() | (e.solver == e.method)]
    f = R / "confidenceot_ext" / "CONFIDENCEOT_C1_EXT_METRICS.tsv"
    if f.exists():
        c = pd.read_csv(f, sep="\t")
        c["method"] = "confidenceot_c1_" + c.backbone
        c = c.rename(columns={"retained_correct_share": "correct_mass", "retained_depth_corr_count_within": "depth_corr_count_within",
                              "mass_auroc_source": "unmatched_auroc_source", "mass_auroc_target": "unmatched_auroc_target"})
        e = pd.concat([e, c], ignore_index=True)
    meth = [m for m in EXT if m in set(e.method)]
    # mass AUROC is not applicable to balanced plans (every row / column carries its full mass in theory)
    bal_m = ["moscot_bal", "moscot_temporal", "cinemaot_tutorial", "cinemaot_default", "confidenceot_c1_balanced"]
    e.loc[e.method.isin(bal_m), ["unmatched_auroc_source", "unmatched_auroc_target"]] = np.nan
    c1 = e[e.case == "Case1_all_shared"]
    dot_methods(c1, "correct_mass", meth, "All populations shared, L1-L5", "E1_ext_correct", "Correct matching mass", ref=0.2)
    dot_methods(c1, "depth_corr_count_within", meth, "All populations shared, L1-L5", "E2_ext_within_depth_corr",
                "Within-group depth correlation", xlim=(-0.05, 0.85))
    m2 = [m for m in meth + ["cinemaotw"] if m in set(e.method) and m not in bal_m]
    dot_methods(e[e.case == "Case2_source_unmatched"], "unmatched_auroc_source", m2, "Source population unmatched",
                "E3_ext_auroc_source", "Unmatched AUROC (source)", ref=0.5)
    dot_methods(e[e.case == "Case2_target_unmatched"], "unmatched_auroc_target", [m for m in m2 if m != "cinemaotw"],
                "Target population unmatched", "E4_ext_auroc_target", "Unmatched AUROC (target)", ref=0.5)
    if f.exists():
        c = pd.read_csv(f, sep="\t")
        rows = []
        for case, side in (("Case2_source_unmatched", "source"), ("Case2_target_unmatched", "target")):
            for b in ("uot", "balanced"):
                d = c[(c.case == case) & (c.backbone == b)].groupby("level")[[f"rejection_recall_{side}", f"false_rejection_{side}"]].mean()
                vn = "COT-UOT" if b == "uot" else "COT-BOT"
                rows.append(d.rename(columns=lambda x: f"{vn} {side} {'recall' if 'recall' in x else 'false rej.'}"))
        M = pd.concat(rows, axis=1).reindex(LV[1:]); M.index = [LVS[v] for v in M.index]
        heat(M, "ConfidenceOT-UOT and -BOT (C1), 60 units, Case 2", "E5_ext_confidenceot_rejection",
             truth_row=["1", "0"] * (M.shape[1] // 2))


def panels_f1():
    """Primary metric: Case 2 Rejection F1 (effective readout) by level, ConfidenceOT-UOT (solid, main) and
    ConfidenceOT-BOT (dashed), with the protocol's reference reject_all_f1 (dotted); companions Case 1 FRR and Case 3
    recall. One panel per cost family and metric (F1_PRIMARY_C1C3C4.tsv)."""
    f = pd.read_csv(R / "tables" / "F1_PRIMARY_C1C3C4.tsv", sep="\t")
    lv5 = LV[1:]
    x = np.arange(len(lv5))
    for c in ("C1", "C3", "C4"):
        d = f[f.cost == c]
        for y, ylab, ylim in (("case2_f1_eff", "Rejection F1 (Case 2)", (0, 1.02)), ("case1_frr_eff", "False rejection (Case 1)", (0, 0.4)),
                              ("case3_recall_eff", "Unmatched recall (Case 3)", (0, 1.02))):
            fig, ax = plt.subplots(figsize=(2.1, 1.75))
            for sv, name in (("confidenceot", "ConfidenceOT-UOT"), ("confidenceot_bot", "ConfidenceOT-BOT")):
                e = d[d.method == name].set_index("level").reindex(lv5)
                ax.plot(x, e[y], color=COL[sv], lw=ns.LW_MAIN, marker="D", ms=2.8, ls="--" if sv == "confidenceot_bot" else "-")
            if y == "case2_f1_eff":
                ax.plot(x, d[d.method == "ConfidenceOT-UOT"].set_index("level").reindex(lv5).reject_all_f1, color=ns.RULE, ls=":",
                        lw=ns.LW_REF)
            ax.set_xticks(x); ax.set_xticklabels([LVS[v] for v in lv5]); ax.set_ylim(*ylim)
            ax.set_xlabel("Simulation level"); ax.set_ylabel(ylab); ax.set_title(f"{COSTNAME[c]}")
            ns.tidy(ax); save(fig, f"G_{y}_{c}")
    fig, ax = plt.subplots(figsize=(1.9, 0.6))
    ax.plot([], [], color=COL["confidenceot"], lw=1.0, marker="D", ms=2.8, label="ConfidenceOT-UOT (main)")
    ax.plot([], [], color=COL["confidenceot_bot"], lw=1.0, marker="D", ms=2.8, ls="--", label="ConfidenceOT-BOT")
    ax.plot([], [], color=ns.RULE, ls=":", lw=ns.LW_REF, label="Reject-all F1 (reference)")
    ax.legend(frameon=False, loc="center"); ax.axis("off")
    save(fig, "legend_f1")


def main():
    ns.apply()
    panels_f1()
    m5 = pd.read_csv(R / "METRICS_n5000.tsv", sep="\t", low_memory=False)
    t5 = pd.read_csv(R / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False)
    m2, _ = sm.n200()
    panels_size(m5, m2)
    panels_bal_uot(m5, t5)
    panels_acc_depth(m5)
    panels_gate(m5)
    panels_five()
    panels_ext()
    legend(SOLV, "legend_solvers", extra=[("Independent coupling", dict(**ns.REF_KW)),
                                          ("Balanced-plan ceiling", dict(color=ns.RULE, ls=":", lw=ns.LW_REF))])
    print("figures ->", FIG)


if __name__ == "__main__":
    main()

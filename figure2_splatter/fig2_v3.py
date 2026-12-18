"""Figure 2, v3 layout (user plan 2026-12-17): Splatter N = 5,000, L0-L6, read-only on completed results.

    python figure2_splatter/fig2_v3.py [--res DIR] [--cells DIR] [--out DIR]

Order (user plan): a design + methods; b-e the four cross-method grouped bars (unchanged); f cell-level rejection vs
known truth on two predefined full-scale units; g Case 2 Rejection F1 of the predefined primary configuration C1 (both
ConfidenceOT versions, never merged); h C1-C4 representation / cost sensitivity, ConfidenceOT-UOT only.

Inputs:
  RES = results/ot_depth_benchmark_20261117/n5000_l0l6_20261217
    tables/COMPARE_ALL_long.tsv         b-e (fig2_splatter.load_bars_dis)
    tables/F1_BY_SCENARIO_per_fit.tsv   g, h (per-fit Rejection F1, effective readout)
    TRANSITIONS_n5000.tsv               g, h reject-all reference (summarize_n5000.unmatched_share; 2p / (1 + p))
  CELLS = results/ot_depth_benchmark_20261117/figure2_cell_level_20261217/out
    <unit>/cells.tsv   f coordinates (tacc/cell_level_unit.py, TACC job 1245737: UMAP of the recomputed C1 coordinates;
                                        also the grid's stored C1 gate and the refit gate, for the agreement table)
  S1_GATES = .../figure2_cell_level_20261217/s1_gates/s1_L5_rep1_<case>_C1_gates.tsv.gz   f plotted gate: the S1 C1
                                        ConfidenceOT-UOT gate (splatter_n5000 rows, the gate behind panel g), with truth
Writes OUT/Figure2_v3/ and OUT/source_data/.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ap = argparse.ArgumentParser()
ap.add_argument("--res", default=str(ROOT / "results/ot_depth_benchmark_20261117/n5000_l0l6_20261217"))
ap.add_argument("--cells", default=str(ROOT / "results/ot_depth_benchmark_20261117/figure2_cell_level_20261217/out"))
ap.add_argument("--s1-gates", default=str(ROOT / "results/ot_depth_benchmark_20261117/figure2_cell_level_20261217/s1_gates"))
ap.add_argument("--cutoff", default=str(ROOT / "results/ot_depth_benchmark_20261117/cell_mass_cutoff_20261217/CUTOFF_F1_per_fit.tsv"),
                help="fixed-cutoff F1 of the gate-free unbalanced plans (cell_mass_cutoff_20261217/score_cutoff.py)")
ap.add_argument("--out", default=str(HERE / "out_v3_20261217"))
args = ap.parse_args()
os.environ["OTDB_N5000_DIR"] = args.res
os.environ["FIG2_OUT"] = args.out
os.environ["FIG2_LEVELS"] = "L0L6"

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "ot_depth_benchmark_20261117"))
import fig2_splatter as F  # noqa: E402
import summarize_n5000 as sm  # noqa: E402

fs, v2 = F.fs, F.v2
UOTV, BOTV = F.UOTV, F.BOTV
OUT = Path(args.out)
SRC = OUT / "source_data"
CELLS = Path(args.cells)
S1G = Path(args.s1_gates)
LV_G = F.LV[1:]                       # L1-L5 + six L6 arms
COSTS = ["C1", "C2", "C3", "C4"]
COST_NAME = {"C1": "C1 rank-256 midrank, scaled, cos, PCA50 (predefined primary)", "C2": "C2 log1p, HVG, scaled, PCA50, sq. Euclidean",
             "C3": "C3 rank-512 expected, cos, PCA30", "C4": "C4 logCPM, cos, PCA30"}
COST_STYLE = {"C1": dict(color=fs.REJECT, lw=1.35, marker="D", ms=2.8, z=5),
              "C2": dict(color="#4D4D4D", lw=0.8, marker="s", ms=2.3, z=4),
              "C3": dict(color="#7F7F7F", lw=0.8, marker="^", ms=2.6, z=4),
              "C4": dict(color="#A3A3A3", lw=0.8, marker="v", ms=2.6, z=4)}
CASES = (("population_lost", "f1_source", "source", "Source population lost: source-side F1"),
         ("population_emerged", "f1_target", "target", "Target population emerged: target-side F1"))
# (unit, query side, row label, S1 gate file, tag). Panel f: L5 simulation 1 (median-F1 replicate). EXTREME: L6, the side
# keeping 0.25 of its cells, both directions, the median-F1 replicate of C1 ConfidenceOT-UOT (rule fixed before plotting).
UNITS = (("L5_batch_perturb_imbalance__rep1__N5000_rep1_L2_depth_dropout_population_lost", "source",
          "Source lost\nL5, simulation 1", "s1_L5_rep1_population_lost_C1_gates.tsv.gz", "lost_L5_rep1"),
         ("L5_batch_perturb_imbalance__rep1__N5000_rep1_L2_depth_dropout_population_emerged", "target",
          "Target emerged\nL5, simulation 1", "s1_L5_rep1_population_emerged_C1_gates.tsv.gz", "emerged_L5_rep1"))
EXTREME = (("L6_cells0p25_source__rep1__N5000_rep1_L2_depth_dropout_population_lost", "source",
            "Source lost\nL6 S 0.25, sim. 1", "s1_L6_cells0p25_source_rep1_population_lost_C1_gates.tsv.gz", "lost_L6S0p25_rep1"),
           ("L6_cells0p25_source__rep1__N5000_rep1_L2_depth_dropout_population_emerged", "target",
            "Target emerged\nL6 S 0.25, sim. 1", "s1_L6_cells0p25_source_rep1_population_emerged_C1_gates.tsv.gz", "emerged_L6S0p25_rep1"),
           ("L6_cells0p25_target__rep1__N5000_rep1_L2_depth_dropout_population_lost", "source",
            "Source lost\nL6 T 0.25, sim. 1", "s1_L6_cells0p25_target_rep1_population_lost_C1_gates.tsv.gz", "lost_L6T0p25_rep1"),
           ("L6_cells0p25_target__rep2__N5000_rep2_L2_depth_dropout_population_emerged", "target",
            "Target emerged\nL6 T 0.25, sim. 2", "s1_L6_cells0p25_target_rep2_population_emerged_C1_gates.tsv.gz", "emerged_L6T0p25_rep2"))
OUTCOME = {"correct retention": fs.NEUTRAL, "correct rejection": fs.REJECT, "false rejection": fs.FALSE_REJ,
           "missed rejection": fs.FALSE_RET}
H = 17.75
Y_A = H - 1.85                         # panel a bottom (a occupies H - 1.85 .. H)


def xpos():
    return np.array([0, 1, 2, 3, 4, 5.5, 6.5, 7.5, 9.0, 10.0, 11.0])


XLAB = ["L1", "L2", "L3", "L4", "L5", "0.75", "0.5", "0.25", "0.75", "0.5", "0.25"]
BLOCKS = (slice(0, 5), slice(5, 8), slice(8, 11))


# ------------------------------------------------------------------------------------------------------------ data
def load_f1():
    f = pd.read_csv(F.T / "F1_BY_SCENARIO_per_fit.tsv", sep="\t")
    f = f[f.method.isin([UOTV, BOTV]) & f.cost.isin(COSTS) & f.level.isin(LV_G)]
    us = sm.unmatched_share(pd.read_csv(F.R / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False))
    rows = []
    for case, col, side, _ in CASES:
        d = f[f.case == case][["level", "replicate", "cost", "method", col, f"precision_{side}", f"recall_{side}"]]
        d = d.rename(columns={col: "f1", f"precision_{side}": "precision", f"recall_{side}": "recall"})
        d.insert(1, "case", case); d.insert(2, "side", side)
        u = us[us.case == case][["level", "replicate", f"unmatched_share_{side}"]].rename(
            columns={f"unmatched_share_{side}": "share_to_reject"})
        d = d.merge(u, on=["level", "replicate"], how="left")
        d["reject_all_f1"] = 2 * d.share_to_reject / (1 + d.share_to_reject)
        rows.append(d)
    pf = pd.concat(rows, ignore_index=True)
    assert pf.share_to_reject.notna().all()
    summ = (pf.groupby(["case", "side", "method", "cost", "level"])
              .agg(f1_mean=("f1", "mean"), f1_sd=("f1", "std"), f1_defined_fits=("f1", "count"), fits=("f1", "size"),
                   reject_all_f1_mean=("reject_all_f1", "mean"), reject_all_f1_sd=("reject_all_f1", "std")).reset_index())
    lab = dict(zip(LV_G, [s.replace("\n", " ") for s in F.LVS[1:]]))
    summ["level_label"] = summ.level.map(lab)
    SRC.mkdir(parents=True, exist_ok=True)
    g = pf[pf.cost == "C1"]
    g.round(6).to_csv(SRC / "g_rejection_f1_C1_per_fit.tsv", sep="\t", index=False)
    summ[summ.cost == "C1"].round(4).to_csv(SRC / "g_rejection_f1_C1_summary.tsv", sep="\t", index=False)
    h = pf[pf.method == UOTV]
    h.round(6).to_csv(SRC / "h_rejection_f1_C1_C4_UOT_per_fit.tsv", sep="\t", index=False)
    summ[summ.method == UOTV].round(4).to_csv(SRC / "h_rejection_f1_C1_C4_UOT_summary.tsv", sep="\t", index=False)
    return summ


def prf(d: pd.DataFrame) -> dict:
    tp = int((d.rejected & d.should_reject).sum()); fp = int((d.rejected & ~d.should_reject).sum())
    fn = int((~d.rejected & d.should_reject).sum()); pos = int(d.should_reject.sum()); neg = len(d) - pos
    p = tp / (tp + fp) if tp + fp else np.nan; r = tp / pos if pos else np.nan
    f1 = (2 * p * r / (p + r) if (p + r) else 0.0) if pos else np.nan
    return {"cells": len(d), "should_reject": pos, "rejected": int(d.rejected.sum()), "tp": tp, "fp": fp, "fn": fn,
            "tn": int((~d.rejected & ~d.should_reject).sum()), "precision": p, "recall": r, "f1": f1,
            "false_rejection_rate": fp / neg if neg else np.nan}


def load_cells(units=UNITS):
    """Per unit: coordinates (UMAP) from the cell-level job, the plotted gate = the S1 C1 ConfidenceOT-UOT gate (the gate
    behind panel g), joined by observation id; the grid's stored C1 gate and the refit gate are compared cell by cell."""
    out, agree = {}, []
    for unit, side, _, gfile, tag in units:
        case = "population_lost" if side == "source" else "population_emerged"
        s1 = pd.read_csv(S1G / gfile, sep="\t")
        s1 = s1[s1.solver == "confidenceot"][["side", "cell", "group", "should_reject", "rejected"]]
        if not (CELLS / unit / "cells.tsv").exists():   # coordinates pending: gates and truth only, no scatter
            c = s1.rename(columns={"cell": "observation_id"}).copy()
            for col in ("should_reject", "rejected"):
                c[col] = c[col].astype(bool)
            c["shared"] = ~c.group.isin(c.loc[c.should_reject, "group"].unique())
            summ = {"sides": {s: prf(c[c.side == s]) for s in ("source", "target")}, "pending": True}
            pp = (c.groupby(["side", "group", "shared"]).agg(cells=("rejected", "size"), rejected=("rejected", "sum")).reset_index())
            pp["rejected_fraction"] = pp.rejected / pp.cells
            out[unit] = (c, summ, pp)
            pp.to_csv(SRC / f"f_per_population_{tag}.tsv", sep="\t", index=False)
            pd.DataFrame([{"unit": unit, "side": s} | summ["sides"][s] for s in ("source", "target")]).to_csv(
                SRC / f"f_confusion_{tag}.tsv", sep="\t", index=False)
            print(f"{unit}: no cells.tsv (job 1246121 pending), panel f scatter left empty")
            continue
        c = pd.read_csv(CELLS / unit / "cells.tsv", sep="\t").rename(columns={"rejected": "rejected_grid", "retained": "retained_grid"})
        s1 = s1.rename(columns={"cell": "observation_id", "group": "group_s1", "should_reject": "should_reject_s1"})
        c = c.merge(s1, on=["side", "observation_id"], how="inner", validate="one_to_one")
        assert len(c) == len(s1), "cells of the S1 gate missing in the coordinates"
        assert (c.group == c.group_s1).all() and (c.should_reject.astype(bool) == c.should_reject_s1.astype(bool)).all()
        for col in ("should_reject", "rejected", "rejected_grid", "refit_retained", "shared"):
            c[col] = c[col].astype(bool)
        c["rejected_refit"] = ~c.refit_retained
        c["outcome"] = np.select([c.rejected & c.should_reject, c.rejected & ~c.should_reject, ~c.rejected & c.should_reject],
                                 ["correct rejection", "false rejection", "missed rejection"], "correct retention")
        summ = {"sides": {s: prf(c[c.side == s]) for s in ("source", "target")}}
        pp = (c.groupby(["side", "group", "shared"]).agg(cells=("rejected", "size"), rejected=("rejected", "sum")).reset_index())
        pp["rejected_fraction"] = pp.rejected / pp.cells
        out[unit] = (c, summ, pp)
        c[["side", "observation_id", "group", "shared", "should_reject", "rejected", "outcome", "umap1", "umap2",
           "rejected_grid", "rejected_refit"]].to_csv(SRC / f"f_cells_{tag}.tsv", sep="\t", index=False)
        pp.to_csv(SRC / f"f_per_population_{tag}.tsv", sep="\t", index=False)
        pd.DataFrame([{"unit": unit, "side": s} | summ["sides"][s] for s in ("source", "target")]).to_csv(
            SRC / f"f_confusion_{tag}.tsv", sep="\t", index=False)
        for s in ("source", "target"):
            d = c[c.side == s]
            agree.append({"unit": unit, "side": s, "cells": len(d),
                          "s1_vs_grid_gate_differ": int((d.rejected != d.rejected_grid).sum()),
                          "s1_vs_refit_gate_differ": int((d.rejected != d.rejected_refit).sum()),
                          "grid_vs_refit_gate_differ": int((d.rejected_grid != d.rejected_refit).sum())})
    if not agree:
        return out
    agree = pd.DataFrame(agree)
    agree.to_csv(SRC / f"f_gate_agreement_{units[0][4]}.tsv", sep="\t", index=False)
    print(agree.to_string(index=False))
    return out


# --------------------------------------------------------------------------------------------------------- panel f
def panel_f(sh, cells, y0, y1, units=UNITS, letter="f", title=None):
    sh.panel(letter, 0.0, y0, 7.2, y1, title or "Cell-level gate against the known truth: two predefined full-scale units "
             "(C1, ConfidenceOT-UOT, stored S1 gates; UMAP of the C1 coordinates)")
    row_h = (y1 - y0 - 0.55) / len(units)
    for k, (unit, qside, title, _, _) in enumerate(units):
        c, summ, pp = cells[unit]
        yb = y1 - 0.50 - (k + 1) * row_h + 0.10
        sz = 0.86 * row_h
        sh.text(0.16, yb + sz / 2, title, fontsize=fs.FS_ANNOT, va="center", ha="center", rotation=90, color=fs.INK)
        if summ.get("pending"):
            ax = sh.ax(0.40, yb, 4 * sz + 3 * 0.10, sz); fs.blank(ax); ax.set_axis_on(); ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(True); sp.set_color(fs.GUIDE); sp.set_linewidth(0.5); sp.set_linestyle((0, (3, 2)))
            ax.text(0.5, 0.5, "Scatter pending: UMAP coordinates of these cells come from TACC job 1246121\n"
                    "(true population | gate vs truth, source and target). Gates and counts at right are the stored S1 gates.",
                    ha="center", va="center", fontsize=fs.FS_ANNOT, color=fs.INK, transform=ax.transAxes)
        else:
            draw_scatter(sh, c, k, yb, sz)
        draw_bars(sh, k, qside, summ, pp, yb, sz)
    draw_legend(sh, y1)


def draw_scatter(sh, c, k, yb, sz):
    if True:
        xl = (c.umap1.min(), c.umap1.max()); yl = (c.umap2.min(), c.umap2.max())
        pad = 0.04 * (xl[1] - xl[0]), 0.04 * (yl[1] - yl[0])
        for j, (side, kind) in enumerate((("source", "truth"), ("target", "truth"), ("source", "gate"), ("target", "gate"))):
            ax = sh.ax(0.40 + j * (sz + 0.10), yb, sz, sz); fs.blank(ax)
            ax.set_xlim(xl[0] - pad[0], xl[1] + pad[0]); ax.set_ylim(yl[0] - pad[1], yl[1] + pad[1])
            ax.set_axis_on(); ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_color(fs.GUIDE); sp.set_linewidth(0.5)
            ax.scatter(c.umap1, c.umap2, s=0.6, c=fs.PALE, lw=0, rasterized=True, zorder=1)   # the other side, for context
            d = c[c.side == side]
            if kind == "truth":
                for gi in range(5):
                    q = d[d.group == f"Group{gi + 1}"]
                    ax.scatter(q.umap1, q.umap2, s=0.9, c=fs.POP[gi], lw=0, rasterized=True, zorder=2)
                if k == 0:
                    ax.set_title(f"{side.capitalize()}: true population", pad=1.5, fontsize=fs.FS_ANNOT)
            else:
                for o in ("correct retention", "correct rejection", "missed rejection", "false rejection"):
                    q = d[d.outcome == o]
                    ax.scatter(q.umap1, q.umap2, s=0.9 if o == "correct retention" else 1.4, c=OUTCOME[o], lw=0,
                               rasterized=True, zorder=2 if o == "correct retention" else 3)
                if k == 0:
                    ax.set_title(f"{side.capitalize()}: gate vs truth", pad=1.5, fontsize=fs.FS_ANNOT)


def draw_bars(sh, k, qside, summ, pp, yb, sz):
    if True:
        # per-population rejected fraction, both sides, and the counts of the query side
        xa = 0.40 + 4 * (sz + 0.10) + 0.36
        ax = sh.ax(xa, yb + 0.14, 0.92, sz - 0.16); fs.tidy(ax)
        grp = [f"Group{i}" for i in range(1, 6)]
        for si, (s, col) in enumerate((("source", fs.SRC), ("target", fs.TGT))):
            q = pp[pp.side == s].set_index("group").reindex(grp)
            x = np.arange(5) + (si - 0.5) * 0.36
            ax.bar(x[q.cells.notna().values], q.rejected_fraction.dropna(), 0.34, color=col, lw=0, zorder=2)
            for xi, (g_, r) in zip(x, q.iterrows()):
                if pd.isna(r.cells):
                    ax.text(xi, 0.02, "absent", rotation=90, ha="center", va="bottom", fontsize=fs.FS_ANNOT - 0.9, color=fs.INK)
        unmatched = pp[~pp.shared.astype(bool)].group.unique()
        ax.set_xticks(range(5))
        ax.set_xticklabels([f"G{i}" + ("*" if f"Group{i}" in unmatched else "") for i in range(1, 6)], fontsize=fs.FS_TICK - 0.6)
        ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.5, 1.0]); ax.tick_params(axis="y", labelsize=fs.FS_TICK - 0.6)
        ax.set_ylabel("Rejected fraction", fontsize=fs.FS_SMALL, labelpad=1)
        q = summ["sides"][qside]; o = summ["sides"]["target" if qside == "source" else "source"]
        oside = "target" if qside == "source" else "source"
        txt = (f"{qside.capitalize()} {q['cells']:,} cells\n{q['should_reject']:,} without counterpart\n"
               f"rejected {q['rejected']:,}\nTP {q['tp']:,}  FP {q['fp']:,}  FN {q['fn']:,}\n"
               f"precision {q['precision']:.3f}\nrecall {q['recall']:.3f}\nF1 {q['f1']:.3f}\n"
               f"{oside.capitalize()} {o['cells']:,} cells\nfalse rejection {o['false_rejection_rate']:.3f}")
        sh.text(xa + 1.02, yb + sz + 0.02, txt, fontsize=fs.FS_SMALL, va="top", ha="left", color=fs.INK, linespacing=1.15)


def draw_legend(sh, y1):
    # legends (one line, under the panel title)
    h = [Line2D([], [], marker="o", ls="none", ms=3, color=fs.POP[i], label=f"G{i + 1}" + (" (no counterpart)" if i == 4 else "")) for i in range(5)]
    h += [Line2D([], [], marker="o", ls="none", ms=3, color=OUTCOME[o], label=o) for o in OUTCOME]
    h += [Patch(color=fs.SRC, label="source"), Patch(color=fs.TGT, label="target")]
    sh.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.20 / sh.W, (y1 - 0.20) / sh.H), ncol=len(h), frameon=False,
                  fontsize=fs.FS_LEGEND - 0.8, handlelength=0.8, columnspacing=0.6, handletextpad=0.2, borderaxespad=0.0)


# ------------------------------------------------------------------------------------------------------ panels g, h
def f1_axes(sh, y0, axh, summ, methods, costs, letter, title, y1):
    sh.panel(letter, 0.0, y0, 7.2, y1, title)
    x = xpos()
    off = {"C1": 0.0, "C2": -0.12, "C3": 0.06, "C4": 0.12}
    for ci, (case, col, side, ctitle) in enumerate(CASES):
        ax = sh.ax(0.52 + ci * 3.62, y0 + 0.36, 3.02, axh); fs.tidy(ax)
        d = summ[summ.case == case]
        ref = d[(d.cost == "C1") & (d.method == UOTV)].set_index("level").reindex(LV_G)
        for blk in BLOCKS:
            ax.plot(x[blk], ref.reject_all_f1_mean.values[blk], **fs.REF_KW, zorder=2)
        for v in methods:
            ls = "-" if v == UOTV else (0, (3.0, 1.6))
            for c in costs[::-1]:
                st = COST_STYLE[c]
                q = d[(d.cost == c) & (d.method == v)].set_index("level").reindex(LV_G)
                dx = off[c] + (0.0 if v == UOTV else 0.14)
                for blk in BLOCKS:
                    ax.errorbar(x[blk] + dx, q.f1_mean.values[blk], yerr=q.f1_sd.fillna(0).values[blk], color=st["color"],
                                lw=st["lw"], ls=ls, marker=st["marker"], ms=st["ms"], mfc=st["color"] if v == UOTV else "white",
                                mec=st["color"], mew=0.7, elinewidth=0.55, capsize=1.0, zorder=st["z"])
        for xv in (4.75, 8.25):
            ax.axvline(xv, color=fs.GUIDE, lw=0.6, zorder=0)
        ax.set_xlim(-0.4, 11.4); ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_xticks(x); ax.set_xticklabels(XLAB, fontsize=fs.FS_TICK - 0.5)
        ax.set_ylabel("Rejection F1", labelpad=2)
        for xm, lab in ((6.5, "L6: source keeps"), (10.0, "L6: target keeps")):
            ax.text(xm, -0.27, lab, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=fs.FS_TICK - 0.5,
                    color=fs.INK)
        ax.set_title(ctitle, pad=3, fontsize=fs.FS_ANNOT + 0.4)


def panel_g(sh, summ, y0, y1):
    f1_axes(sh, y0, 0.78, summ, (UOTV, BOTV), ["C1"], "g",
            "Case 2 Rejection F1, predefined primary configuration C1 (mean ± s.d., 3 simulations)", y1)
    h = [Line2D([], [], color=fs.REJECT, lw=1.35, marker="D", ms=2.8, label=UOTV),
         Line2D([], [], color=fs.REJECT, lw=1.35, ls=(0, (3.0, 1.6)), marker="D", ms=2.8, mfc="white", label=BOTV),
         Line2D([], [], **fs.REF_KW, label="reject-all F1"),
         Line2D([], [], ls="none", label="N/A: Exact BOT, BOT, UOT (entropic) and native pipelines (no rejection decision)")]
    sh.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.20 / sh.W, (y1 - 0.20) / sh.H), ncol=4, frameon=False,
                  fontsize=fs.FS_LEGEND - 0.6, handlelength=1.8, columnspacing=1.0, handletextpad=0.35, borderaxespad=0.0)


def panel_h(sh, summ, y0, y1):
    f1_axes(sh, y0, 0.78, summ, (UOTV,), COSTS, "i",
            "Representation / cost sensitivity: Case 2 Rejection F1 of ConfidenceOT-UOT under C1-C4", y1)
    h = [Line2D([], [], color=COST_STYLE[c]["color"], lw=COST_STYLE[c]["lw"], marker=COST_STYLE[c]["marker"],
                ms=COST_STYLE[c]["ms"], label=COST_NAME[c]) for c in COSTS]
    sh.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.20 / sh.W, (y1 - 0.20) / sh.H), ncol=2, frameon=False,
                  fontsize=fs.FS_LEGEND - 0.6, handlelength=1.8, columnspacing=1.0, handletextpad=0.35, labelspacing=0.2,
                  borderaxespad=0.0)


# ------------------------------------------------------------------------------- g, h: the two metrics, every method
BALANCED = ["Exact BOT", "BOT (entropic)", "moscot balanced", "moscot temporal", "CINEMA-OT tutorial", "CINEMA-OT default"]
CUTOFF_M = ["UOT (entropic)", "moscot unbalanced"]
EXTCASE = {"Case1_all_shared": "all_shared", "Case2_source_unmatched": "population_lost",
           "Case2_target_unmatched": "population_emerged", "Case3_none_shared": "populations_disjoint"}
QSIDE = {"population_lost": "source", "population_emerged": "target"}
ALL_LV = F.LV                          # L0-L5 + six L6 arms


def load_metrics():
    """Per fit: (1) Case 2 rejection F1 of every method, (2) total transported mass M = sum_ij pi_ij of every coupling.
    F1 (user rule 2026-12-17; positives = ground-truth unmatched cells; F1 = 2TP / (2TP + FP + FN); query side of each
    Case 2 direction):
      ConfidenceOT-UOT / -BOT   its own gate (F1_BY_SCENARIO_per_fit, C1, effective readout)
      UOT (entropic), moscot unbalanced   fixed cutoff u = clip(1 - n row sum, 0, 1) > 0.5 (score_cutoff.py), "pending"
                                until that run is scored
      balanced plans            every cell retained by construction: F1 = 0
      WOT                       not applicable (its transport mass carries growth)
    M: COMPARE_ALL_long `mass` (= transported_mass, the coupling's sum, no cutoff, no renormalisation); WOT's map sum
    from METRICS_ext (not normalised to a total of 1, so written as a value); CINEMA-OTW has no coupling."""
    f = pd.read_csv(F.T / "F1_BY_SCENARIO_per_fit.tsv", sep="\t")
    f = f[(f.cost == "C1") & f.method.isin([UOTV, BOTV]) & f.case.isin(list(QSIDE)) & f.level.isin(ALL_LV)]
    ca = pd.read_csv(F.T / "COMPARE_ALL_long.tsv", sep="\t"); ca["flag"] = ca.flag.fillna("")
    rows = []
    for r in f.itertuples():
        rows.append({"level": r.level, "replicate": r.replicate, "case": r.case, "method": r.method, "side": QSIDE[r.case],
                     "f1": getattr(r, f"f1_{QSIDE[r.case]}"), "rule": "own gate", "status": "ok", "flag": ""})
    units = f[f.method == UOTV][["level", "replicate", "case"]].drop_duplicates()
    cut = pd.read_csv(args.cutoff, sep="\t") if Path(args.cutoff).exists() else None
    for u in units.itertuples():
        side = QSIDE[u.case]
        for m in BALANCED:
            fl = ca[(ca.level == u.level) & (ca.replicate == u.replicate) & (ca.case == u.case) & (ca.method == m)].flag
            rows.append({"level": u.level, "replicate": u.replicate, "case": u.case, "method": m, "side": side, "f1": 0.0,
                         "rule": "balanced: every cell retained", "status": "ok",
                         "flag": "marginals not met" if fl.str.contains("marginals not met").any() else ""})
        for m in CUTOFF_M:
            q = None if cut is None else cut[(cut.level == u.level) & (cut.replicate == u.replicate) & (cut.case == u.case)
                                             & (cut.method == m) & (cut.status == "ok")]
            ok = q is not None and len(q) == 1
            rows.append({"level": u.level, "replicate": u.replicate, "case": u.case, "method": m, "side": side,
                         "f1": float(q.iloc[0][f"f1_{side}"]) if ok else np.nan, "rule": "fixed cutoff u > 0.5",
                         "status": "ok" if ok else "pending", "flag": ""})
        rows.append({"level": u.level, "replicate": u.replicate, "case": u.case, "method": "WOT", "side": side, "f1": np.nan,
                     "rule": "not applied (growth in the transport mass)", "status": "not applicable", "flag": ""})
    g = pd.DataFrame(rows)
    g.round(6).to_csv(SRC / "g_rejection_f1_all_methods_per_fit.tsv", sep="\t", index=False)
    (g.groupby(["case", "side", "method", "rule", "level"], dropna=False)
      .agg(f1_mean=("f1", "mean"), f1_sd=("f1", "std"), fits=("f1", "size"), fits_scored=("f1", "count"))
      .reset_index().round(4).to_csv(SRC / "g_rejection_f1_all_methods_summary.tsv", sep="\t", index=False))
    m = ca[ca.method.isin(F.METHODS) & ca.level.isin(ALL_LV)][["level", "case", "replicate", "method", "mass", "flag"]].copy()
    e = pd.read_csv(F.R / "METRICS_ext.tsv", sep="\t", low_memory=False)
    w = e[(e.method == "wot") & (e.solver.isna() | (e.solver == e.method))].assign(case=lambda d: d.case.map(EXTCASE), method="WOT")
    m = m[m.method != "WOT"]
    m = pd.concat([m, w[["level", "case", "replicate", "method", "transported_mass"]].rename(
        columns={"transported_mass": "mass"}).assign(flag="transport map, not normalised to 1")], ignore_index=True)
    m = m.rename(columns={"mass": "total_transported_mass"})
    m.round(6).to_csv(SRC / "h_total_transported_mass_per_fit.tsv", sep="\t", index=False)
    (m.groupby(["case", "method", "level"]).total_transported_mass.agg(["mean", "std", "count"]).reset_index()
      .round(5).to_csv(SRC / "h_total_transported_mass_summary.tsv", sep="\t", index=False))
    return g, m


def metric_axes(sh, x0, y0, w_, h_, per_fit, col, title, ylabel, ref=None, top=1.05):
    """Grouped bars (mean over simulations) with every simulation as a dot; methods in the key's order and colours.
    Bars above `top` are clipped and their mean written; pending / N/A fits are written; exact zeros get a mark at 0."""
    ax = sh.ax(x0, y0, w_, h_); fs.tidy(ax)
    nm, gw = len(F.METHODS), 0.86
    w = gw / nm
    for i, lv in enumerate(ALL_LV):
        for j, mth in enumerate(F.METHODS):
            x = i + (j - (nm - 1) / 2) * w
            d = per_fit[(per_fit.level == lv) & (per_fit.method == mth)]
            st = d.status.iloc[0] if "status" in d and len(d) else "ok"
            if len(d) == 0 or st in ("pending", "not applicable") or d[col].notna().sum() == 0:
                lab = {"pending": "pending", "not applicable": "N/A"}.get(st, "no coupling" if len(d) else "")
                if lab:
                    ax.text(x, 0.03 * top, lab, ha="center", va="bottom", fontsize=fs.FS_ANNOT - 1.2, color=fs.INK, rotation=90)
                continue
            v = d[col].dropna(); mu = v.mean()
            c = F.COL[mth]
            bad = d.flag.str.contains("marginals not met").any()
            fc, ec, hatch = ("white", c, "//////") if mth == BOTV else ((c, fs.INK, "xxxx") if bad else (c, c, None))
            ax.bar(x, min(mu, top), w * 0.92, color=fc, edgecolor=ec, lw=0.4 if bad else 0.6, hatch=hatch, zorder=2)
            if 0 < mu < 0.005 * top:   # an almost empty plan: invisible as a bar, so its value is written
                ax.text(x, 0.03 * top, "≈0", ha="center", va="bottom", fontsize=fs.FS_ANNOT - 1.2, color=fs.INK, rotation=90)
            if mu == 0:
                ax.plot([x - w * 0.42, x + w * 0.42], [0, 0], color=c, lw=1.6, solid_capstyle="butt", zorder=3, clip_on=False)
            if mu > top:
                ax.text(x, 0.5 * top, f"{mu:,.0f}", ha="center", va="center", fontsize=fs.FS_ANNOT - 1.0, color=fs.INK,
                        rotation=90, bbox=dict(fc="white", ec="none", pad=0.3), zorder=4)
            else:
                ax.scatter(np.full(len(v), x), np.minimum(v, top), s=1.2, color=fs.INK, lw=0, zorder=4)
        if ref is not None and lv in ref.index and pd.notna(ref[lv]):
            ax.plot([i - 0.45, i + 0.45], [ref[lv]] * 2, **fs.REF_KW, zorder=1)
    ax.set_xticks(range(len(ALL_LV))); ax.set_xticklabels(F.LVS, fontsize=fs.FS_TICK - 0.8)
    ax.set_xlim(-0.5, len(ALL_LV) - 0.5); ax.set_ylim(0, top)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_ylabel(ylabel, labelpad=2)
    ax.set_title(title, pad=2, fontsize=fs.FS_ANNOT + 0.2, loc="left")
    for i in range(1, len(ALL_LV)):
        ax.axvline(i - 0.5, color=fs.GUIDE, lw=0.5, zorder=0)
    return ax


def panel_g_all(sh, g, summ, y0, y1):
    sh.panel("g", 0.0, y0, 7.2, y1, "Metric 1: Case 2 rejection F1, every method (ConfidenceOT own gate; unbalanced "
             "plans fixed cutoff u > 0.5)")
    hh = (y1 - y0 - 0.34) / 2
    for k, (case, title) in enumerate((("population_lost", "Source population lost: source-side F1"),
                                       ("population_emerged", "Target population emerged: target-side F1"))):
        r = summ[(summ.case == case) & (summ.cost == "C1") & (summ.method == UOTV)].set_index("level").reject_all_f1_mean
        metric_axes(sh, 0.50, y1 - 0.34 - (k + 1) * hh + 0.30, 6.62, hh - 0.46, g[g.case == case], "f1", title,
                    "Rejection F1", ref=r)


def panel_h_mass(sh, m, y0, y1):
    sh.panel("h", 0.0, y0, 7.2, y1, "Metric 2: total transported mass M = sum of the coupling (no cutoff, no renormalisation)")
    hh = (y1 - y0 - 0.30) / 4
    for k, (case, title) in enumerate((("all_shared", "Case 1, all populations shared"),
                                       ("population_lost", "Case 2, source population lost"),
                                       ("population_emerged", "Case 2, target population emerged"),
                                       ("populations_disjoint", "Case 3, no population shared"))):
        metric_axes(sh, 0.50, y1 - 0.30 - (k + 1) * hh + 0.30, 6.62, hh - 0.46, m[m.case == case], "total_transported_mass",
                    title, "Total mass M")


def main():
    fs.apply()
    summ = load_f1()
    cells = load_cells()
    bars, dis = F.load_bars_dis(SRC, names=("b_c_d_correct_group_share.tsv", "e_none_shared_matched_mass.tsv"))
    sh = fs.Sheet(7.2, H, "Figure2_v3")
    v2.panel_a(F.Shifted(sh, H - 5.40))
    F.method_key(sh, y0=7.25 + (H - 9.05), title="Methods in b-e, g, h (same colours in every panel)")
    y = Y_A
    for letter, case, title in (("b", "all_shared", "Case 1, all populations shared: correct-group share of the matched mass"),
                                ("c", "population_lost", "Case 2, source population lost: correct-group share of the matched mass"),
                                ("d", "population_emerged", "Case 2, target population emerged: correct-group share of the matched mass")):
        y -= 1.20
        F.bars_panel(sh, bars, case, letter, y, title)
    y -= 1.20
    F.disjoint_panel(sh, dis, "e", y, "Case 3, no population shared: total matched mass (every match joins different populations; lower is better)")
    yf1 = y - 0.04; yf0 = yf1 - 2.55
    panel_f(sh, cells, yf0, yf1)
    g, m = load_metrics()
    yg1 = yf0 - 0.02; yg0 = yg1 - 2.40
    panel_g_all(sh, g, summ, yg0, yg1)
    yh1 = yg0 - 0.02; yh0 = yh1 - 4.10
    panel_h_mass(sh, m, yh0, yh1)
    yi1 = yh0 - 0.02; yi0 = yi1 - 1.78
    panel_h(sh, summ, yi0, yi1)
    assert yi0 > -0.01, f"layout overflows by {-yi0:.2f} in"
    sh.save(OUT)
    extreme_sheet()


def extreme_sheet():
    """Review figure (placement not decided): panel f's layout on the four extreme L6 units."""
    if not all((S1G / u[3]).exists() for u in EXTREME):
        print("extreme units: S1 gates missing, sheet not drawn"); return
    cells = load_cells(EXTREME)
    h = 0.55 + 4 * 1.02 + 0.10
    sh = fs.Sheet(7.2, h, "Figure2_v3_extreme_cells")
    panel_f(sh, cells, 0.0, h, EXTREME, letter="",
            title="Extreme imbalance (L6, one side keeps 0.25 of its cells): cell-level gate vs known truth "
                  "(C1, ConfidenceOT-UOT, stored S1 gates)")
    sh.save(OUT)


if __name__ == "__main__":
    main()

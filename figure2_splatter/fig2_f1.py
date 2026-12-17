"""Figure 2, F1 version (user request 2026-12-17): Splatter N = 5,000, levels L0-L6, read-only on completed results.

    python figure2_splatter/fig2_f1.py [--res DIR] [--out DIR]

Layout (user spec 2026-12-17):
  a  benchmark design (report_20261118/fig2_v2_n5000.panel_a, with the L6 row) + method key of c-f
  b  Case 2 Rejection F1 (primary): source-lost -> source-side F1, target-emerged -> target-side F1; L1-L5 and the six L6
     arms; ConfidenceOT-UOT (top row) and ConfidenceOT-BOT (bottom row); cost families C1-C4, C1 = main; mean +- SD over
     the 3 replicates; reject-all F1 per fit as the reference. No F1 for methods without a rejection decision (N/A).
  c  all shared: correct-group share of the matched mass          (old panel b, unchanged)
  d  source population lost: correct-group share                  (old panel c, unchanged)
  e  target population emerged: correct-group share               (old panel d, unchanged)
  f  no population shared: matched mass, lower is better          (old panel e, unchanged)
Removed from Figure 2: old f (precision-coverage + N = 200) and old g (robustness). The precision-coverage curves at
N = 5,000 are drawn separately by fig_precision_coverage_n5000.py.

Inputs (DIR = results/ot_depth_benchmark_20261117/n5000_l0l6_20261217 unless --res):
  tables/F1_BY_SCENARIO_per_fit.tsv   b: per-fit Rejection F1, effective readout (f1_by_scenario_n5000.py)
  TRANSITIONS_n5000.tsv               b: reject-all reference, p = share of the side's cells in populations absent from
                                         the other side (summarize_n5000.unmatched_share); reject-all F1 = 2p / (1 + p)
                                         (realdata_benchmark/splatter_local/summarize_local.py line 51)
  tables/COMPARE_ALL_long.tsv         c-f: as fig2_splatter.load_bars_dis
Writes OUT/Figure2_F1/ (figure, panel crops, panels json) and OUT/source_data/*.tsv.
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
sys.path.insert(0, str(ROOT / "ot_depth_benchmark_20261117"))
import fig2_splatter as F  # noqa: E402
import summarize_n5000 as sm  # noqa: E402

fs, v2 = F.fs, F.v2
UOTV, BOTV = F.UOTV, F.BOTV
OUT = Path(args.out)
SRC = OUT / "source_data"
H = 9.75
LV_B = F.LV[1:]                       # L1-L5 + six L6 arms (panel b: L1-L6, as specified)
COSTS = ["C1", "C2", "C3", "C4"]
COST_NAME = {"C1": "C1 rank-256 cos PCA50 (main)", "C2": "C2 log1p HVG PCA50 sqeuclid",
             "C3": "C3 rank-512 cos PCA30", "C4": "C4 logCPM cos PCA30"}
COST_STYLE = {"C1": dict(color=fs.REJECT, lw=1.35, marker="D", ms=2.8, z=5),
              "C2": dict(color="#4D4D4D", lw=0.8, marker="s", ms=2.3, z=4),
              "C3": dict(color="#7F7F7F", lw=0.8, marker="^", ms=2.6, z=4),
              "C4": dict(color="#A3A3A3", lw=0.8, marker="v", ms=2.6, z=4)}
CASES = (("population_lost", "f1_source", "source", "Source population lost: source-side F1"),
         ("population_emerged", "f1_target", "target", "Target population emerged: target-side F1"))


def xpos():
    """L1-L5 at 0-4, L6 source arms at 5.5-7.5, L6 target arms at 9-11 (gaps mark the three blocks)."""
    return np.array([0, 1, 2, 3, 4, 5.5, 6.5, 7.5, 9.0, 10.0, 11.0])


def xlabels():
    return ["L1", "L2", "L3", "L4", "L5", "0.75", "0.5", "0.25", "0.75", "0.5", "0.25"]


# ------------------------------------------------------------------------------------------------------------ data
def load_f1():
    f = pd.read_csv(F.T / "F1_BY_SCENARIO_per_fit.tsv", sep="\t")
    f = f[f.method.isin([UOTV, BOTV]) & f.cost.isin(COSTS) & f.level.isin(LV_B)]
    t = pd.read_csv(F.R / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False)
    us = sm.unmatched_share(t)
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
    lvo = {v: i for i, v in enumerate(LV_B)}
    pf = pf.sort_values(["case", "method", "cost", "level", "replicate"], key=lambda s: s.map(lvo) if s.name == "level" else s)
    assert pf.share_to_reject.notna().all(), "reject-all reference missing for some fits"
    SRC.mkdir(parents=True, exist_ok=True)
    pf.round(6).to_csv(SRC / "b_case2_rejection_f1_per_fit.tsv", sep="\t", index=False)
    summ = (pf.groupby(["case", "side", "method", "cost", "level"])
              .agg(f1_mean=("f1", "mean"), f1_sd=("f1", "std"), f1_defined_fits=("f1", "count"), fits=("f1", "size"),
                   reject_all_f1_mean=("reject_all_f1", "mean"), reject_all_f1_sd=("reject_all_f1", "std")).reset_index())
    summ["level_label"] = summ.level.map(dict(zip(LV_B, [s.replace("\n", " ") for s in F.LVS[1:]])))
    summ.round(4).to_csv(SRC / "b_case2_rejection_f1_summary.tsv", sep="\t", index=False)
    return pf, summ


# --------------------------------------------------------------------------------------------------------- panel b
def panel_b(sh, summ, y0, y1):
    sh.panel("b", 0.0, y0, 7.2, y1, "Case 2 Rejection F1 (primary metric): ConfidenceOT gates, cost families C1-C4")
    sh.text(0.22, y1 - 0.20, "Rejection F1 is N/A for Exact BOT, BOT, UOT (entropic) and the native pipelines: they output no "
            "rejection decision.", fontsize=fs.FS_ANNOT, color=fs.INK, va="top")
    x = xpos()
    off = {"C1": 0.0, "C2": -0.12, "C3": 0.06, "C4": 0.12}   # small dodge so the SD bars stay readable
    axw, axh = 3.02, 0.76
    for ci, (case, col, side, title) in enumerate(CASES):
        xa = 0.52 + ci * 3.62
        for ri, (v, ls) in enumerate(((UOTV, "-"), (BOTV, (0, (3.0, 1.6))))):
            ya = y0 + 1.48 - ri * 1.12
            ax = sh.ax(xa, ya, axw, axh); fs.tidy(ax)
            d = summ[(summ.case == case) & (summ.method == v)]
            ref = d[d.cost == "C1"].set_index("level").reindex(LV_B)
            for blk in (slice(0, 5), slice(5, 8), slice(8, 11)):   # reject-all F1 (per-level mean), dashed, per block
                ax.plot(x[blk], ref.reject_all_f1_mean.values[blk], **fs.REF_KW, zorder=2)
            for c in COSTS[::-1]:
                st = COST_STYLE[c]
                q = d[d.cost == c].set_index("level").reindex(LV_B)
                for blk in (slice(0, 5), slice(5, 8), slice(8, 11)):
                    ax.errorbar(x[blk] + off[c], q.f1_mean.values[blk], yerr=q.f1_sd.fillna(0).values[blk], color=st["color"],
                                lw=st["lw"], ls=ls, marker=st["marker"], ms=st["ms"], mfc=st["color"] if v == UOTV else "white",
                                mec=st["color"], mew=0.7, elinewidth=0.55, capsize=1.0, zorder=st["z"])
            for xv in (4.75, 8.25):
                ax.axvline(xv, color=fs.GUIDE, lw=0.6, zorder=0)
            ax.set_xlim(-0.4, 11.4); ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
            ax.set_xticks(x); ax.set_xticklabels(xlabels(), fontsize=fs.FS_TICK - 0.5)
            ax.set_ylabel(f"{v.replace('ConfidenceOT-', 'ConfidenceOT-')}\nRejection F1", labelpad=2, fontsize=fs.FS_AXLAB - 0.4)
            for xm, lab in ((6.5, "L6: source keeps"), (10.0, "L6: target keeps")):
                ax.text(xm, -0.30, lab, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=fs.FS_TICK - 0.5,
                        color=fs.INK)
            if ri == 0:
                ax.set_title(title, pad=3, fontsize=fs.FS_ANNOT + 0.4)
    h = [Line2D([], [], color=COST_STYLE[c]["color"], lw=COST_STYLE[c]["lw"], marker=COST_STYLE[c]["marker"],
                ms=COST_STYLE[c]["ms"], label=COST_NAME[c]) for c in COSTS]
    h += [Line2D([], [], **fs.REF_KW, label="reject-all F1"),
          Line2D([], [], color=fs.INK, lw=0.9, marker="o", ms=2.4, label="UOT gate (solid)"),
          Line2D([], [], color=fs.INK, lw=0.9, ls=(0, (3.0, 1.6)), marker="o", ms=2.4, mfc="white", label="BOT gate (dashed, open)")]
    kw = dict(loc="upper left", frameon=False, fontsize=fs.FS_LEGEND - 0.6, handlelength=1.8, columnspacing=1.2,
              handletextpad=0.35, borderaxespad=0.0)
    sh.fig.add_artist(sh.fig.legend(handles=h[:4], bbox_to_anchor=(0.22 / sh.W, (y1 - 0.36) / sh.H), ncol=4, **kw))
    sh.fig.legend(handles=h[4:], bbox_to_anchor=(0.22 / sh.W, (y1 - 0.52) / sh.H), ncol=3, **kw)


def main():
    fs.apply()
    pf, summ = load_f1()
    bars, dis = F.load_bars_dis(SRC, names=("c_d_e_correct_group_share.tsv", "f_disjoint_matched_mass.tsv"))
    sh = fs.Sheet(7.2, H, "Figure2_F1")
    v2.panel_a(F.Shifted(sh, H - 5.40))
    F.method_key(sh, y0=7.25 + (H - 9.05), title="Methods in c-f (same colours in every panel)")
    panel_b(sh, summ, 4.86, 7.95)
    F.bars_panel(sh, bars, "all_shared", "c", 3.64, "All populations shared: correct-group share of the matched mass")
    F.bars_panel(sh, bars, "population_lost", "d", 2.44, "Source population lost: correct-group share of the matched mass")
    F.bars_panel(sh, bars, "population_emerged", "e", 1.24, "Target population emerged: correct-group share of the matched mass")
    F.disjoint_panel(sh, dis, "f", 0.04, "No population shared: matched mass (every match joins different populations; lower is better)")
    sh.save(OUT)


if __name__ == "__main__":
    main()

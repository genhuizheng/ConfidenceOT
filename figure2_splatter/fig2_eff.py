"""Figure 2 on the unified effective coupling (user 2026-12-21; PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md section 18).
Plotting only; every value comes from p2_eff.py's EFF_summary_by_level.tsv / EFF_per_fit.tsv.

    python figure2_splatter/fig2_eff.py --eff DIR [--out DIR]

Effective coupling for every method: pi_eff = diag(delta) pi diag(eta) (ConfidenceOT: native binary gates; every other
method: r >= 0.5 on the common scale, the rule its Rejection F1 uses); no renormalisation, no Post-OT.
Main sheet (Figure2_eff): a design (panel_a_design.draw_R2, unchanged), method key, then
  b Case 1 false rejection rate (pooled over both sides)      c / d Case 2 lost (source) / emerged (target) Rejection F1
  e / f Case 3 source / target Rejection F1                    g / h / i Matching accuracy, Case 1 / Case 2 lost / emerged
  Matching accuracy = sum pi_eff 1(g_i = g_j) / sum pi_eff, no capacity clipping, N/A when the effective mass is 0.
  Settings L0-L5 + L6 source keeps 0.75 / 0.5 / 0.25.
Supplementary: Figure2_eff_supplementary (the same eight quantities, all 12 settings) and Figure2_eff_coverage (effective
  transported mass and retained cell fraction for Cases 1-2, all 12 settings; read with g-i).
Bars: mean over the DEFINED replicates (s.d. over them); a bar with fewer than 3 defined replicates carries the number
  of defined replicates above it; no bar and a cross at 0 when none is defined (N/A). Flagged replicates (moscot
  non-convergence, CINEMA-OT marginals) are kept in the mean and cross-hatched, as before. Methods: ConfidenceOT-UOT /
  -BOT and the external benchmark (the internal BOT / UOT baselines stay in the tables). No reference line.
The earlier Figure 2 versions (out_phase2_20261221, out_phase2_massf1_20261221, out_phase2_v3_20261221) are kept.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ap = argparse.ArgumentParser()
ap.add_argument("--eff", required=True, help="p2_eff.py eval output (EFF_summary_by_level.tsv)")
ap.add_argument("--out", default=str(HERE / "out_eff_20261221"))
ap.add_argument("--allow-pending", action="store_true", help="layout test only: draw while refits are pending")
args = ap.parse_args()
_argv = sys.argv
sys.argv = [sys.argv[0], "--out", args.out]          # fig2_phase2 parses its own arguments at import
sys.path.insert(0, str(HERE))
import fig2_phase2 as f2  # noqa: E402
sys.argv = _argv
fs = f2.fs
from matplotlib.patches import Rectangle  # noqa: E402

EFF, OUT = Path(args.eff), Path(args.out)
SRC = OUT / "source_data"
PANELS = [  # readout (p2_eff.PRIMARY label), title, y label
    ("Case 1 FRR", "False rejection rate, Case 1 all populations shared (both sides)", "FRR"),
    ("Case 2 lost Rejection F1", "Rejection F1, Case 2 source population lost (source side)", "Rejection F1"),
    ("Case 2 emerged Rejection F1", "Rejection F1, Case 2 target population emerged (target side)", "Rejection F1"),
    ("Case 3 source Rejection F1", "Rejection F1, Case 3 no population shared (source side)", "Rejection F1"),
    ("Case 3 target Rejection F1", "Rejection F1, Case 3 no population shared (target side)", "Rejection F1"),
    ("Case 1 Matching accuracy", "Matching accuracy, Case 1 all populations shared", "Accuracy"),
    ("Case 2 lost Matching accuracy", "Matching accuracy, Case 2 source population lost", "Accuracy"),
    ("Case 2 emerged Matching accuracy", "Matching accuracy, Case 2 target population emerged", "Accuracy"),
]
COVER = [  # (case, column, title, y label, y max)
    ("all_shared", "M_eff", "Effective transported mass, Case 1", "Effective mass", 1.0),
    ("population_lost", "M_eff", "Effective transported mass, Case 2 source population lost", "Effective mass", 1.0),
    ("population_emerged", "M_eff", "Effective transported mass, Case 2 target population emerged", "Effective mass", 1.0),
    ("all_shared", "retained_fraction_source", "Retained cell fraction, Case 1 (source side)", "Retained fraction", 1.0),
    ("population_lost", "retained_fraction_source", "Retained cell fraction, Case 2 lost (source side)", "Retained fraction", 1.0),
    ("population_emerged", "retained_fraction_target", "Retained cell fraction, Case 2 emerged (target side)",
     "Retained fraction", 1.0),
]


def table() -> pd.DataFrame:
    s = pd.read_csv(EFF / "EFF_summary_by_level.tsv", sep="\t")
    pend = int(s[s.primary].pending_refit_replicates.sum())
    assert pend == 0 or args.allow_pending, f"{pend} primary replicate values still pending refit"
    return s


def pick(s, readout=None, case=None, column=None):
    d = s[s.readout == readout] if readout else s[(s.case == case) & (s.column == column)]
    return d.set_index(["level", "method"])


def bars(sh, d, letter, y0, title, ylab, levels, ymax=1.0):
    x0, x1, y1 = 0.0, 7.2, y0 + f2.PH
    sh.panel(letter, x0, y0, x1, y1, title)
    ax = sh.ax(0.50, y0 + 0.26, 6.62, f2.PH - 0.46); fs.tidy(ax)
    nm, gw = len(f2.METHODS), 0.86
    w = gw / nm
    for i, lv in enumerate(levels):
        for j, mth in enumerate(f2.METHODS):
            x = i + (j - (nm - 1) / 2) * w
            r = d.loc[(lv, mth)]
            c = f2.COL[mth]
            assert r.replicates == 3 and (r.pending_refit_replicates == 0 or args.allow_pending), (lv, mth)
            nd = int(r.defined_replicates)
            part = r.flagged_replicates > 0
            if nd == 0:                                          # N/A on every replicate: no bar
                ax.plot(x, 0.035 * ymax, marker="x", ms=2.6, mew=0.7, color=c, ls="none", clip_on=False, zorder=3)
                continue
            m = r.mean_defined
            hatch = "//////" if mth == f2.BOTV else ("xxxx" if part else None)
            fc = "white" if mth == f2.BOTV else c
            ec = c if mth == f2.BOTV else (fs.INK if part else c)
            if m == 0:
                ax.plot([x - w * 0.46, x + w * 0.46], [0, 0], color=fs.INK, lw=0.9, solid_capstyle="butt", zorder=3,
                        clip_on=False)
            else:
                ax.bar(x, m, w * 0.92, color=fc, edgecolor=ec, lw=0.4 if part and mth != f2.BOTV else 0.6, hatch=hatch,
                       zorder=2)
            if pd.notna(r.sd_defined) and r.sd_defined > 0:
                ax.errorbar(x, m, yerr=r.sd_defined, color=fs.INK, lw=0.45, capsize=0.8, zorder=3)
            if nd < 3:
                top = m + (r.sd_defined if pd.notna(r.sd_defined) else 0)
                ax.text(x, min(top, ymax) + 0.03 * ymax, str(nd), ha="center", va="bottom", fontsize=fs.FS_SMALL,
                        color=fs.INK, zorder=4)
    ax.set_xticks(range(len(levels))); ax.set_xticklabels([f2.LVS[v] for v in levels], fontsize=fs.FS_TICK - 0.8)
    ax.set_xlim(-0.5, len(levels) - 0.5)
    ax.set_ylim(0, 1.05 * ymax); ax.set_yticks(np.linspace(0, ymax, 5))
    ax.set_ylabel(ylab, labelpad=2)
    for i in range(1, len(levels)):
        major = i == 6 or levels[i] == "L6_cells0p75_target"
        ax.axvline(i - 0.5, color=fs.INK if major else fs.GUIDE, lw=0.6 if major else 0.5, zorder=0)


def key(sh, y0, h=1.00):
    """One key for every bar panel (they share all encodings)."""
    ax = sh.ax(0.0, y0, 7.2, h); ax.set_xlim(0, 7.2); ax.set_ylim(0, h); fs.blank(ax)
    f = fs.FS_LEGEND
    for cx, head, ms in ((0.30, "ConfidenceOT (selected preprocessing, W_full, min MNN gate)", f2.COT[::-1]),
                         (2.85, "External benchmark (authors' pipelines)", f2.EXTERNAL)):
        ax.text(cx, h - 0.04, head, fontsize=fs.FS_ANNOT, color=fs.INK, va="top")
        for i, mth in enumerate(ms):
            y = h - 0.26 - (i % 2) * 0.16
            xx = cx + (i // 2) * 1.40
            f2.bar_swatch(ax, xx, y, mth)
            ax.text(xx + 0.25, y, mth + {f2.UOTV: " (main)"}.get(mth, ""), fontsize=f, va="center", color=fs.INK)
    yb = h - 0.26 - 2 * 0.16 - 0.04
    ax.add_patch(Rectangle((0.30, yb - 0.05), 0.18, 0.1, fc=f2.COL["moscot balanced"], ec=fs.INK, lw=0.4, hatch="xxxx"))
    ax.text(0.55, yb, "≥ 1 replicate flagged (not converged / marginals not met); kept in the mean", fontsize=f,
            va="center", color=fs.INK)
    ax.errorbar(5.05, yb, yerr=0.05, color=fs.INK, lw=0.45, capsize=0.8)
    ax.text(5.15, yb, "mean ± s.d. over defined replicates", fontsize=f, va="center", color=fs.INK)
    yc = yb - 0.17
    ax.text(0.39, yc, "2", ha="center", va="center", fontsize=fs.FS_SMALL, color=fs.INK)
    ax.text(0.55, yc, "number of defined replicates when fewer than 3 (N/A = no effective mass)", fontsize=f,
            va="center", color=fs.INK)
    ax.plot(4.05, yc, marker="x", ms=2.6, mew=0.7, color=fs.INK, ls="none")
    ax.text(4.17, yc, "N/A in every replicate", fontsize=f, va="center", color=fs.INK)
    ax.plot([5.55, 5.73], [yc, yc], color=fs.INK, lw=0.9, solid_capstyle="butt")
    ax.text(5.80, yc, "value 0", fontsize=f, va="center", color=fs.INK)


def sheet(s, name, levels, letters, panels, with_a=False):
    n = len(panels)
    key_h, a_h = 0.86, 3.00
    f2.PH = 0.98 if with_a else 1.08
    top_h = (a_h + 0.06 + key_h) if with_a else key_h
    H = top_h + 0.10 + n * f2.PH + 0.10
    sh = fs.Sheet(7.2, H, name)
    if with_a:
        import panel_a_design as pad
        ya = H - a_h
        ax = sh.ax(0, ya, 7.2, a_h); ax.set_xlim(0, 7.2); ax.set_ylim(0, a_h); ax.axis("off")
        pad.draw_R2(ax, 7.2, a_h)
        sh.panels["a"] = (0.0, ya, 7.2, H)
    key(sh, H - top_h - 0.05, key_h)
    y = H - top_h - 0.15
    for letter, p in zip(letters, panels):
        y -= f2.PH
        d, title, ylab, ymax = p
        bars(sh, d, letter, y, title, ylab, levels, ymax)
    sh.save(OUT)


def main():
    fs.apply()
    SRC.mkdir(parents=True, exist_ok=False)
    s = table()
    s.to_csv(SRC / "EFF_summary_by_level.tsv", sep="\t", index=False)
    main_p = [(pick(s, readout=ro), t, yl, 1.0) for ro, t, yl in PANELS]
    sheet(s, "Figure2_eff", f2.LV9, "bcdefghi", main_p, with_a=True)
    sheet(s, "Figure2_eff_supplementary", f2.LV, "abcdefgh", main_p)
    cov = [(pick(s, case=c, column=col), t, yl, ym) for c, col, t, yl, ym in COVER]
    sheet(s, "Figure2_eff_coverage", f2.LV, "abcdef", cov)


if __name__ == "__main__":
    main()

"""Figure 2 from the Phase 2 evaluation (user 2026-12-21). Read-only on the Phase 2 tables; plotting only.

    python figure2_splatter/fig2_phase2.py [--res DIR] [--cells DIR] [--out DIR]

Visual template: the wide grouped-bar design of fig2_splatter.py (bars_panel): one group per difficulty setting, one bar per
method, the same method colours, the ConfidenceOT-BOT white bar with diagonal hatching, the same group width (0.86) and
error-bar style (ink, 0.45 pt, cap 0.8). Nothing numerical is taken from the earlier figures: every value comes from
the Phase 2 tables (PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md sections 6-7), and no reference line is drawn.

Values (Rejection F1: unified_metrics.py via PRIMARY_per_fit.tsv; Mass-F1: p2_mass_f1.py via massf1/PRIMARY_massf1.tsv):
  Rejection F1   ConfidenceOT: effective gate; every other method: relative transported mass r < 0.5.
  Mass-F1        (user 2026-12-21, replaces CMR) over the shared populations S, with A_g / B_g the group masses of the
                 independent coupling and m_g the coupling's mass from group g to group g:
                 M* = sum_S min(A_g, B_g); TP_m = sum_S min(m_g, A_g, B_g); M_eff = total mass of the effective coupling;
                 FP_m = M_eff - TP_m; FN_m = M* - TP_m; Mass-F1 = 2 TP_m / (2 TP_m + FP_m + FN_m) = 2 TP_m / (M_eff + M*).
                 Effective coupling: ConfidenceOT the retained x retained block, every other method its whole coupling;
                 no 0.5 cutoff. The CMR version of this figure is archived in out_phase2_20261221/.
  Each bar: mean over ALL replicates (101-103) of that setting, error bar s.d. over them (user 2026-12-21: a replicate
  that did not converge is never dropped by assumption). Cross-hatching marks a bar with at least one flagged replicate
  (moscot reported non-convergence, or a CINEMA-OT plan that did not meet its marginals); the flagged values are in
  the mean. The means without the flagged replicates are kept in the source data (mean_without_flagged).
Methods (user 2026-12-21): ConfidenceOT-UOT / -BOT and the external benchmark (moscot x3, CINEMA-OT x2, WOT); the
  internal BOT / UOT baselines (Exact BOT, Entropic BOT, Entropic UOT) are not drawn (their values stay in the tables).
Main sheet (Figure2_phase2): a = the redesigned schematic (panel_a_design.draw_R2), then the method key as its own
strip; b-e Rejection F1 (Case 2 lost source side, Case 2
emerged target side, Case 3 source side, Case 3 target side); f-h Mass-F1 (Case 1, Case 2 lost, Case 2 emerged); settings
L0-L5 and L6 source keeps 0.75 / 0.5 / 0.25 (user 2026-12-21: the L6 target-keeps settings go to the supplement).
Supplementary sheet (Figure2_phase2_supplementary): the same seven quantities over all 12 settings.
Cell-level sheet (Figure2_phase2_cells): ConfidenceOT-UOT gate against the truth on L5 rep 101, both Case 2 directions
(median-F1 rule), UMAP of the selected-configuration coordinates the gate was fitted on (p2_cell_level.py, TACC).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "report_20261118"))
sys.path.insert(0, str(HERE))
import figstyle as fs  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

RES0 = ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220"
ap = argparse.ArgumentParser()
ap.add_argument("--res", default=str(RES0 / "out_v1"))
ap.add_argument("--cells", default=str(RES0 / "cell_level_v2"))
ap.add_argument("--out", default=str(HERE / "out_phase2_v3_20261221"))
args = ap.parse_args()
RES, CELLS, OUT = Path(args.res), Path(args.cells), Path(args.out)
SRC = OUT / "source_data"

LV = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"] + \
     [f"L6_cells{f}_{s}" for s in ("source", "target") for f in ("0p75", "0p5", "0p25")]
LV9 = LV[:9]                     # main figure: L0-L5 + L6 source keeps 0.75 / 0.5 / 0.25 (user 2026-12-21)
assert LV9[6:] == ["L6_cells0p75_source", "L6_cells0p5_source", "L6_cells0p25_source"]
LVS = {v: v.split("_")[0] if not v.startswith("L6") else f"L6\n{v.split('_')[2][0].upper()} {v.split('_')[1][5:].replace('p', '.')}"
       for v in LV}
UOTV, BOTV = "ConfidenceOT-UOT", "ConfidenceOT-BOT"
SELECTED = ["Exact BOT", "Entropic BOT", "Entropic UOT"]
COT = [BOTV, UOTV]
INTERNAL = COT                   # internal BOT / UOT baselines (SELECTED) not drawn (user 2026-12-21)
EXTERNAL = ["WOT", "moscot balanced", "moscot temporal", "moscot unbalanced", "CINEMA-OT tutorial", "CINEMA-OT default"]
METHODS = INTERNAL + EXTERNAL
# the template's colours (fig2_splatter.COL / fig2_v2_n5000.MCOL), renamed: BOT (entropic) -> Entropic BOT,
# UOT (entropic) -> Entropic UOT
COL = {"Exact BOT": "#7A6A53", "Entropic BOT": fs.METHOD["Balanced OT"], "Entropic UOT": fs.METHOD["UOT"],
       BOTV: fs.METHOD["ConfidenceOT"], UOTV: fs.METHOD["ConfidenceOT"],
       "WOT": "#8FB0C6", "moscot balanced": "#6E8E7D", "moscot temporal": "#A9C4A0", "moscot unbalanced": "#3E6B55",
       "CINEMA-OT tutorial": "#BCA177", "CINEMA-OT default": "#E3D3A8"}
MF1_LAB = "Mass-F1"
PANELS = [  # letter, readout in PRIMARY_per_fit, title, y label
    ("b", "Case 2 lost F1 (source)", "Rejection F1, Case 2 source population lost (source side)", "Rejection F1"),
    ("c", "Case 2 emerged F1 (target)", "Rejection F1, Case 2 target population emerged (target side)", "Rejection F1"),
    ("d", "Case 3 F1 (source)", "Rejection F1, Case 3 no population shared (source side)", "Rejection F1"),
    ("e", "Case 3 F1 (target)", "Rejection F1, Case 3 no population shared (target side)", "Rejection F1"),
    ("f", "Case 1 Mass-F1", "Mass-F1, Case 1 all populations shared", MF1_LAB),
    ("g", "Case 2 lost Mass-F1", "Mass-F1, Case 2 source population lost", MF1_LAB),
    ("h", "Case 2 emerged Mass-F1", "Mass-F1, Case 2 target population emerged", MF1_LAB),
]
OUTCOME = {"correct retention": fs.NEUTRAL, "missed rejection": fs.FALSE_RET, "correct rejection": fs.REJECT,
           "false rejection": fs.FALSE_REJ}


# ------------------------------------------------------------------------------------------------------------ data
def bar_table() -> pd.DataFrame:
    p = pd.concat([pd.read_csv(RES / "PRIMARY_per_fit.tsv", sep="\t"),
                   pd.read_csv(RES / "massf1" / "PRIMARY_massf1.tsv", sep="\t")], ignore_index=True)
    rows = []
    for _, ro, _, _ in PANELS:
        for m in METHODS:
            for lv in LV:
                d = p[(p.readout == ro) & (p.method == m) & (p.level == lv)].sort_values("replicate")
                assert len(d) == 3, (ro, m, lv, len(d))
                ok = d[~d.excluded & d.value.notna()]
                v = d[d.value.notna()]
                rows.append({"readout": ro, "method": m, "level": lv, "replicates": len(d), "with_value": len(v),
                             "flagged_replicates": int(d.excluded.sum()),
                             "mean": v.value.mean() if len(v) else np.nan,
                             "sd": v.value.std() if len(v) >= 2 else np.nan,
                             "mean_without_flagged": ok.value.mean() if len(ok) else np.nan,
                             "sd_without_flagged": ok.value.std() if len(ok) >= 2 else np.nan,
                             "flags": " | ".join(sorted(set(d.flag.dropna().astype(str)))),
                             "values_by_replicate": "; ".join(f"{int(r)}:{v_:.6f}{' (flagged)' if e else ''}"
                                                              for r, v_, e in zip(d.replicate, d.value, d.excluded))})
    t = pd.DataFrame(rows)
    # cross-check against the collector's own summary (same filter rule)
    s = pd.concat([pd.read_csv(RES / "SUMMARY_by_level.tsv", sep="\t"),
                   pd.read_csv(RES / "massf1" / "SUMMARY_massf1_by_level.tsv", sep="\t")],
                  ignore_index=True).rename(columns={"mean": "mean_s"})
    c = t.merge(s[["method", "level", "readout", "mean_s", "mean_all"]], on=["method", "level", "readout"], how="left")
    assert np.allclose(c["mean"].fillna(-9), c.mean_all.fillna(-9), atol=1e-12)
    assert np.allclose(c.mean_without_flagged.fillna(-9), c.mean_s.fillna(-9), atol=1e-12)
    return t


# --------------------------------------------------------------------------------------------------------- panels
def bar_swatch(ax, x, y, mth, w=0.18, h=0.1):
    c = COL[mth]
    if mth == BOTV:
        ax.add_patch(Rectangle((x, y - h / 2), w, h, fc="white", ec=c, lw=0.8, hatch="//////"))
    else:
        ax.add_patch(Rectangle((x, y - h / 2), w, h, fc=c, ec=c, lw=0.5))


def method_key(sh, y0, h=1.00):
    """One key for every bar panel (they share all encodings)."""
    ax = sh.ax(0.0, y0, 7.2, h); ax.set_xlim(0, 7.2); ax.set_ylim(0, h); fs.blank(ax)
    f = fs.FS_LEGEND
    cols = ((0.30, "ConfidenceOT (selected preprocessing, W_full, min MNN gate)", COT[::-1]),
            (2.85, "External benchmark (authors' pipelines)", EXTERNAL))
    for cx, head, ms in cols:
        ax.text(cx, h - 0.04, head, fontsize=fs.FS_ANNOT, color=fs.INK, va="top")
        for i, mth in enumerate(ms):
            y = h - 0.26 - (i % 2) * 0.16
            xx = cx + (i // 2) * 1.40
            bar_swatch(ax, xx, y, mth)
            ax.text(xx + 0.25, y, mth + {UOTV: " (main)"}.get(mth, ""), fontsize=f, va="center", color=fs.INK)
    yb = h - 0.26 - 2 * 0.16 - 0.04
    ax.add_patch(Rectangle((0.30, yb - 0.05), 0.18, 0.1, fc=COL["moscot balanced"], ec=fs.INK, lw=0.4, hatch="xxxx"))
    ax.text(0.55, yb, "≥ 1 replicate flagged (did not converge, or marginals not met); kept in the mean",
            fontsize=f, va="center", color=fs.INK)
    ax.plot([4.85, 5.03], [yb, yb], color=fs.INK, lw=0.9, solid_capstyle="butt")
    ax.text(5.10, yb, "value 0", fontsize=f, va="center", color=fs.INK)
    ax.errorbar(5.85, yb, yerr=0.05, color=fs.INK, lw=0.45, capsize=0.8)
    ax.text(5.95, yb, "mean ± s.d., 3 replicates", fontsize=f, va="center", color=fs.INK)


def bars_panel(sh, t, readout, letter, y0, title, ylab, levels):
    x0, x1, y1 = 0.0, 7.2, y0 + PH
    sh.panel(letter, x0, y0, x1, y1, title)
    ax = sh.ax(0.50, y0 + 0.26, 6.62, PH - 0.46); fs.tidy(ax)
    d = t[t.readout == readout].set_index(["level", "method"])
    nm, gw = len(METHODS), 0.86
    w = gw / nm
    for i, lv in enumerate(levels):
        for j, mth in enumerate(METHODS):
            x = i + (j - (nm - 1) / 2) * w
            r = d.loc[(lv, mth)]
            c = COL[mth]
            assert r.with_value == 3, (readout, lv, mth)   # every replicate has a value; none is dropped
            part = r.flagged_replicates > 0
            hatch = "//////" if mth == BOTV else ("xxxx" if part else None)
            fc = "white" if mth == BOTV else c
            ec = c if mth == BOTV else (fs.INK if part else c)
            if r["mean"] == 0:
                ax.plot([x - w * 0.46, x + w * 0.46], [0, 0], color=fs.INK if not part else fs.INK, lw=0.9,
                        solid_capstyle="butt", zorder=3, clip_on=False)
            else:
                ax.bar(x, r["mean"], w * 0.92, color=fc, edgecolor=ec, lw=0.4 if part and mth != BOTV else 0.6,
                       hatch=hatch, zorder=2)
            if pd.notna(r.sd) and r.sd > 0:
                ax.errorbar(x, r["mean"], yerr=r.sd, color=fs.INK, lw=0.45, capsize=0.8, zorder=3)
    ax.set_xticks(range(len(levels))); ax.set_xticklabels([LVS[v] for v in levels], fontsize=fs.FS_TICK - 0.8)
    ax.set_xlim(-0.5, len(levels) - 0.5)
    ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel(ylab, labelpad=2)
    for i in range(1, len(levels)):
        major = i == 6 or levels[i] == "L6_cells0p75_target"
        ax.axvline(i - 0.5, color=fs.INK if major else fs.GUIDE, lw=0.6 if major else 0.5, zorder=0)


PH = 1.12                              # height of one bar panel (inches)


def panel_a(sh, y0, h, w=4.40):
    """Benchmark design, checked against the Phase 2 generation records (generation.json of rep101, 2026-12-21) and the
    unit sizes in RECORDS.tsv: 5 groups, 10,000 genes, 5,000 cells per side generated; a case removes whole groups from
    one side (no resampling). L1 target library size lowered (median nCount target / source 0.50); L2 + dropout on both
    sides; L3 + batch effect; L4 + Group 1 perturbed on the target (1,007 of 10,000 genes); L5 + target proportions
    0.40 / 0.25 / 0.15 / 0.12 / 0.08 (source 0.2 each); L6 = L5 with one side keeping 0.75 / 0.5 / 0.25 of its cells."""
    import glyphs as g
    from matplotlib.patches import Circle
    sh.panel("a", 0.0, y0, w, y0 + h, "Benchmark design (Splatter, known truth; schematic)")
    ah = h - 0.24
    ax = sh.ax(0.04, y0 + 0.02, w - 0.06, ah); ax.set_xlim(0, w - 0.06); ax.set_ylim(0, ah); fs.blank(ax)
    sz = fs.FS_ANNOT
    # ---------------- cases: which groups each side holds; red ring = no counterpart (must be rejected)
    xs0, xt0, dx, r, xr = 1.00, 1.42, 0.068, 0.023, 1.84
    top = ah - 0.07
    g.label(ax, xs0 + 2 * dx, top, "Source", color=fs.SRC, size=sz)
    g.label(ax, xt0 + 2 * dx, top, "Target", color=fs.TGT, size=sz)
    g.label(ax, xr, top, "Readouts", ha="left", size=sz)
    cases = [("Case 1", "all shared", [1, 2, 3, 4, 5], [1, 2, 3, 4, 5], ["Mass-F1"]),
             ("Case 2", "source population lost", [1, 2, 3, 4, 5], [1, 2, 3, 4], ["F1 (source side)", "Mass-F1"]),
             ("Case 2", "target population emerged", [1, 2, 3, 4], [1, 2, 3, 4, 5], ["F1 (target side)", "Mass-F1"]),
             ("Case 3", "no population shared", [1, 2], [3, 4, 5], ["F1 (source side)", "F1 (target side)"])]
    step = 0.27
    lead = sz * 1.32 / 72
    for i, (c, sub, s_, t_, ro) in enumerate(cases):
        y = top - 0.20 - i * step
        g.label(ax, 0.0, y + 0.05, c, ha="left", size=sz)
        g.label(ax, 0.0, y - 0.06, sub, ha="left", color=fs.INK)
        for x_, mine, other in ((xs0, s_, t_), (xt0, t_, s_)):
            for k in range(1, 6):
                cx = x_ + (k - 1) * dx
                if k in mine:
                    g.cell(ax, cx, y, r, fs.POP[k - 1], nucleus=False)
                    if k not in other:
                        ax.add_patch(Circle((cx, y), r + 0.007, fc="none", ec=fs.REJECT, lw=0.75, zorder=5))
                else:
                    ax.add_patch(Circle((cx, y), r, fc="white", ec=fs.NEUTRAL, lw=0.5, ls=(0, (1.2, 1.0)), zorder=4))
        for j, line in enumerate(ro):
            g.label(ax, xr, y + (len(ro) - 1) * lead / 2 - j * lead, line, ha="left")
        if i < 3:
            g.rule(ax, 0.0, 2.56, y - step / 2)
    yk = top - 0.20 - 3 * step - 0.22
    for k in range(5):
        g.cell(ax, 0.03 + k * 0.20, yk, 0.022, fs.POP[k], nucleus=False)
        g.label(ax, 0.065 + k * 0.20, yk, f"G{k + 1}", ha="left")
    yk2 = yk - 0.15
    g.cell(ax, 0.03, yk2, 0.022, fs.POP[4], nucleus=False)
    ax.add_patch(Circle((0.03, yk2), 0.030, fc="none", ec=fs.REJECT, lw=0.8, zorder=5))
    g.label(ax, 0.075, yk2, "no counterpart: should be rejected", ha="left")
    ax.add_patch(Circle((1.33, yk2), 0.022, fc="white", ec=fs.NEUTRAL, lw=0.5, ls=(0, (1.2, 1.0)), zorder=4))
    g.label(ax, 1.375, yk2, "group removed from this side", ha="left")
    # ---------------- difficulty settings (cumulative)
    xl, xi, xt = 2.70, 2.96, 3.11
    g.label(ax, xl, top, "Difficulty settings (cumulative)", ha="left", size=sz)
    rows = [("L0", ["no technical difference"]), ("L1", ["target depth × 0.5"]), ("L2", ["+ dropout (both sides)"]),
            ("L3", ["+ batch effect"]), ("L4", ["+ Group 1 perturbed on the", "target (10% of genes)"]),
            ("L5", ["+ target proportions", "40 / 25 / 15 / 12 / 8%"]),
            ("L6", ["+ one side keeps 75 / 50 / 25%", "of its cells"])]
    ys = np.linspace(top - 0.20, 0.30, len(rows))
    s = 0.058
    for (l, txt), y in zip(rows, ys):
        g.label(ax, xl, y, l, ha="left", size=sz)
        if l in ("L0", "L1"):
            ht = 2 * s if l == "L0" else s
            ax.add_patch(Rectangle((xi - 0.06, y - s), 0.05, 2 * s, fc=g.tint(fs.SRC, 0.8), ec="none"))
            ax.add_patch(Rectangle((xi + 0.01, y - s), 0.05, ht, fc=g.tint(fs.TGT, 0.8), ec="none"))
            ax.plot([xi - 0.08, xi + 0.08], [y - s, y - s], color=fs.INK, lw=0.45)
        elif l == "L2":
            g.matrix_icon(ax, xi, y, s, fs.TGT, rows=4, cols=5, seed=4, holes=0.4)
        elif l == "L3":
            rng = np.random.default_rng(3)
            ax.scatter(xi - 0.035 + rng.normal(0, 0.016, 10), y + 0.022 + rng.normal(0, 0.014, 10), s=2.2, color=fs.SRC, lw=0)
            ax.scatter(xi + 0.035 + rng.normal(0, 0.016, 10), y - 0.022 + rng.normal(0, 0.014, 10), s=2.2, color=fs.TGT, lw=0)
        elif l == "L4":
            g.cell(ax, xi - 0.045, y, 0.024, fs.POP[0], nucleus=False)
            g.arrow(ax, xi - 0.014, y, xi + 0.020, y, color=fs.POP[0], lw=0.6, ms=4)
            g.cell(ax, xi + 0.053, y, 0.024, fs.POP[0], nucleus=False)
        elif l == "L5":   # proportions to scale: source 0.2 each (top), target 0.40 / 0.25 / 0.15 / 0.12 / 0.08 (bottom)
            for row_y, props, col in ((y + 0.036, [0.2] * 5, fs.SRC), (y - 0.036, [0.40, 0.25, 0.15, 0.12, 0.08], fs.TGT)):
                ax.plot([xi - 0.10, xi - 0.10], [row_y - 0.022, row_y + 0.022], color=col, lw=1.4, solid_capstyle="butt")
                xx = xi - 0.075
                for k, f in enumerate(props):
                    ax.add_patch(Rectangle((xx, row_y - 0.022), 0.15 * f, 0.044, fc=fs.POP[k], ec="white", lw=0.3))
                    xx += 0.15 * f
        else:   # L6: one side with fewer cells
            for k in range(4):
                for r_ in range(2):
                    ax.scatter(xi - 0.075 + 0.022 * k, y + 0.025 - 0.05 * r_, s=2.4, color=fs.SRC, lw=0)
            ax.scatter([xi + 0.04, xi + 0.06], [y, y], s=2.4, color=fs.TGT, lw=0)
        for j, line in enumerate(txt):
            g.label(ax, xt, y + (len(txt) - 1) * lead / 2 - j * lead, line, ha="left")
    g.label(ax, xl, 0.08, "3 replicates per setting (101-103)", ha="left")


def side_key(sh, x0, y0, w, h):
    """The method key beside panel a: one key for every bar panel (they share all encodings)."""
    ax = sh.ax(x0, y0, w, h); ax.set_xlim(0, w); ax.set_ylim(0, h); fs.blank(ax)
    f = fs.FS_LEGEND - 0.4
    lead = f * 1.32 / 72
    y = h - 0.04
    ax.text(0.0, y, "ConfidenceOT\n(selected preprocessing,\nW_full, min MNN gate)", fontsize=f, color=fs.INK, va="top",
            linespacing=1.2)
    y -= 3 * lead + 0.10
    for mth in COT[::-1]:
        bar_swatch(ax, 0.0, y, mth, w=0.16, h=0.09)
        ax.text(0.22, y, mth + (" (main)" if mth == UOTV else ""), fontsize=f, va="center", color=fs.INK)
        y -= 0.125
    y -= 0.06
    ax.text(0.0, y + 0.06, "Standard OT (C2 preprocessing)", fontsize=f, color=fs.INK, va="top")
    y -= 0.14
    for mth in SELECTED:
        bar_swatch(ax, 0.0, y, mth, w=0.16, h=0.09)
        ax.text(0.22, y, mth + (" (ε = 0)" if mth == "Exact BOT" else ""), fontsize=f, va="center", color=fs.INK)
        y -= 0.125
    y_left_end = y
    x2 = w * 0.52
    y = h - 0.04
    ax.text(x2, y, "Native pipelines\n(authors' preprocessing)", fontsize=f, color=fs.INK, va="top", linespacing=1.2)
    y -= 2 * lead + 0.10
    for mth in EXTERNAL:
        bar_swatch(ax, x2, y, mth, w=0.16, h=0.09)
        ax.text(x2 + 0.22, y, mth, fontsize=f, va="center", color=fs.INK)
        y -= 0.125
    y = min(y, y_left_end) - 0.02
    ax.add_patch(Rectangle((0.0, y - 0.045), 0.16, 0.09, fc=COL["moscot balanced"], ec=fs.INK, lw=0.4, hatch="xxxx"))
    ax.text(0.22, y, "1-2 replicates excluded (not converged or", fontsize=f, va="center", color=fs.INK)
    ax.text(0.22, y - lead, "marginals not met); bar = the remaining ones", fontsize=f, va="center", color=fs.INK)
    y -= lead + 0.14
    ax.plot(0.08, y, marker="x", ms=3.0, mew=0.8, color=fs.INK, ls="none")
    ax.text(0.22, y, "all 3 replicates excluded (method colour)", fontsize=f, va="center", color=fs.INK)
    y -= 0.13
    ax.plot([0.0, 0.16], [y, y], color=fs.INK, lw=0.9, solid_capstyle="butt")
    ax.text(0.22, y, "value 0 (zero-height bar)", fontsize=f, va="center", color=fs.INK)
    y -= 0.13
    ax.errorbar(0.08, y, yerr=0.045, color=fs.INK, lw=0.45, capsize=0.8)
    ax.text(0.22, y, "mean ± s.d. over the replicates used", fontsize=f, va="center", color=fs.INK)
    return y


def bar_sheet(t, name, levels, letters, with_a=False):
    global PH
    n = len(PANELS)
    key_h, a_h = 0.72, 3.00
    PH = 1.02 if with_a else 1.12
    top_h = (a_h + 0.06 + key_h) if with_a else key_h
    H = top_h + 0.10 + n * PH + 0.10
    sh = fs.Sheet(7.2, H, name)
    if with_a:                         # the redesigned schematic (panel_a_design.draw_R2), then the key as its own strip
        import panel_a_design as pad
        ya = H - a_h
        ax = sh.ax(0, ya, 7.2, a_h); ax.set_xlim(0, 7.2); ax.set_ylim(0, a_h); ax.axis("off")
        pad.draw_R2(ax, 7.2, a_h)
        sh.panels["a"] = (0.0, ya, 7.2, H)
    method_key(sh, H - top_h - 0.05, key_h)
    y = H - top_h - 0.15
    for letter, (_, ro, title, ylab) in zip(letters, PANELS):
        y -= PH
        bars_panel(sh, t, ro, letter, y, title, ylab, levels)
    sh.save(OUT)


# --------------------------------------------------------------------------------------------- cell-level sheet
def prf(d):
    tp = int((d.rejected & d.should_reject).sum()); fp = int((d.rejected & ~d.should_reject).sum())
    fn = int((~d.rejected & d.should_reject).sum()); pos = int(d.should_reject.sum()); neg = len(d) - pos
    return {"cells": len(d), "should_reject": pos, "rejected": int(d.rejected.sum()), "tp": tp, "fp": fp, "fn": fn,
            "precision": tp / (tp + fp) if tp + fp else np.nan, "recall": tp / pos if pos else np.nan,
            "f1": 2 * tp / (2 * tp + fp + fn) if pos else np.nan, "false_rejection_rate": fp / neg if neg else np.nan}


UMAP_LAYOUT = "md2_sp4"
UNITS = (("L5_batch_perturb_imbalance__rep101__population_lost", "source", "Source population lost\nL5, replicate 101"),
         ("L5_batch_perturb_imbalance__rep101__population_emerged", "target", "Target population emerged\nL5, replicate 101"))


def cells_sheet():
    data = {}
    for unit, qside, _ in UNITS:
        c = pd.read_csv(CELLS / unit / "cells.tsv", sep="\t")
        # display layout (user 2026-12-21: clusters too compact): UMAP min_dist 2, spread 4 of the same checked coordinates
        c["umap1"], c["umap2"] = c[f"umap1_{UMAP_LAYOUT}"], c[f"umap2_{UMAP_LAYOUT}"]
        summ = json.loads((CELLS / unit / "summary.json").read_text())
        assert all(summ["coordinates_check"].values())
        for col in ("should_reject", "rejected"):
            c[col] = c[col].astype(bool)
        # the stored gate reproduces the benchmark F1 of this unit (PRIMARY_per_fit)
        p = pd.read_csv(RES / "PRIMARY_per_fit.tsv", sep="\t")
        ro = "Case 2 lost F1 (source)" if qside == "source" else "Case 2 emerged F1 (target)"
        ref = p[(p.method == UOTV) & (p.level == "L5_batch_perturb_imbalance") & (p.replicate == 101) & (p.readout == ro)]
        sm = {s: prf(c[c.side == s]) for s in ("source", "target")}
        assert abs(sm[qside]["f1"] - float(ref.value.iloc[0])) < 1e-12, (unit, sm[qside]["f1"], ref.value.iloc[0])
        pp = c.groupby(["side", "group"]).agg(cells=("rejected", "size"), rejected=("rejected", "sum")).reset_index()
        pp["rejected_fraction"] = pp.rejected / pp.cells
        c.to_csv(SRC / f"cells_{unit}.tsv", sep="\t", index=False)
        pp.to_csv(SRC / f"cells_per_population_{unit}.tsv", sep="\t", index=False)
        data[unit] = (c, sm, pp)

    SZ, ROW = 1.18, 1.18 + 0.24         # UMAP square and row height (inches)
    H = 0.62 + 2 * ROW + 0.08
    sh = fs.Sheet(7.2, H, "Figure2_phase2_cells")
    sh.panel("i", 0.0, 0.0, 7.2, H, "Cell level: ConfidenceOT-UOT gate against the known truth (selected preprocessing; "
             "UMAP of the coordinates the gate was fitted on)")
    h = [Line2D([], [], marker="o", ls="none", ms=3, color=fs.POP[k], label=f"G{k + 1}") for k in range(4)]
    h += [Line2D([], [], marker="o", ls="none", ms=3, color=fs.POP[4], label="G5 (no counterpart)")]
    h += [Line2D([], [], marker="o", ls="none", ms=3, color=OUTCOME[o], label=lab) for o, lab in (
        ("correct retention", "retained, has counterpart"), ("missed rejection", "retained, no counterpart (missed)"),
        ("correct rejection", "rejected, no counterpart (correct)"), ("false rejection", "rejected, has counterpart (false)"))]
    sh.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.20 / sh.W, (H - 0.24) / sh.H), ncol=5, frameon=False,
                  fontsize=fs.FS_LEGEND - 0.6, handlelength=0.8, columnspacing=0.8, handletextpad=0.25, labelspacing=0.25,
                  borderaxespad=0.0)
    y1 = H - 0.62
    for k, (unit, qside, title) in enumerate(UNITS):
        c, summ, pp = data[unit]
        sz = SZ
        yb = y1 - (k + 1) * ROW + 0.06
        sh.text(0.14, yb + sz / 2, title, fontsize=fs.FS_ANNOT, va="center", ha="center", rotation=90, color=fs.INK)
        xl = (c.umap1.min(), c.umap1.max()); yl = (c.umap2.min(), c.umap2.max())
        pad = 0.04 * (xl[1] - xl[0]), 0.04 * (yl[1] - yl[0])
        for j, (side, kind) in enumerate((("source", "truth"), ("target", "truth"), ("source", "gate"), ("target", "gate"))):
            ax = sh.ax(0.34 + j * (sz + 0.06), yb, sz, sz); fs.blank(ax); ax.set_axis_on()
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_xlim(xl[0] - pad[0], xl[1] + pad[0]); ax.set_ylim(yl[0] - pad[1], yl[1] + pad[1])
            for sp in ax.spines.values():
                sp.set_color(fs.GUIDE); sp.set_linewidth(0.5)
            ax.scatter(c.umap1, c.umap2, s=2.0, c=fs.PALE, lw=0, rasterized=True, zorder=1)
            d = c[c.side == side]
            if kind == "truth":
                for gi in range(5):
                    q = d[d.group == f"Group{gi + 1}"]
                    ax.scatter(q.umap1, q.umap2, s=3.0, c=fs.POP[gi], lw=0, rasterized=True, zorder=2)
            else:
                for o in OUTCOME:
                    q = d[d.outcome == o]
                    ax.scatter(q.umap1, q.umap2, s=3.0 if o == "correct retention" else 4.5, c=OUTCOME[o], lw=0,
                               rasterized=True, zorder=2 if o == "correct retention" else 3)
            if k == 0:
                ax.set_title(f"{side.capitalize()}: " + ("true population" if kind == "truth" else "gate vs truth"),
                             pad=1.5, fontsize=fs.FS_ANNOT)
        xa = 0.34 + 4 * (sz + 0.06) + 0.30
        ax = sh.ax(xa, yb + 0.12, 0.62, sz - 0.12); fs.tidy(ax)
        grp = [f"Group{i}" for i in range(1, 6)]
        for si, (s, col) in enumerate((("source", fs.SRC), ("target", fs.TGT))):
            q = pp[pp.side == s].set_index("group").reindex(grp)
            x = np.arange(5) + (si - 0.5) * 0.36
            have = q.cells.notna().values
            ax.bar(x[have], q.rejected_fraction.values[have], 0.34, color=col, lw=0, zorder=2)
            for xi, hv in zip(x, have):
                if not hv:
                    ax.text(xi, 0.03, "absent", rotation=90, ha="center", va="bottom", fontsize=fs.FS_SMALL - 0.6,
                            color=fs.INK)
        ax.set_xticks(range(5)); ax.set_xticklabels([f"G{i}" for i in range(1, 6)], fontsize=fs.FS_TICK - 0.6)
        ax.set_ylim(0, 1.0); ax.set_yticks([0, 0.5, 1.0]); ax.tick_params(axis="y", labelsize=fs.FS_TICK - 0.6)
        ax.set_ylabel("Rejected fraction", fontsize=fs.FS_SMALL, labelpad=1)
        if k == 0:
            ax.legend(handles=[Line2D([], [], marker="s", ls="none", ms=3, color=fs.SRC, label="source"),
                               Line2D([], [], marker="s", ls="none", ms=3, color=fs.TGT, label="target")],
                      loc="lower left", bbox_to_anchor=(0.0, 1.02), ncol=2, frameon=False, fontsize=fs.FS_SMALL,
                      handlelength=0.6, handletextpad=0.2, columnspacing=0.5, borderaxespad=0.0)
        oside = "target" if qside == "source" else "source"
        q, o = summ[qside], summ[oside]
        txt = (f"{qside.capitalize()} side\nprecision {q['precision']:.3f}\nrecall {q['recall']:.3f}\n"
               f"Rejection F1 {q['f1']:.3f}\n\n{oside.capitalize()} side\nfalse rejection\nrate {o['false_rejection_rate']:.3f}")
        sh.text(xa + 0.68, yb + sz + 0.02, txt, fontsize=fs.FS_SMALL, va="top", ha="left", color=fs.INK, linespacing=1.15)
    sh.save(OUT)


def main():
    fs.apply()
    SRC.mkdir(parents=True, exist_ok=True)
    t = bar_table()
    t.to_csv(SRC / "bars_phase2.tsv", sep="\t", index=False)
    bar_sheet(t, "Figure2_phase2", LV9, "bcdefgh", with_a=True)
    bar_sheet(t, "Figure2_phase2_supplementary", LV, "abcdefg")
    if (CELLS / UNITS[0][0] / "cells.tsv").exists():
        cells_sheet()
    else:
        print(f"cell-level data not found under {CELLS}; Figure2_phase2_cells not drawn")


if __name__ == "__main__":
    main()

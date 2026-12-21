"""Figure 2 from the Phase 2 evaluation (user 2026-12-21). Read-only on the Phase 2 tables; plotting only.

    python figure2_splatter/fig2_phase2.py [--res DIR] [--cells DIR] [--out DIR]

Visual template: the wide grouped-bar design of fig2_splatter.py (bars_panel): one group per difficulty setting, one bar per
method, the same method colours, the ConfidenceOT-BOT white bar with diagonal hatching, the same group width (0.86) and
error-bar style (ink, 0.45 pt, cap 0.8). Nothing numerical is taken from the earlier figures: every value comes from
the Phase 2 tables (PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md sections 6-7), and no reference line is drawn.

Values (frozen metrics, unified_metrics.py, read from PRIMARY_per_fit.tsv):
  Rejection F1   ConfidenceOT: effective gate; every other method: relative transported mass r < 0.5.
  CMR            Correct-group Mass Recovery, should-retain denominator; ConfidenceOT on the retained x retained block.
  Each bar: mean over the replicates (101-103) of that setting whose fit is not flagged; error bar: s.d. over them
  (drawn when at least two). A bar with cross-hatching has at least one replicate excluded (moscot not converged,
  or a balanced plan that did not meet its marginals: the Figure 2 flag rules); a setting with no usable replicate is
  marked "excluded". Unfiltered values (every replicate) are in the source data.
Main sheet (Figure2_phase2): a reserved (the user is revising it); b-e Rejection F1 (Case 2 lost source side, Case 2
emerged target side, Case 3 source side, Case 3 target side); f-h CMR (Case 1, Case 2 lost, Case 2 emerged); settings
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
import figstyle as fs  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

RES0 = ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220"
ap = argparse.ArgumentParser()
ap.add_argument("--res", default=str(RES0 / "out_v1"))
ap.add_argument("--cells", default=str(RES0 / "cell_level_v1"))
ap.add_argument("--out", default=str(HERE / "out_phase2_20261221"))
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
INTERNAL = SELECTED + COT
EXTERNAL = ["WOT", "moscot balanced", "moscot temporal", "moscot unbalanced", "CINEMA-OT tutorial", "CINEMA-OT default"]
METHODS = INTERNAL + EXTERNAL
# the template's colours (fig2_splatter.COL / fig2_v2_n5000.MCOL), renamed: BOT (entropic) -> Entropic BOT,
# UOT (entropic) -> Entropic UOT
COL = {"Exact BOT": "#7A6A53", "Entropic BOT": fs.METHOD["Balanced OT"], "Entropic UOT": fs.METHOD["UOT"],
       BOTV: fs.METHOD["ConfidenceOT"], UOTV: fs.METHOD["ConfidenceOT"],
       "WOT": "#8FB0C6", "moscot balanced": "#6E8E7D", "moscot temporal": "#A9C4A0", "moscot unbalanced": "#3E6B55",
       "CINEMA-OT tutorial": "#BCA177", "CINEMA-OT default": "#E3D3A8"}
CMR_LAB = "CMR"
PANELS = [  # letter, readout in PRIMARY_per_fit, title, y label
    ("b", "Case 2 lost F1 (source)", "Rejection F1, Case 2 source population lost (source side)", "Rejection F1"),
    ("c", "Case 2 emerged F1 (target)", "Rejection F1, Case 2 target population emerged (target side)", "Rejection F1"),
    ("d", "Case 3 F1 (source)", "Rejection F1, Case 3 no population shared (source side)", "Rejection F1"),
    ("e", "Case 3 F1 (target)", "Rejection F1, Case 3 no population shared (target side)", "Rejection F1"),
    ("f", "Case 1 CMR", "Correct-group Mass Recovery (CMR), Case 1 all populations shared", CMR_LAB),
    ("g", "Case 2 lost CMR", "Correct-group Mass Recovery (CMR), Case 2 source population lost", CMR_LAB),
    ("h", "Case 2 emerged CMR", "Correct-group Mass Recovery (CMR), Case 2 target population emerged", CMR_LAB),
]
OUTCOME = {"correct retention": fs.NEUTRAL, "missed rejection": fs.FALSE_RET, "correct rejection": fs.REJECT,
           "false rejection": fs.FALSE_REJ}


# ------------------------------------------------------------------------------------------------------------ data
def bar_table() -> pd.DataFrame:
    p = pd.read_csv(RES / "PRIMARY_per_fit.tsv", sep="\t")
    rows = []
    for _, ro, _, _ in PANELS:
        for m in METHODS:
            for lv in LV:
                d = p[(p.readout == ro) & (p.method == m) & (p.level == lv)].sort_values("replicate")
                assert len(d) == 3, (ro, m, lv, len(d))
                ok = d[~d.excluded & d.value.notna()]
                rows.append({"readout": ro, "method": m, "level": lv, "replicates": len(d), "valid_replicates": len(ok),
                             "excluded_replicates": int(d.excluded.sum()),
                             "mean": ok.value.mean() if len(ok) else np.nan,
                             "sd": ok.value.std() if len(ok) >= 2 else np.nan,
                             "mean_unfiltered": d.value.mean(), "sd_unfiltered": d.value.std(),
                             "flags": " | ".join(sorted(set(d.flag.dropna().astype(str)))),
                             "values_by_replicate": "; ".join(f"{int(r)}:{v:.6f}{' (excluded)' if e else ''}"
                                                              for r, v, e in zip(d.replicate, d.value, d.excluded))})
    t = pd.DataFrame(rows)
    # cross-check against the collector's own summary (same filter rule)
    s = pd.read_csv(RES / "SUMMARY_by_level.tsv", sep="\t").rename(columns={"mean": "mean_s"})
    c = t.merge(s[["method", "level", "readout", "mean_s", "mean_all"]], on=["method", "level", "readout"], how="left")
    assert np.allclose(c["mean"].fillna(-9), c.mean_s.fillna(-9), atol=1e-12)
    assert np.allclose(c.mean_unfiltered.fillna(-9), c.mean_all.fillna(-9), atol=1e-12)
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
    cols = ((0.30, "ConfidenceOT (selected preprocessing, W_full, min MNN gate)", COT[::-1]),
            (2.62, "Standard OT (C2 preprocessing)", SELECTED),
            (4.70, "Native pipelines (authors' preprocessing)", EXTERNAL))
    for cx, head, ms in cols:
        ax.text(cx, h - 0.04, head, fontsize=fs.FS_ANNOT, color=fs.INK, va="top")
        for i, mth in enumerate(ms):
            y = h - 0.24 - (i % 3) * 0.14
            xx = cx + (i // 3) * 1.25
            bar_swatch(ax, xx, y, mth)
            ax.text(xx + 0.25, y, mth + {UOTV: " (main)", "Exact BOT": " (ε = 0)"}.get(mth, ""),
                    fontsize=fs.FS_LEGEND - 0.3, va="center", color=fs.INK)
    yb = h - 0.24 - 3 * 0.14 - 0.05
    ax.add_patch(Rectangle((0.30, yb - 0.05), 0.18, 0.1, fc=COL["moscot balanced"], ec=fs.INK, lw=0.4, hatch="xxxx"))
    ax.text(0.55, yb, "1-2 replicates excluded (not converged, or marginals not met); bar = the rest",
            fontsize=fs.FS_LEGEND - 0.3, va="center", color=fs.INK)
    ax.plot(4.78, yb, marker="x", ms=3.0, mew=0.8, color=fs.INK, ls="none")
    ax.text(4.95, yb, "all 3 replicates excluded (method colour)", fontsize=fs.FS_LEGEND - 0.3, va="center", color=fs.INK)
    yb2 = yb - 0.15
    ax.plot([0.30, 0.48], [yb2, yb2], color=fs.INK, lw=0.9, solid_capstyle="butt")
    ax.text(0.55, yb2, "value 0 (zero-height bar)", fontsize=fs.FS_LEGEND - 0.3, va="center", color=fs.INK)
    ax.errorbar(2.70, yb2, yerr=0.05, color=fs.INK, lw=0.45, capsize=0.8)
    ax.text(2.80, yb2, "mean ± s.d. over the replicates (101-103) used", fontsize=fs.FS_LEGEND - 0.3, va="center",
            color=fs.INK)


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
            if r.valid_replicates == 0:   # every replicate excluded: a cross in the method colour at the baseline
                ax.plot(x, 0.045, marker="x", ms=2.6, mew=0.8, color=c,
                        zorder=4, clip_on=False)
                continue
            part = r.excluded_replicates > 0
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


def bar_sheet(t, name, levels, letters):
    n = len(PANELS)
    key_h = 1.00                       # main sheet: panel a reserved (the user is revising it); no space drawn for it yet
    H = key_h + 0.10 + n * PH + 0.10
    sh = fs.Sheet(7.2, H, name)
    method_key(sh, H - key_h - 0.05, key_h)
    y = H - key_h - 0.15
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


UNITS = (("L5_batch_perturb_imbalance__rep101__population_lost", "source", "Source population lost\nL5, replicate 101"),
         ("L5_batch_perturb_imbalance__rep101__population_emerged", "target", "Target population emerged\nL5, replicate 101"))


def cells_sheet():
    data = {}
    for unit, qside, _ in UNITS:
        c = pd.read_csv(CELLS / unit / "cells.tsv", sep="\t")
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

    SZ, ROW = 1.05, 1.05 + 0.24         # UMAP square and row height (inches)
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
            ax = sh.ax(0.34 + j * (sz + 0.08), yb, sz, sz); fs.blank(ax); ax.set_axis_on()
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_xlim(xl[0] - pad[0], xl[1] + pad[0]); ax.set_ylim(yl[0] - pad[1], yl[1] + pad[1])
            for sp in ax.spines.values():
                sp.set_color(fs.GUIDE); sp.set_linewidth(0.5)
            ax.scatter(c.umap1, c.umap2, s=0.5, c=fs.PALE, lw=0, rasterized=True, zorder=1)
            d = c[c.side == side]
            if kind == "truth":
                for gi in range(5):
                    q = d[d.group == f"Group{gi + 1}"]
                    ax.scatter(q.umap1, q.umap2, s=0.8, c=fs.POP[gi], lw=0, rasterized=True, zorder=2)
            else:
                for o in OUTCOME:
                    q = d[d.outcome == o]
                    ax.scatter(q.umap1, q.umap2, s=0.8 if o == "correct retention" else 1.3, c=OUTCOME[o], lw=0,
                               rasterized=True, zorder=2 if o == "correct retention" else 3)
            if k == 0:
                ax.set_title(f"{side.capitalize()}: " + ("true population" if kind == "truth" else "gate vs truth"),
                             pad=1.5, fontsize=fs.FS_ANNOT)
            ax.text(0.03, 0.03, f"n = {len(d):,}", transform=ax.transAxes, fontsize=fs.FS_SMALL - 0.3, color=fs.INK,
                    ha="left", va="bottom")
        xa = 0.34 + 4 * (sz + 0.08) + 0.32
        ax = sh.ax(xa, yb + 0.12, 0.80, sz - 0.12); fs.tidy(ax)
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
        txt = (f"{qside.capitalize()} side, {q['cells']:,} cells\n{q['should_reject']:,} without counterpart\n"
               f"rejected {q['rejected']:,}: TP {q['tp']:,}, FP {q['fp']:,}\nFN {q['fn']:,}\n"
               f"precision {q['precision']:.3f}, recall {q['recall']:.3f}\nRejection F1 {q['f1']:.3f}\n"
               f"{oside.capitalize()} side, {o['cells']:,} cells\nfalsely rejected {o['fp']:,} ({o['false_rejection_rate']:.3f})")
        sh.text(xa + 0.88, yb + sz + 0.02, txt, fontsize=fs.FS_SMALL, va="top", ha="left", color=fs.INK, linespacing=1.15)
    sh.save(OUT)


def main():
    fs.apply()
    SRC.mkdir(parents=True, exist_ok=True)
    t = bar_table()
    t.to_csv(SRC / "bars_phase2.tsv", sep="\t", index=False)
    bar_sheet(t, "Figure2_phase2", LV9, "bcdefgh")
    bar_sheet(t, "Figure2_phase2_supplementary", LV, "abcdefg")
    if (CELLS / UNITS[0][0] / "cells.tsv").exists():
        cells_sheet()
    else:
        print(f"cell-level data not found under {CELLS}; Figure2_phase2_cells not drawn")


if __name__ == "__main__":
    main()

"""Figure 5: ConfidenceOT on the embryonic pancreas time course, GSE132188.

    python 25_pancreas_figure.py --analysis <dir with pancreas/> --ot <dir with Pancreas_* unit folders>
                                 --out <dir> [--only a b c] [--version V1]

Reads only the tables of the frozen rerun (`app_full_20261220`, job 1284916 for the fits, job 1285692 for the
tables). No OT is fitted, no preprocessing reselected, no gate or calibration touched.

The dataset. GSE132188, Bastidas-Ponce et al., Development 2019 (PMID 31160421): pancreatic epithelium of
Ngn3-Venus fusion mice at E12.5, E13.5, E14.5 and E15.5, 10X, one sample per stage (GSM3852752-5).
**NVF+ endocrine progenitors were enriched by FACS**, so every composition shown here is that of a sorted
population and not of the embryonic pancreas; no developmental loss or gain rate may be read off it. The labels
are the authors' own `clusters_fig6_broad_final` (and `..._fine_final`), taken from their deposited h5ad.

Why this dataset. Three consecutive stage pairs, all three MNN correction gates open, effective couplings 0.72,
0.77 and 0.38 - so there is a real retained-to-retained correspondence to draw - and the authors' own composition
contains both of the cases the gate exists for: progenitors that thin out (Multipotent, Tip, Trunk) and
differentiated types that appear (Alpha, Beta, Epsilon, Mature Acinar).

Conventions, identical to 23_ltl331_figure.py and 22_zebrafish_fig3_nbt.py:
  bars      one per fitted side, stacked by the authors' label; solid = retained, hatched tint = rejected; bar
            height is that label's share of the side's cells; the side's total rejection is printed beside it.
  ribbons   thickness IS the transported mass, in the bars' own units (uniform marginals make a group's nominal
            mass its share of the side), NEVER renormalised per pair. Rejected cells never enter a ribbon.
  gates     the MNN correction gate is a property of the pair; the binary rejection gate is a property of a cell.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Polygon, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "app_bio_20261201"))
import nbt_style as S  # noqa: E402

STAGES = ["E12.5", "E13.5", "E14.5", "E15.5"]
PAIRS = [("E12.5-E13.5", "Pancreas_E12.5_to_E13.5", "E12.5", "E13.5"),
         ("E13.5-E14.5", "Pancreas_E13.5_to_E14.5", "E13.5", "E14.5"),
         ("E14.5-E15.5", "Pancreas_E14.5_to_E15.5", "E14.5", "E15.5")]
STAGE_COL = {"E12.5": "#3C6E9E", "E13.5": "#8FB2C6", "E14.5": "#C0803C", "E15.5": "#A24A28"}

# the authors' Fig. 6 clusters, ordered along their roadmap: epithelial progenitors -> endocrine -> acinar/ductal
ORDER = ["Multipotent", "Tip", "Prlf. Tip", "Trunk", "Prlf. Trunk", "Ductal", "Prlf. Ductal",
         "Mat. Acinar", "Prlf. Acinar", "Ngn3 low EP", "Ngn3 high EP", "Fev+",
         "Alpha", "Beta", "Delta", "Epsilon"]
CT_COL = {
    "Multipotent": "#3F3A6E", "Tip": "#6B63A8", "Prlf. Tip": "#9B94C9",
    "Trunk": "#1F6F6F", "Prlf. Trunk": "#4F9A9A",
    "Ductal": "#7FB7B7", "Prlf. Ductal": "#A9D0D0",
    "Mat. Acinar": "#C0803C", "Prlf. Acinar": "#D9B48A",
    "Ngn3 low EP": "#C98B70", "Ngn3 high EP": "#A24A28", "Fev+": "#7D3C3C",
    "Alpha": "#2C6E9B", "Beta": "#C0392B", "Delta": "#4E8A6B", "Epsilon": "#A05FA8",
    "unannotated": "#D4D8DB"}
RETAINED, REJECTED, NOCALL = "#5F666B", "#C0392B", "#E3E6E8"

# from the fits (job 1284916, fit.json): (obs, within-side ref, disjoint ref, gate open), (active, total) mass
GATE = {"E12.5-E13.5": (None, None, None, True), "E13.5-E14.5": (None, None, None, True),
        "E14.5-E15.5": (None, None, None, True)}
MASS = {"E12.5-E13.5": (None, None), "E13.5-E14.5": (None, None), "E14.5-E15.5": (None, None)}

LOST = ["Multipotent", "Tip", "Trunk"]
GAINED = ["Alpha", "Beta", "Epsilon", "Mat. Acinar"]


# ------------------------------------------------------------------ loading
def load(a):
    d = a.analysis / "pancreas"
    c = pd.read_csv(d / "cells.tsv.gz", sep="\t", low_memory=False)
    c["cell_type"] = c["cell_type"].astype(str)
    flows, fits = {}, {}
    for key, unit, _, _ in PAIRS:
        f = a.ot / unit / "flows_cell_type.tsv"
        if f.exists():
            flows[key] = pd.read_csv(f, sep="\t")
        j = a.ot / unit / "fit.json"
        if j.exists():
            fit = json.loads(j.read_text())
            g = fit["coordinates"]["gate_forward"]
            GATE[key] = (g["obs"], g["ref"], g["dis"], bool(g["ref"] > g["dis"] and g["obs"] > g["dis"]))
            MASS[key] = (fit["active_mass"], fit["total_mass"])
            fits[key] = fit
    return dict(cells=c, flows=flows, fits=fits, meta=json.loads((d / "cells.json").read_text()))


def gate_series(c, pair, side):
    return pd.to_numeric(c[f"retained__{pair}__{side}"], errors="coerce")


def levels_present(c):
    have = set(c.cell_type.unique())
    return [k for k in ORDER if k in have] + (["unannotated"] if "unannotated" in have else [])


# ------------------------------------------------------------------ helpers
def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def tint(c, f=0.35):
    r, g, b = matplotlib.colors.to_rgb(c)
    return (1 - f + f * r, 1 - f + f * g, 1 - f + f * b)


def umap_limits(c):
    cx, cy = (c.umap1.min() + c.umap1.max()) / 2, (c.umap2.min() + c.umap2.max()) / 2
    r = max(c.umap1.max() - c.umap1.min(), c.umap2.max() - c.umap2.min()) / 2 + 0.7
    return (cx - r, cx + r), (cy - r, cy + r)


def umap_frame(ax, c, title=None, colour=None):
    blank(ax)
    xl, yl = umap_limits(c)
    ax.set_xlim(*xl); ax.set_ylim(*yl)
    ax.set_aspect("equal", adjustable="box")
    if title:
        ax.set_title(title, fontsize=S.FS_TITLE, color=colour or S.INK, pad=2.2)


def umap_axis_key(ax, c):
    (xl0, _), (yl0, _) = umap_limits(c)
    x0, y0 = xl0 + 0.5, yl0 + 0.5
    ax.plot([x0, x0 + 2.2], [y0, y0], color=S.INK, lw=S.LW_AXIS)
    ax.plot([x0, x0], [y0, y0 + 2.2], color=S.INK, lw=S.LW_AXIS)
    ax.text(x0 + 1.1, y0 - 0.35, "UMAP 1", fontsize=S.FS_SUB, color=S.INK, ha="center", va="top")
    ax.text(x0 - 0.35, y0 + 1.1, "UMAP 2", fontsize=S.FS_SUB, color=S.INK, ha="right", va="center",
            rotation=90)


def key_row(sh, x, y, w, items, ms=4.0, fs=None, gap=None, h=0.13):
    fs = fs or S.FS_LEGEND
    ax = sh.ax(x, y, w, h)
    blank(ax); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    gap = gap or 1.0 / max(len(items), 1)
    for i, (lab, col) in enumerate(items):
        ax.plot([i * gap], [0.5], marker="o", ms=ms, color=col, mec="none", clip_on=False)
        ax.text(i * gap + 0.013, 0.5, lab, fontsize=fs, color=S.INK, va="center", ha="left")
    return ax


# ------------------------------------------------------------------ a: design
def mouse(ax, x, y, r=0.012, col=S.INK, aspect=1.0):
    W = aspect
    ax.add_patch(Circle((x + r * 1.30, y + r * 0.95 * W), r * 0.50, fc="white", ec=col,
                        lw=S.LW_BOX * 0.9, zorder=2))
    ax.plot([x - r * 1.25, x - r * 2.45, x - r * 2.55],
            [y - r * 0.35 * W, y - r * 0.30 * W, y + r * 0.45 * W],
            color=col, lw=S.LW_BOX * 0.9, zorder=2, solid_capstyle="round")
    ax.add_patch(Ellipse((x, y), r * 2.9, r * 2.0 * W, fc="white", ec=col, lw=S.LW_BOX, zorder=3))
    ax.add_patch(Ellipse((x + r * 1.45, y + r * 0.30 * W), r * 1.25, r * 1.05 * W, fc="white",
                         ec=col, lw=S.LW_BOX, zorder=4))
    ax.plot([x + r * 2.05, x + r * 2.35], [y + r * 0.12 * W, y + r * 0.02 * W], color=col,
            lw=S.LW_BOX * 0.9, zorder=4, solid_capstyle="round")


def arrow(ax, x0, y0, x1, y1, col=S.INK, ls="-", lw=None, head=True):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>" if head else "-", color=col, lw=lw or S.LW_ARROW,
                                linestyle=ls, shrinkA=0, shrinkB=0, mutation_scale=S.ARROW_MS))


def panel_a(sh, x0, y0, w, h, D):
    ax = sh.ax(x0, y0, w, h)
    blank(ax); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    AR, R = w / h, 0.0115
    c = D["cells"]
    ax.text(0.0, 1.00, "Embryonic pancreas, four stages", fontsize=S.FS_TITLE, color=S.INK,
            va="top", ha="left")
    ax.text(0.0, 0.875, "GSE132188 (Bastidas-Ponce et al., Development 2019): pancreatic epithelium of "
                        "Ngn3-Venus fusion mice, 10X, one sample per stage",
            fontsize=S.FS_SUB, color=S.INK, va="top", ha="left")
    xs = np.linspace(0.07, 0.62, 4)
    for x, st in zip(xs, STAGES):
        mouse(ax, x, 0.56, r=R, aspect=AR)
        ax.add_patch(Ellipse((x - 0.006, 0.552), 0.020, 0.020 * AR, fc=STAGE_COL[st], ec="none",
                             alpha=0.9, zorder=5))
        ax.text(x, 0.425, st, fontsize=S.FS_CARTOON, color=STAGE_COL[st], ha="center", va="top")
        n = int((c.time.astype(str) == st).sum()) if "time" in c.columns else 0
        ax.text(x, 0.360, f"{n:,} cells", fontsize=S.FS_SUB, color=S.INK, ha="center", va="top")
    for i in range(3):
        arrow(ax, xs[i] + 0.055, 0.56, xs[i + 1] - 0.055, 0.56)
    ax.text(0.70, 0.60, "three consecutive pairs,\nevery cell on both sides",
            fontsize=S.FS_CARTOON, color=S.INK, ha="left", va="center", linespacing=1.4)
    ax.text(0.0, 0.245, "NVF+ endocrine progenitors were enriched by FACS before sequencing, so every "
                        "composition in this figure is that of a SORTED population and not of the\nembryonic "
                        "pancreas: no developmental loss or gain rate may be read from it. Cell labels are the "
                        "authors' own clusters, from their deposited h5ad.",
            fontsize=S.FS_CARTOON, color=S.INK, ha="left", va="top", linespacing=1.45)


# ------------------------------------------------------------------ b: four views
def panel_views(sh, x0, y0, w, h, D):
    c = D["cells"]
    aw = (w - 2 * 0.18) / 3.0
    ah = h - 0.60
    lev = levels_present(c)

    ax = sh.ax(x0, y0 + 0.60, aw, ah)
    umap_frame(ax, c, f"Stage ({len(c):,} cells, one joint UMAP)")
    col = c.time.astype(str).map(STAGE_COL).fillna(NOCALL).values
    o = np.random.RandomState(0).permutation(len(c))
    ax.scatter(c.umap1.values[o], c.umap2.values[o], s=0.9, c=col[o], linewidths=0, alpha=0.6,
               rasterized=True)
    umap_axis_key(ax, c)

    ax2 = sh.ax(x0 + aw + 0.18, y0 + 0.60, aw, ah)
    umap_frame(ax2, c, "Authors' cell type")
    col2 = c.cell_type.map(CT_COL).fillna(NOCALL).values
    o2 = np.random.RandomState(1).permutation(len(c))
    ax2.scatter(c.umap1.values[o2], c.umap2.values[o2], s=0.9, c=col2[o2], linewidths=0,
                alpha=0.65, rasterized=True)

    ax3 = sh.ax(x0 + 2 * (aw + 0.18), y0 + 0.60, aw, ah)
    umap_frame(ax3, c, "Proliferation (authors' call)")
    if "proliferation" in c.columns:
        pv = c["proliferation"].astype(str)
        pcol = np.where(pv == "Cycling", "#C9A227", "#37536B")
        o3 = np.random.RandomState(2).permutation(len(c))
        ax3.scatter(c.umap1.values[o3], c.umap2.values[o3], s=0.9, c=pcol[o3], linewidths=0,
                    alpha=0.6, rasterized=True)

    key_row(sh, x0, y0 + 0.40, aw, [(s_, STAGE_COL[s_]) for s_ in STAGES], ms=3.6, gap=1.0 / 4.4)
    per = 3
    for r in range(0, len(lev), per):
        key_row(sh, x0 + aw + 0.18, y0 + 0.40 - 0.145 * (r // per), aw,
                [(k, CT_COL[k]) for k in lev[r:r + per]], ms=3.2, gap=1.0 / 3.05, fs=S.FS_MIN)
    nc = int((c["proliferation"].astype(str) == "Cycling").sum()) if "proliferation" in c.columns else 0
    key_row(sh, x0 + 2 * (aw + 0.18), y0 + 0.40, aw,
            [("Cycling", "#C9A227"), ("Non-Cycling", "#37536B")], ms=3.6, gap=1.0 / 2.6)
    sh.text(x0 + 2 * (aw + 0.18), y0 + 0.22, f"the authors' call: {nc:,} of {len(c):,} cells cycling",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="center")


# ------------------------------------------------------------------ c: both sides
def panel_rejection(sh, x0, y0, w, h, D, show_key=True):
    c = D["cells"]
    cw = (w - 0.12 * (len(PAIRS) - 1)) / len(PAIRS)
    ch = (h - 0.92) / 2.0
    for j, (key, _, src, tgt) in enumerate(PAIRS):
        for i, (side, st) in enumerate((("source", src), ("target", tgt))):
            ax = sh.ax(x0 + j * (cw + 0.12), y0 + (1 - i) * (ch + 0.40) + 0.20, cw, ch)
            umap_frame(ax, c)
            ax.scatter(c.umap1, c.umap2, s=0.45, c=NOCALL, linewidths=0, rasterized=True)
            g = gate_series(c, key, side); m = g.notna()
            o = np.argsort(g[m].values)
            ax.scatter(c.umap1[m].values[o], c.umap2[m].values[o], s=0.85,
                       c=np.where(g[m] > 0.5, RETAINED, REJECTED)[o], linewidths=0, alpha=0.75,
                       rasterized=True)
            ax.set_title(f"{key}  {side}\n{st}   {int(m.sum()):,} cells   rejected "
                         f"{1 - g[m].mean():.0%}", fontsize=S.FS_SUB, color=S.INK, pad=1.8,
                         linespacing=1.3)
    if show_key:
        key_row(sh, x0, y0, w * 0.7,
                [("retained", RETAINED), ("rejected", REJECTED), ("not on this side", NOCALL)],
                gap=0.16)


# ------------------------------------------------------------------ d: bars and ribbons
def side_table(D):
    c, rows = D["cells"], []
    lev = levels_present(c)
    for key, _, _, _ in PAIRS:
        for side in ("source", "target"):
            g = gate_series(c, key, side)
            sub = c[g.notna()]
            gg = g[g.notna()].astype(float).to_numpy()
            for k in lev:
                m = (sub.cell_type == k).to_numpy()
                rows.append({"pair": key, "side": side, "ct": k, "cells": int(m.sum()),
                             "retained": float(gg[m].sum()), "side_cells": len(sub)})
    T = pd.DataFrame(rows)
    T["share_of_side"] = T.cells / T.side_cells
    T["retained_share"] = T.retained / T.side_cells
    return T


def cluster_flow(D, key, lev):
    F = D["flows"][key]
    F = F[F.support == "active"].copy()
    F["s"] = F.source_group.astype(str); F["t"] = F.target_group.astype(str)
    return (F.pivot_table(index="s", columns="t", values="mass", aggfunc="sum")
            .reindex(index=lev, columns=lev).fillna(0.0))


def panel_bars(sh, x0, y0, w, h, D):
    c = D["cells"]
    lev = levels_present(c)
    T = side_table(D)
    ax = sh.ax(x0, y0, w, h)
    bw, gap = 0.085, 0.05
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45

    def bar(x, key, side):
        g = T[(T.pair == key) & (T.side == side)].set_index("ct").reindex(lev).fillna(0)
        share, ret = g.share_of_side.to_numpy(), g.retained_share.to_numpy()
        y0_ = np.concatenate([[0], np.cumsum(share)])[:-1]
        for i, k in enumerate(lev):
            if share[i] <= 0:
                continue
            ax.add_patch(Rectangle((x, y0_[i]), bw, ret[i], facecolor=CT_COL[k], lw=0))
            if share[i] - ret[i] > 1e-12:
                ax.add_patch(Rectangle((x, y0_[i] + ret[i]), bw, share[i] - ret[i],
                                       facecolor=tint(CT_COL[k]), edgecolor=CT_COL[k],
                                       hatch="//////", lw=0))
        ax.text(x + (bw if side == "target" else 0), -0.030, f"{100 * (1 - ret.sum()):.0f}%",
                ha="right" if side == "target" else "left", va="bottom", fontsize=S.FS_MIN,
                color=S.INK)
        return y0_, ret

    for ki, (key, _, src, tgt) in enumerate(PAIRS):
        xs_, xt_ = ki + gap / 2, ki + 1 - gap / 2 - bw
        ys, rs = bar(xs_, key, "source"); yt, rt = bar(xt_, key, "target")
        M = cluster_flow(D, key, lev).to_numpy()
        o_s, o_t = ys.copy(), yt.copy()
        xl, xr = xs_ + bw, xt_
        xx = np.linspace(xl, xr, 40); ww = (1 - np.cos(np.pi * (xx - xl) / (xr - xl))) / 2
        for i, k in enumerate(lev):
            for j in range(len(lev)):
                ha = M[i, j]
                if ha <= 0:
                    continue
                top = o_s[i] + (o_t[j] - o_s[i]) * ww
                bot = o_s[i] + ha + (o_t[j] + ha - o_s[i] - ha) * ww
                o_s[i] += ha; o_t[j] += ha
                ax.add_patch(Polygon(np.c_[np.r_[xx, xx[::-1]], np.r_[top, bot[::-1]]], closed=True,
                                     facecolor=CT_COL[k], alpha=0.45, lw=0))
        assert (o_s - ys <= rs + 1e-9).all(), f"{key}: ribbons leave more than the source retains"
        assert (o_t - yt <= rt + 1e-9).all(), f"{key}: ribbons bring more than the target retains"
        frac = MASS[key][0] / MASS[key][1]
        ax.text(ki + 0.5, -0.245, key, ha="center", va="bottom", fontsize=S.FS_TICK, color=S.INK)
        ax.text(ki + 0.5, -0.185, f"{100 * frac:.0f}% of mass active", ha="center", va="bottom",
                fontsize=S.FS_MIN, color=S.INK)
    plt.rcParams["hatch.linewidth"] = hl
    ax.set_xlim(-0.06, len(PAIRS) + 0.06); ax.set_ylim(1.0, -0.325)
    ax.set_xticks([]); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"],
                                                                     fontsize=S.FS_TICK)
    ax.set_ylabel("fraction of the side's cells", fontsize=S.FS_AXLAB, labelpad=2)
    S.tidy(ax, bottom=False)
    ax.spines["left"].set_bounds(0, 1)


# ------------------------------------------------------------------ e: composition and rejection together
def panel_composition(sh, x0, y0, w, h, D):
    """The authors' composition across the four stages, and the rejected fraction of each label on each side.
    The composition is the independent evidence; no baseline is drawn from it."""
    c = D["cells"]
    lev = levels_present(c)
    aw = (w - 0.58) / 2.0

    ax = sh.ax(x0, y0, aw, h)
    S.tidy(ax)
    one = c.drop_duplicates("cell_id") if "cell_id" in c.columns else c
    tab = pd.crosstab(one.time.astype(str), one.cell_type).reindex(index=STAGES, columns=lev).fillna(0)
    bottom = np.zeros(len(STAGES))
    frac = tab.div(tab.sum(1), axis=0)
    for k in lev:
        ax.bar(np.arange(len(STAGES)), frac[k].to_numpy(), 0.64, bottom=bottom,
               color=CT_COL[k], lw=0)
        bottom += frac[k].to_numpy()
    ax.set_xticks(np.arange(len(STAGES)))
    ax.set_xticklabels([f"{s_}\n{int(tab.loc[s_].sum()):,}" for s_ in STAGES], fontsize=S.FS_TICK,
                       linespacing=1.3)
    ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("fraction of the stage's cells", fontsize=S.FS_AXLAB)
    ax.set_title("Authors' composition of the sorted population", fontsize=S.FS_TITLE,
                 color=S.INK, pad=3)
    ax.tick_params(labelsize=S.FS_TICK)


    ax2 = sh.ax(x0 + aw + 0.58, y0, aw, h)
    S.tidy(ax2)
    xs = np.arange(len(PAIRS))
    for i, k in enumerate(lev):
        off = (i - (len(lev) - 1) / 2) * 0.052
        for side, mk, fill in (("source", "o", True), ("target", "s", False)):
            vals = []
            for key, _, _, _ in PAIRS:
                g = gate_series(c, key, side); m = g.notna() & (c.cell_type == k)
                vals.append(1 - g[m].mean() if m.sum() >= 50 else np.nan)
            ax2.plot(xs + off, vals, marker=mk, ms=2.8, ls="none",
                     mfc=CT_COL[k] if fill else "white", mec=CT_COL[k], mew=0.7)
    ax2.set_xticks(xs); ax2.set_xticklabels([p[0] for p in PAIRS], fontsize=S.FS_TICK)
    ax2.set_xlim(-0.55, len(PAIRS) - 0.45); ax2.set_ylim(0, 1)
    ax2.set_ylabel("rejected fraction", fontsize=S.FS_AXLAB)
    ax2.set_title("Rejection inside each authors' label (n >= 50)", fontsize=S.FS_TITLE,
                  color=S.INK, pad=3)
    ax2.tick_params(labelsize=S.FS_TICK)
    ax2.plot([0.03], [0.96], marker="o", ms=2.8, color=S.INK, transform=ax2.transAxes,
             clip_on=False)
    ax2.text(0.06, 0.96, "source", transform=ax2.transAxes, fontsize=S.FS_LEGEND, color=S.INK,
             va="center", ha="left")
    ax2.plot([0.03], [0.88], marker="s", ms=2.8, mfc="white", mec=S.INK, mew=0.7,
             transform=ax2.transAxes, clip_on=False)
    ax2.text(0.06, 0.88, "target", transform=ax2.transAxes, fontsize=S.FS_LEGEND, color=S.INK,
             va="center", ha="left")


# ------------------------------------------------------------------ f: molecular evidence
def panel_markers(sh, x0, y0, w, h, D):
    """The authors' own lineage markers in the labels that thin out and in those that appear."""
    c = D["cells"]
    feats = [("Sox9", "progenitor"), ("Ptf1a", "progenitor"), ("Cpa1", "tip / acinar"),
             ("Krt19", "ductal"), ("Neurog3", "endocrine progenitor"), ("Fev", "transition"),
             ("Ins1", "beta"), ("Gcg", "alpha"), ("Sst", "delta"), ("Ghrl", "epsilon")]
    feats = [(g, t) for g, t in feats if f"expr__{g}" in c.columns]
    groups = [(k, CT_COL[k]) for k in LOST + GAINED if k in set(c.cell_type)]
    ax = sh.ax(x0, y0, w, h)
    S.tidy(ax)
    for i, (g, _) in enumerate(feats):
        for j, (k, col) in enumerate(groups):
            v = c.loc[c.cell_type == k, f"expr__{g}"].to_numpy()
            if v.size < 20:
                continue
            pos = i + (j - (len(groups) - 1) / 2) * (0.78 / max(len(groups), 1))
            parts = ax.violinplot([v], positions=[pos], widths=0.72 / max(len(groups), 1),
                                  showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(col); b.set_alpha(0.65); b.set_edgecolor("none")
            ax.plot([pos - 0.03, pos + 0.03], [np.median(v)] * 2, color=S.INK, lw=S.LW_COMP)
    ax.set_xticks(np.arange(len(feats)))
    ax.set_xticklabels([g for g, _ in feats], fontsize=S.FS_TICK, style="italic")
    ax.set_xlim(-0.6, len(feats) - 0.4)
    ax.set_ylabel("log CP10k", fontsize=S.FS_AXLAB)
    ax.set_title("The authors' lineage markers in the labels that thin out (Multipotent, Tip, Trunk) "
                 "and in those that appear (Alpha, Beta, Epsilon, Mature Acinar)",
                 fontsize=S.FS_TITLE, color=S.INK, pad=4)
    ax.tick_params(labelsize=S.FS_TICK)
    for j, (k, col) in enumerate(groups):
        ax.plot([0.255 + 0.107 * j], [0.955], marker="o", ms=2.8, color=col, mec="none",
                transform=ax.transAxes, clip_on=False)
        ax.text(0.268 + 0.107 * j, 0.955, k, transform=ax.transAxes, fontsize=S.FS_MIN, color=col,
                ha="left", va="center")


# ------------------------------------------------------------------ sheets
def figure5(D, out, v):
    S.apply(); sh = S.Sheet(7.2, 12.3)
    y = 12.3
    sh.panel("a", 0.04, y - 0.06); panel_a(sh, 0.40, y - 1.46, 6.72, 1.34, D); y -= 1.58
    sh.panel("b", 0.04, y - 0.06); panel_views(sh, 0.40, y - 2.86, 6.72, 2.74, D); y -= 3.00
    sh.panel("c", 0.04, y - 0.06); panel_rejection(sh, 0.40, y - 2.56, 6.72, 2.44, D); y -= 2.68
    sh.panel("d", 0.04, y - 0.06); panel_bars(sh, 0.76, y - 1.56, 5.30, 0.98, D); y -= 1.76
    sh.panel("e", 0.04, y - 0.06); panel_composition(sh, 0.76, y - 1.26, 5.90, 0.96, D); y -= 1.60
    sh.panel("f", 0.04, y - 0.06); panel_markers(sh, 0.76, 0.58, 6.16, 0.88, D)
    sh.text(0.40, 0.30, "d, ribbon thickness is the transported mass itself, in the bars' own units and never "
                        "renormalised per pair; rejected cells never enter a ribbon. Hatched segments are the",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.text(0.40, 0.17, "rejected part of a label. e, left is the authors' composition of the FACS-sorted "
                        "population - the independent evidence - and no baseline is derived from it; right is",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.text(0.40, 0.04, "the rejected fraction inside each label, per pair and side. All three MNN correction "
                        "gates are open. Cell colours are keyed once, in b.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.save(out, f"Figure5_pancreas_{v}")


PANELS = {
    "a": lambda D, o, v: _single("pancreas_panel_a", 7.2, 1.70, lambda sh: panel_a(sh, 0.40, 0.14, 6.72, 1.42, D), o, v, "a"),
    "b": lambda D, o, v: _single("pancreas_panel_b", 7.2, 3.00, lambda sh: panel_views(sh, 0.40, 0.14, 6.72, 2.74, D), o, v, "b"),
    "c": lambda D, o, v: _single("pancreas_panel_c", 7.2, 2.70, lambda sh: panel_rejection(sh, 0.40, 0.14, 6.72, 2.44, D), o, v, "c"),
    "d": lambda D, o, v: _single("pancreas_panel_d", 7.2, 1.95, lambda sh: panel_bars(sh, 0.76, 0.56, 5.30, 1.00, D), o, v, "d"),
    "e": lambda D, o, v: _single("pancreas_panel_e", 7.2, 1.55, lambda sh: panel_composition(sh, 0.72, 0.38, 6.26, 1.00, D), o, v, "e"),
    "f": lambda D, o, v: _single("pancreas_panel_f", 7.2, 1.60, lambda sh: panel_markers(sh, 0.76, 0.40, 6.16, 0.86, D), o, v, "f"),
}


def _single(name, wd, ht, draw, out, v, letter):
    S.apply(); sh = S.Sheet(wd, ht)
    sh.panel(letter, 0.04, ht - 0.06)
    draw(sh)
    sh.save(out, f"{name}_{v}")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--analysis", type=Path, required=True)
    p.add_argument("--ot", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", nargs="*", default=None)
    p.add_argument("--version", default="V1")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    D = load(a)
    for k, fn in PANELS.items():
        if a.only and k not in a.only:
            continue
        print(f"== panel {k}")
        fn(D, a.out, a.version)
    if not a.only or "fig" in a.only:
        print("== Figure 5"); figure5(D, a.out, a.version)


if __name__ == "__main__":
    main()

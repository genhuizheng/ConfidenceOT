"""Figure 3, NBT-style pass (user 2026-12-28: the design of 21_ is right, the style is not NBT).

Same data and same panels as 21_zebrafish_fig3_v2.py (section 6 rerun outputs only; no refit, no gate /
preprocessing / cell change; one fixed UMAP). Style rules applied (nbt-figure-style skill):
  one bold lower-case letter per panel (a-k), no sub-numbering; short panel titles, all definitions in the caption;
  no paragraphs inside the figure; frameless untitled keys next to the panel that first uses an encoding;
  type from the nbt_style scale only (ticks 5.8, labels / titles 6.4, annotations >= 5.0);
  left / bottom spines, no grid, 0.55 pt lines; UMAPs unframed with one axis glyph; gene names italic;
  rows share left margins.

Usage: python 22_zebrafish_fig3_nbt.py --version N1
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle, FancyArrowPatch, Polygon  # noqa: E402

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("zf21", HERE / "21_zebrafish_fig3_v2.py")
V = importlib.util.module_from_spec(_s); _s.loader.exec_module(V)
Z, st = V.Z, V.st
RES = V.RES
PAIRS, TIMES, TLAB, PLAB = V.PAIRS, V.TIMES, V.TLAB, V.PLAB
RET, REJC, BG, COL, SHORT, GROUPS = V.RET, V.REJC, V.BG, V.COL, V.SHORT, V.GROUPS
FIB7, FIB8, FOCUS, CON_SRC, CON_TGT = V.FIB7, V.FIB8, V.FOCUS, V.CON_SRC, V.CON_TGT
ITAL = ("col11a1a", "col12a1a", "nppc", "cxcl12a", "cfd")
FS_T, FS_A, FS_K, FS_N = st.FS_TITLE, st.FS_AXLAB, st.FS_TICK, st.FS_ANNOT     # title, axis, tick, annotation
LETTER_X = 0.02
FIB_GROUPS_N = Z.FIB_GROUPS
import matplotlib.lines  # noqa: E402


def short(g):
    """Fibroblast states named by a gene are labelled with the gene alone (italic, see is_it); others as SHORT."""
    for m in ITAL:
        if f"({m})" in g:
            return m
    return SHORT[g]


def is_it(g):
    return any(f"({m})" in g for m in ITAL)


def italicise(labels, groups):
    for tl, g in zip(labels, groups):
        if is_it(g):
            tl.set_fontstyle("italic")


def title_it(sh, x, y, gene, rest):
    """Italic gene symbol followed by roman text (mathtext would set the digits upright)."""
    t = sh.text(x, y, gene, fontsize=FS_T, color=st.INK, va="bottom", fontstyle="italic")
    r = sh.fig.canvas.get_renderer()
    w = t.get_window_extent(renderer=r).width / sh.fig.dpi
    sh.text(x + w, y, rest, fontsize=FS_T, color=st.INK, va="bottom")


def title(sh, x, y, s):
    sh.text(x, y, s, fontsize=FS_T, color=st.INK, va="bottom")


def umap_off(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def umap_glyph(ax, x0, y0, L):
    ax.annotate("", (x0 + L, y0), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.55, color=st.INK,
                                                             mutation_scale=4))
    ax.annotate("", (x0, y0 + L), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.55, color=st.INK,
                                                             mutation_scale=4))
    ax.text(x0 + L / 2, y0 - 0.25 * L, "UMAP1", ha="center", va="top", fontsize=st.FS_MIN, color=st.INK)
    ax.text(x0 - 0.25 * L, y0 + L / 2, "UMAP2", ha="right", va="center", rotation=90, fontsize=st.FS_MIN,
            color=st.INK)


def fig_circle(sh, x, y, r, **kw):
    """A true circle of radius r inches at (x, y) inches in figure coordinates."""
    return matplotlib.patches.Ellipse((x / sh.W, y / sh.H), 2 * r / sh.W, 2 * r / sh.H, transform=sh.fig.transFigure,
                                      figure=sh.fig, **kw)


def dot_key(sh, x, y, items, step=0.55):
    for i, (c, t) in enumerate(items):
        sh.fig.patches.append(fig_circle(sh, x + i * step, y, 0.022, fc=c, lw=0))
        sh.text(x + i * step + 0.05, y, t, fontsize=st.FS_LEGEND, color=st.INK, va="center")


def hatch_key(sh, x, y):
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    for i, (lab, solid) in enumerate((("retained", True), ("rejected", False))):
        sh.fig.patches.append(Rectangle(((x + i * 0.62) / sh.W, (y - 0.035) / sh.H), 0.09 / sh.W, 0.07 / sh.H,
                                        transform=sh.fig.transFigure, figure=sh.fig,
                                        facecolor="#6B7177" if solid else V.tint("#6B7177"), edgecolor="#6B7177",
                                        hatch=None if solid else "//////", lw=0))
        sh.text(x + i * 0.62 + 0.13, y, lab, fontsize=st.FS_LEGEND, color=st.INK, va="center")
    plt.rcParams["hatch.linewidth"] = hl


# ------------------------------------------------------------------------------------------------------------ a
ICONS = HERE / "icons"     # the user's icons (2026-12-28), cropped to content; alpha kept


def icon(ax, name, x0, yc, w=None, h=None):
    """Place icon `name` with its left edge at x0 and vertical centre yc, inches inside a 1:1 panel axis."""
    img = plt.imread(ICONS / f"{name}.png")
    r = img.shape[0] / img.shape[1]
    if w is None:
        w = h / r
    h = w * r
    ax.imshow(img, extent=(x0, x0 + w, yc - h / 2, yc + h / 2), interpolation="antialiased", zorder=2)
    return w, h


def panel_a(sh, C, x, y, w, h):
    ax = sh.ax(x, y, w, h); ax.set_xlim(0, w); ax.set_ylim(0, h); ax.axis("off")
    n = C.groupby("time").size(); hearts = C.groupby("time").replicate.nunique()
    # top: adult zebrafish -> ventricular cryoinjury
    yt = h - 0.20
    fw, fh = icon(ax, "zebrafish", 0.0, yt, w=0.58)
    ax.add_patch(FancyArrowPatch((0.62, yt), (0.76, yt), arrowstyle="-|>", mutation_scale=st.ARROW_MS,
                                 lw=st.LW_ARROW, color=st.INK))
    pw, ph = icon(ax, "cryoinjury_probe", 0.78, yt - 0.02, h=0.40)
    yl = yt - 0.25
    ax.text(0.29, yl, "adult zebrafish", ha="center", va="top", fontsize=FS_N, color=st.INK)
    ax.text(0.78 + pw / 2, yl, "cryoinjury", ha="center", va="top", fontsize=FS_N, color=st.INK)
    # hearts sampled per time point
    row, y0 = 0.39, h - 0.76
    bx, hx0 = 0.03, 0.10                                   # bracket line, heart icons
    for i, t in enumerate(TIMES):
        yc = y0 - i * row
        icon(ax, "heart_uninjured" if t == "Ctrl" else "heart_injured", hx0, yc, h=0.31)
        ax.plot([bx, hx0 - 0.01], [yc, yc], color=st.INK, lw=st.LW_ARROW, solid_capstyle="butt")
        ax.text(0.36, yc + 0.065, "Ctrl, uninjured" if t == "Ctrl" else TLAB[t], va="center", fontsize=FS_T,
                color=st.INK)
        ax.text(0.36, yc - 0.085, f"{n[t]:,} cells, {hearts[t]} hearts", va="center", fontsize=FS_N, color=st.INK)
    # bottom: dissociation -> scRNA-seq
    yb = 0.13
    # every time point's hearts are dissociated: one line joins the four hearts and runs down to the cells
    ax.plot([bx, bx, 0.05], [y0, yb, yb], color=st.INK, lw=st.LW_ARROW, solid_joinstyle="miter",
            solid_capstyle="butt")
    ax.add_patch(FancyArrowPatch((0.045, yb), (0.10, yb), arrowstyle="-|>", mutation_scale=st.ARROW_MS,
                                 lw=st.LW_ARROW, color=st.INK, shrinkA=0, shrinkB=0))
    dw, dh = icon(ax, "dissociation", 0.10, yb, w=0.50)
    ax.text(0.66, yb, "single-cell\nRNA-seq", va="center", fontsize=FS_N, color=st.INK, linespacing=1.15)


def render_a_only(version):
    out = RES / "figures" / "zebrafish_nbt" / "panel_a" / version; out.mkdir(parents=True, exist_ok=True)
    C = pd.read_csv(V.AN / "cells.tsv.gz", sep="\t", usecols=["time", "replicate"])
    st.apply()
    sh = st.Sheet(1.50, 2.70)
    sh.panel("a", LETTER_X, 2.60)
    panel_a(sh, C, 0.22, 0.10, 1.18, 2.45)
    sh.save(out, "panel_a", dpi=600)


# ------------------------------------------------------------------------------------------------------------ b
def panel_b(sh, C, x, y, s, lx):
    ax = sh.ax(x, y, s, s); umap_off(ax)
    D = C.iloc[np.random.default_rng(0).permutation(len(C))]
    Z.scatter(ax, D.umap1.values, D.umap2.values, D.group.map(COL).values, s=0.16)
    ax.set_aspect("equal", adjustable="datalim")
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    umap_glyph(ax, x0 + 0.02 * (x1 - x0), y0 + 0.03 * (y1 - y0), 0.12 * (x1 - x0))
    step = st.leading(st.FS_LEGEND) * 1.55
    top = y + s - 0.05
    for i, g in enumerate(GROUPS):
        yy = top - i * step
        sh.fig.patches.append(fig_circle(sh, lx + 0.03, yy, 0.024, fc=COL[g], lw=0))
        sh.text(lx + 0.09, yy, short(g), fontsize=st.FS_LEGEND, color=st.INK, va="center",
                fontstyle="italic" if is_it(g) else "normal")
    # bracket naming the fibroblast states (their labels are the genes the authors named them by)
    yb0, yb1 = top + 0.04, top - (len(FIB_GROUPS_N) - 1) * step - 0.04
    bx = lx + 0.62
    sh.fig.add_artist(matplotlib.lines.Line2D([bx / sh.W, (bx + 0.04) / sh.W, (bx + 0.04) / sh.W, bx / sh.W],
                                              [yb0 / sh.H, yb0 / sh.H, yb1 / sh.H, yb1 / sh.H], lw=0.5, color=st.INK))
    sh.text(bx + 0.08, (yb0 + yb1) / 2, "fibroblast states", rotation=90, ha="left", va="center",
            fontsize=st.FS_LEGEND, color=st.INK)


# ------------------------------------------------------------------------------------------------------------ c
def panel_c(sh, C, x, y, s, gx, gy):
    for r, (k, u, src, tgt) in enumerate(PAIRS):
        for j, side in enumerate(("source", "target")):
            t = src if side == "source" else tgt
            ax = sh.ax(x + j * (s + gx), y + (2 - r) * (s + gy), s, s); umap_off(ax)
            Z.bg(ax, C, s=0.05)
            D = C[C.time == t]
            ret = D[f"retained__{k}__{side}"].astype(bool).values
            Z.scatter(ax, D.umap1.values[ret], D.umap2.values[ret], RET, s=0.09, z=1)
            Z.scatter(ax, D.umap1.values[~ret], D.umap2.values[~ret], REJC, s=0.09, z=2)
            ax.set_aspect("equal", adjustable="datalim")
            ax.text(0.5, -0.04, f"{TLAB[t]}, {(~ret).mean():.0%} rejected", transform=ax.transAxes, ha="center",
                    va="top", fontsize=FS_N, color=st.INK)
            if r == 0:
                ax.set_title(side, fontsize=FS_A, color=st.INK, pad=2)
            if j == 0:
                ax.text(-0.06, 0.5, PLAB[k], transform=ax.transAxes, rotation=90, ha="right", va="center",
                        fontsize=FS_A, color=st.INK)


# ------------------------------------------------------------------------------------------------------------ d
def panel_d(sh, flows, Rtab, x, y, w, h):
    ax = sh.ax(x, y, w, h)
    bw, gap = 0.075, 0.045
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45

    def bar(x0, k, side):
        g = Rtab[(Rtab.pair == k) & (Rtab.side == side)].set_index("state").reindex(FIB8).fillna(0)
        n = g.cells.sum()
        share, ret = (g.cells / n).to_numpy(), ((g.cells - g.rejected) / n).to_numpy()
        y0 = np.concatenate([[0], np.cumsum(share)])[:-1]
        for i, s_ in enumerate(FIB8):
            if share[i] <= 0:
                continue
            ax.add_patch(Rectangle((x0, y0[i]), bw, ret[i], facecolor=COL[s_], lw=0))
            ax.add_patch(Rectangle((x0, y0[i] + ret[i]), bw, share[i] - ret[i], facecolor=V.tint(COL[s_]),
                                   edgecolor=COL[s_], hatch="//////", lw=0))
        ax.text(x0 + (bw if side == "target" else 0), -0.02, f"{100 * (1 - ret.sum()):.0f}%",
                ha="right" if side == "target" else "left", va="bottom", fontsize=FS_N, color=st.INK)
        return y0, ret

    for ki, (k, u, src, tgt) in enumerate(PAIRS):
        xs_, xt_ = ki + gap / 2, ki + 1 - gap / 2 - bw
        ys, rs = bar(xs_, k, "source"); yt, rt = bar(xt_, k, "target")
        A = V.agg_flow(flows[k]); A["sg"] = A.source_group.map(Z.group_of)
        Mall = A.pivot_table(index="sg", columns="tg", values="mass", aggfunc="sum").reindex(
            index=GROUPS, columns=GROUPS).fillna(0)
        rowtot, coltot = Mall.sum(1).reindex(FIB8).to_numpy(), Mall.sum(0).reindex(FIB8).to_numpy()
        M = Mall.reindex(index=FIB8, columns=FIB8).to_numpy()
        with np.errstate(invalid="ignore", divide="ignore"):
            Rn = np.nan_to_num(M / rowtot[:, None]); Cn = np.nan_to_num(M / coltot[None, :])
        o_s, o_t = ys.copy(), yt.copy()
        xl, xr = xs_ + bw, xt_
        xx = np.linspace(xl, xr, 40); ww = (1 - np.cos(np.pi * (xx - xl) / (xr - xl))) / 2
        for i, s_ in enumerate(FIB8):
            for j in range(len(FIB8)):
                ha, hb = rs[i] * Rn[i, j], rt[j] * Cn[i, j]
                if ha <= 0 and hb <= 0:
                    continue
                top = o_s[i] + (o_t[j] - o_s[i]) * ww
                bot = o_s[i] + ha + (o_t[j] + hb - o_s[i] - ha) * ww
                o_s[i] += ha; o_t[j] += hb
                ax.add_patch(Polygon(np.c_[np.r_[xx, xx[::-1]], np.r_[top, bot[::-1]]], closed=True,
                                     facecolor=COL[s_], alpha=0.40, lw=0))
    plt.rcParams["hatch.linewidth"] = hl
    ax.set_xlim(-0.05, 3.05); ax.set_ylim(1.0, -0.10)
    ax.set_xticks(range(4)); ax.set_xticklabels([TLAB[t] for t in TIMES])
    ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"])
    ax.set_ylabel("fraction of fibroblasts", fontsize=FS_A, labelpad=2)
    ax.spines["left"].set_bounds(0, 1)
    st.tidy(ax)


# ------------------------------------------------------------------------------------------------------------ e
def panel_e(sh, Rtab, x, y, cw, rh):
    ax = sh.ax(x, y, cw * 6, rh * len(FIB8))
    M = Rtab.pivot_table(index="state", columns=["pair", "side"], values="frac").reindex(index=FIB8, columns=V.SIDES)
    N = Rtab.pivot_table(index="state", columns=["pair", "side"], values="cells").reindex(index=FIB8, columns=V.SIDES)
    ax.imshow(M.values, cmap=V.REJ_CMAP, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    for i in range(len(FIB8)):
        for j in range(6):
            v, n = M.values[i, j], N.values[i, j]
            if np.isnan(v):
                continue
            if n < 10:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, hatch="////", ec=st.NEUTRAL, lw=0))
            ax.text(j, i, f"{v * 100:.0f}", ha="center", va="center", fontsize=FS_N,
                    color="white" if v > 0.55 else st.INK)
    plt.rcParams["hatch.linewidth"] = hl
    ax.set_yticks(range(len(FIB8))); ax.set_yticklabels([short(g) for g in FIB8]); italicise(ax.get_yticklabels(), FIB8)
    ax.set_xticks(range(6))
    ax.set_xticklabels([f"{TLAB[V.tside(k, s)]}\n{'src' if s == 'source' else 'tgt'}" for k, s in V.SIDES],
                       fontsize=FS_N)
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for j in (1.5, 3.5):
        ax.axvline(j, color="white", lw=1.6)
    return ax


# ------------------------------------------------------------------------------------------------------------ f
def panel_f(sh, C, flows, x, y, cw, rh, g):
    out, xx = [], x
    for i, (k, u, src, tgt) in enumerate(PAIRS):
        A = V.agg_flow(flows[k]); tot = A.mass.sum(); A["sg"] = A.source_group.map(Z.group_of)
        M = A.pivot_table(index="sg", columns="tg", values="mass", aggfunc="sum").reindex(index=FIB7,
                                                                                         columns=GROUPS).fillna(0)
        rowm = M.sum(1); S = M.div(rowm.replace(0, np.nan), axis=0)
        Cs = C[C.time == src]
        retf = Cs.groupby("group")[f"retained__{k}__source"].mean().reindex(FIB7)
        ncell = Cs.groupby("group").size().reindex(FIB7).fillna(0).astype(int)
        tx = sh.ax(xx, y, 0.46, rh * len(FIB7)); tx.axis("off")
        tx.set_xlim(0, 0.46); tx.set_ylim(len(FIB7) - 0.5, -0.5)
        for j, gname in enumerate(FIB7):
            tx.text(0.10, j, "\u2013" if ncell[gname] == 0 else f"{100 * retf[gname]:.0f}", ha="center",
                    va="center", fontsize=FS_N, color=st.INK)
            tx.text(0.34, j, f"{100 * rowm[gname] / tot:.1f}", ha="center", va="center", fontsize=FS_N, color=st.INK)
        tx.text(0.10, -0.85, "% cells\nretained", ha="center", va="bottom", fontsize=FS_N, color=st.INK,
                linespacing=1.1)
        tx.text(0.34, -0.85, "% pair\nmass", ha="center", va="bottom", fontsize=FS_N, color=st.INK, linespacing=1.1)
        if i == 0:
            for j, gname in enumerate(FIB7):
                tx.text(-0.03, j, short(gname), ha="right", va="center", fontsize=FS_K, color=st.INK,
                        fontstyle="italic" if is_it(gname) else "normal")
        ax = sh.ax(xx + 0.48, y, cw * len(GROUPS), rh * len(FIB7))
        im = ax.imshow(S.values, cmap=Z.CMAP, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
        ax.set_xticks(range(len(GROUPS))); ax.set_xticklabels([short(c) for c in GROUPS], rotation=90, fontsize=FS_N)
        italicise(ax.get_xticklabels(), GROUPS)
        ax.set_yticks([])
        ax.tick_params(length=0, pad=1)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(PLAB[k], fontsize=FS_A, color=st.INK, pad=2)
        out.append(S.assign(pair=k, cells_retained=retf.values, mass_share_of_pair=(rowm / tot).values))
        xx += 0.48 + cw * len(GROUPS) + g
    return im, pd.concat(out)


# ------------------------------------------------------------------------------------------------------------ g/h
def zoom_frame(ax):
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.4); sp.set_color(st.NEUTRAL)


def panel_g(sh, C, box, x, y, s, g):
    D = C[(C.time == "7dpi") & (C.Cell_type == FOCUS)]
    for j, (k, side) in enumerate((("3-7", "target"), ("7-30", "source"))):
        ax = sh.ax(x + j * (s + g), y, s, s); ax.set_xticks([]); ax.set_yticks([])
        Z.bg(ax, C, s=0.6)
        ret = D[f"retained__{k}__{side}"].astype(bool).values
        Z.scatter(ax, D.umap1.values[ret], D.umap2.values[ret], RET, s=1.0, z=2)
        Z.scatter(ax, D.umap1.values[~ret], D.umap2.values[~ret], REJC, s=1.0, z=3)
        Z.crop(ax, box); zoom_frame(ax)
        ax.set_title(f"{'target of' if side == 'target' else 'source of'} {PLAB[k]}", fontsize=FS_A, color=st.INK,
                     pad=2)
        ax.text(0.5, -0.04, f"{int(ret.sum()):,} retained, {int((~ret).sum()):,} rejected", transform=ax.transAxes,
                ha="center", va="top", fontsize=FS_N, color=st.INK)


def panel_h(sh, C, box, genes, x, y, s, g):
    for i, gname in enumerate(genes):
        ax = sh.ax(x + i * (s + g), y, s, s); ax.set_xticks([]); ax.set_yticks([])
        v = C[f"expr__{gname}"].values
        inside = ((C.umap1 >= box[0]) & (C.umap1 <= box[1]) & (C.umap2 >= box[2]) & (C.umap2 <= box[3])).values
        o = np.argsort(v)
        ax.scatter(C.umap1.values[o], C.umap2.values[o], c=v[o], s=0.6, lw=0, cmap=Z.CMAP, rasterized=True, vmin=0,
                   vmax=np.quantile(v[inside & (v > 0)], 0.99))
        Z.crop(ax, box); zoom_frame(ax)
        ax.set_title(gname, fontsize=FS_A, color=st.INK, pad=2, fontstyle="italic")


def ramp_key(sh, x, y, w=0.45):
    for i, f in enumerate(np.linspace(0, 1, 16)):
        sh.fig.patches.append(Rectangle(((x + i * w / 16) / sh.W, (y - 0.035) / sh.H), (w / 16) / sh.W, 0.07 / sh.H,
                                        transform=sh.fig.transFigure, figure=sh.fig, fc=Z.CMAP(f), lw=0))
    sh.text(x - 0.04, y, "0", ha="right", va="center", fontsize=st.FS_LEGEND, color=st.INK)
    sh.text(x + w + 0.04, y, "99th percentile, log1p CP10k", va="center", fontsize=st.FS_LEGEND, color=st.INK)


# ------------------------------------------------------------------------------------------------------------ i
def panel_i(sh, pb, mk, x, y, w, h):
    pair, side, val = CON_SRC
    d = pb[(pb.pair == pair) & (pb.side == side) & (pb.value == val) & (pb.label == "Cell_type")]
    d = d.dropna(subset=["p_bh", "log2fc"])
    ax = sh.ax(x, y, w, h); st.tidy(ax)
    yv = -np.log10(d.p_bh.clip(lower=1e-300)); sig = d.p_bh < 0.05
    up = sig & (d.log2fc > 0); dn = sig & (d.log2fc < 0)
    ax.scatter(d.log2fc[~sig], yv[~sig], s=1.4, c=st.NEUTRAL, lw=0, rasterized=True, label="FDR \u2265 0.05")
    ax.scatter(d.log2fc[up], yv[up], s=2.2, c=REJC, lw=0, rasterized=True, label=f"up in rejected ({int(up.sum())})")
    ax.scatter(d.log2fc[dn], yv[dn], s=2.2, c=RET, lw=0, rasterized=True, label=f"up in retained ({int(dn.sum())})")
    ax.axhline(-np.log10(0.05), **st.REF_KW)
    lab = list(d[up].nsmallest(3, "p_bh").gene) + list(d[dn].nsmallest(3, "p_bh").gene) + list(mk)
    ymax = float(yv.max()); placed = {}
    for gname in dict.fromkeys(lab):
        r = d[d.gene == gname].iloc[0]
        yy = -np.log10(max(r.p_bh, 1e-300)); sgn = 1 if r.log2fc > 0 else -1; ty = yy
        for py in sorted(placed.get(sgn, []), reverse=True):
            if abs(ty - py) < 0.075 * ymax:
                ty = py - 0.075 * ymax
        placed.setdefault(sgn, []).append(ty)
        ax.annotate(gname, (r.log2fc, yy), xytext=(r.log2fc + sgn * 0.5, ty), fontsize=FS_N, color=st.INK,
                    fontstyle="italic", va="center", ha="left" if sgn > 0 else "right",
                    arrowprops=dict(arrowstyle="-", lw=0.35, color=st.INK, shrinkA=0.5, shrinkB=0.5,
                                    relpos=(0, 0.5) if sgn > 0 else (1, 0.5)))
    lo, hi = ax.get_xlim(); ax.set_xlim(lo - 0.3 * (hi - lo), hi + 0.12 * (hi - lo))
    ax.set_xlabel("log$_2$ fold change, rejected / retained", fontsize=FS_A, labelpad=1.5)
    ax.set_ylabel("\u2212log$_{10}$ FDR", fontsize=FS_A, labelpad=1.5)
    ax.legend(loc="upper right", fontsize=st.FS_LEGEND, frameon=False, handletextpad=0.1, markerscale=2.2,
              borderaxespad=0.1, labelspacing=0.35)
    return int(d.replicates_used.iloc[0]), int(up.sum()), int(dn.sum())


# ------------------------------------------------------------------------------------------------------------ j
def panel_j(sh, gsea, x, y, cw, rh):
    def get(con):
        p, s, v = con
        return gsea[(gsea.pair == p) & (gsea.side == s) & (gsea.value == v) & (gsea.label == "Cell_type")
                    & (gsea.level == "replicates")].set_index("Term")
    a, b = get(CON_SRC), get(CON_TGT)
    terms = list(a[a.fdr < 0.05].sort_values("NES", ascending=False).index)
    ax = sh.ax(x, y, cw * 2, rh * len(terms))
    for j, g in enumerate((a, b)):
        for i, t in enumerate(terms):
            if t not in g.index:
                continue
            n, f = g.loc[t, "NES"], g.loc[t, "fdr"]; c = REJC if n > 0 else RET
            ax.scatter(j, i, s=(abs(n) * 2.4) ** 1.7, c=c if f < 0.05 else "white", edgecolors=c, lw=0.5)
    ax.set_xlim(-0.6, 1.6); ax.set_ylim(len(terms) - 0.5, -0.5)
    ax.set_yticks(range(len(terms))); ax.set_yticklabels([Z.TERM_LAB(t) for t in terms], fontsize=FS_N)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["source,\n7\u219230 dpi", "target,\n3\u21927 dpi"], fontsize=FS_N)
    ax.xaxis.tick_top(); ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    return terms, int(a.retained_cells.iloc[0]) if "retained_cells" in a else None


def gsea_key(sh, x, y):
    sh.text(x, y, "|NES|", fontsize=st.FS_LEGEND, color=st.INK, va="center")
    for i, v in enumerate((1.5, 2.0, 2.5)):
        sh.fig.patches.append(fig_circle(sh, x + 0.36 + i * 0.27, y, (np.sqrt((v * 2.4) ** 1.7) / 72 / 2), fc="white",
                                                        ec=st.INK, lw=0.5))
        sh.text(x + 0.42 + i * 0.27, y, f"{v}", fontsize=st.FS_LEGEND, color=st.INK, va="center")
    y2 = y - 0.13
    for i, (c, t, filled) in enumerate(((REJC, "up in rejected", True), (RET, "up in retained", True),
                                        (st.INK, "FDR \u2265 0.05", False))):
        sh.fig.patches.append(fig_circle(sh, x + 0.04 + i * 0.68, y2, 0.03,
                                                        fc=c if filled else "white", ec=c, lw=0.5))
        sh.text(x + 0.10 + i * 0.68, y2, t, fontsize=st.FS_LEGEND, color=st.INK, va="center")


# ------------------------------------------------------------------------------------------------------------ k
def panel_k(sh, C, progs, x, y, w, h):
    pair, side, val = CON_SRC
    D = C[(C.time == V.tside(pair, side)) & (C.Cell_type == val)].copy()
    D["ret"] = D[f"retained__{pair}__{side}"].astype(bool)
    cnt = D.groupby(["replicate", "ret"]).size().unstack(fill_value=0)
    hearts = list(cnt[(cnt[True] >= 10) & (cnt[False] >= 10)].index)
    ax = sh.ax(x, y, w, h); st.tidy(ax)
    rows = []
    for i, p in enumerate(progs):
        m = D[D.replicate.isin(hearts)].groupby(["replicate", "ret"])[f"score__{p}"].mean().unstack()
        z = (m - m.values.mean()) / m.values.std()
        for hrt in m.index:
            ax.plot([i * 2.2, i * 2.2 + 1], [z.loc[hrt, True], z.loc[hrt, False]], color=st.NEUTRAL, lw=0.5, zorder=1)
        ax.scatter([i * 2.2] * len(m), z[True], s=8, c=RET, lw=0, zorder=2)
        ax.scatter([i * 2.2 + 1] * len(m), z[False], s=8, c=REJC, lw=0, zorder=2)
        ax.text(i * 2.2 + 0.5, 1.0, f"{int((m[False] > m[True]).sum())}/{len(m)}", transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=FS_N, color=st.INK)
        rows.append(m.assign(program=p).reset_index())
    ax.set_xticks([i * 2.2 + 0.5 for i in range(len(progs))])
    ax.set_xticklabels([Z.TERM_LAB(p).replace(" via NF-\u03baB", "").replace(" checkpoint", "")
                        .replace("estrogen early", "estrogen\nearly") for p in progs])
    ax.set_ylabel("score, z per program", fontsize=FS_A, labelpad=1.5)
    ax.set_yticks([-1, 0, 1, 2])
    ax.tick_params(axis="x", length=0, pad=2)
    return hearts, pd.concat(rows)


# ---------------------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--version", required=True)
    ap.add_argument("--only-a", action="store_true")
    a = ap.parse_args()
    if a.only_a:
        render_a_only(a.version); return
    out = RES / "figures" / "zebrafish_nbt" / a.version; out.mkdir(parents=True, exist_ok=True)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)
    C, flows, summ, fits, gsea, pb, deg_i = V.load()
    assert len(C) == 140379
    st.apply()
    plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.it": "Arial:italic", "mathtext.rm": "Arial",
                         "mathtext.default": "regular"})
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    Rtab = V.rejected_table(C)
    # row 1 -------------------------------------------------------------------------------------------------
    top = H - 0.10
    sh.panel("a", LETTER_X, top)
    panel_a(sh, C, 0.20, top - 2.52, 1.18, 2.45)
    sh.panel("b", 1.42, top)
    title(sh, 1.62, top - 0.17, "Joint UMAP, 140,379 cells")
    panel_b(sh, C, 1.50, top - 2.52, 2.40, 4.02)
    sh.panel("c", 5.05, top)
    panel_c(sh, C, 5.42, top - 2.47, 0.76, 0.05, 0.16)
    dot_key(sh, 5.45, top - 2.72, [(RET, "retained"), (REJC, "rejected"), (BG, "other cells")], step=0.58)
    # row 2 -------------------------------------------------------------------------------------------------
    y2 = top - 4.30
    sh.panel("d", LETTER_X, y2 + 1.42)
    title(sh, 0.24, y2 + 1.25, "Fibroblast states over time")
    panel_d(sh, flows, Rtab, 0.62, y2 + 0.05, 3.55, 1.12)
    hatch_key(sh, 2.75, y2 + 1.31)
    sh.panel("e", 4.48, y2 + 1.42)
    title(sh, 4.68, y2 + 1.25, "Rejected fibroblasts (%)")
    panel_e(sh, Rtab, 5.52, y2 + 0.10, 0.27, 0.128)
    # row 3 -------------------------------------------------------------------------------------------------
    y3 = y2 - 1.78
    sh.panel("f", LETTER_X, y3 + 1.62)
    title(sh, 0.24, y3 + 1.45, "Retained\u2192retained coupling mass of each fibroblast state, by target group")
    im, S = panel_f(sh, C, flows, 0.95, y3 + 0.58, 0.064, 0.095, 0.14)
    S.to_csv(sd / "f_fibroblast_rows.tsv", sep="\t")
    cax = sh.ax(6.80, y3 + 0.60, 0.05, 0.62)
    cb = plt.colorbar(im, cax=cax); cb.outline.set_visible(False); cb.ax.tick_params(length=1.5)
    cb.set_ticks([0, 0.5, 1]); cb.set_label("share of row", fontsize=FS_N, labelpad=1)
    # row 4 -------------------------------------------------------------------------------------------------
    y4 = y3 - 1.46
    box = Z.bbox_of(C, (C.time == "7dpi") & (C.Cell_type == FOCUS), pad=0.5, q=(0.02, 0.98))
    sh.panel("g", LETTER_X, y4 + 1.50)
    title_it(sh, 0.24, y4 + 1.33, "col12a1a", " fibroblasts, 7 dpi")
    panel_g(sh, C, box, 0.40, y4 + 0.14, 1.00, 0.08)
    up, dn, _ = V.marker_genes(pb, C); genes = up + dn
    sh.panel("h", 2.92, y4 + 1.50)
    panel_h(sh, C, box, genes, 3.12, y4 + 0.30, 0.92, 0.06)
    ramp_key(sh, 3.30, y4 + 0.14)
    # row 5 -------------------------------------------------------------------------------------------------
    y5 = 0.32
    sh.panel("i", LETTER_X, y5 + 1.72)
    n, nu, nd = panel_i(sh, pb, genes, 0.50, y5 + 0.22, 1.85, 1.22)
    title(sh, 0.24, y5 + 1.55, f"Rejected vs retained, {n} hearts")
    sh.panel("j", 2.62, y5 + 1.72)
    title(sh, 2.82, y5 + 1.55, "Hallmark GSEA, heart level")
    terms, _ = panel_j(sh, gsea, 3.90, y5 + 0.10, 0.36, 0.083)
    gsea_key(sh, 2.82, y5 - 0.12)
    sh.panel("k", 4.82, y5 + 1.72)
    a_ = gsea[(gsea.pair == CON_SRC[0]) & (gsea.side == CON_SRC[1]) & (gsea.value == FOCUS) &
              (gsea.level == "replicates")].set_index("Term")
    pos = list(a_[a_.fdr < 0.05].sort_values("NES", ascending=False).index[:2])
    neg = list(a_[a_.fdr < 0.05].sort_values("NES").index[:2])
    hearts, PS = panel_k(sh, C, pos + neg, 5.38, y5 + 0.26, 1.70, 1.11)
    title(sh, 5.02, y5 + 1.55, f"Program scores per heart ({len(hearts)})")
    PS.to_csv(sd / "k_per_heart_scores.tsv", sep="\t", index=False)
    Rtab.to_csv(sd / "d_e_rejected_fibroblast_states.tsv", sep="\t", index=False)
    json.dump({"i": {"hearts": n, "up": nu, "down": nd}, "j_terms": terms, "k_programs": pos + neg,
               "k_hearts": hearts, "h_genes": genes}, open(sd / "numbers.json", "w"), indent=1)
    sh.save(out, "Figure3_zebrafish", dpi=400)


if __name__ == "__main__":
    main()

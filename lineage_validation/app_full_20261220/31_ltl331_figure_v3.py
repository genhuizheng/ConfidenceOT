"""Figure 4/5, rebuilt from the original global figure with the focused analysis added after it.

The N and R series replaced the global correspondence results with a focused statistical investigation.
That was the wrong move: the global panels are what give the focused result its context. This rebuilds on
23_ltl331_figure.py's panels - the design, the joint UMAP, all fourteen gate UMAPs, the mass-true alluvial,
all seven state matrices - and then adds the focused levels, in the zebrafish figure's three-level order.

  Level I   a design \u00b7 b joint UMAP and the eight collections \u00b7 c all fourteen gate UMAPs
  Level II  d composition and mass-true alluvial \u00b7 e rejection per state and side \u00b7 f where each
            state's nominal mass goes, all states and all seven pairs \u00b7 g all seven state matrices
  Level III h the focal population, zoomed \u00b7 i its incoming and outgoing transport \u00b7 j its markers
            \u00b7 k rejected vs retained \u00b7 l the programmes, with the depth adjustment's verdict

Nothing is refitted, recalibrated or re-preprocessed. The depth adjustment of 30_ltl331_focal_stats.py is
reused as it stands; its full tables are in the supplement.

Usage: python 31_ltl331_figure_v3.py --version V1 [--what main|supp]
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
from matplotlib.patches import Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def _mod(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


F = _mod("ltl331_fig", HERE / "23_ltl331_figure.py")
G = _mod("ltl331_fig2", HERE / "29_ltl331_figure_v2.py")
st = F.st
RES, AN = F.RES, F.AN
ASSESS = RES / "figures" / "ltl331" / "assessment"
STATES, SCOL, SLAB = F.STATES, F.SCOL, F.SLAB
PAIRS, PSHORT, TIMES, TLAB = F.PAIRS, F.PSHORT, F.TIMES, F.TLAB
RET, REJ, BG = F.RET, F.REJ, F.BG
blank, umap, ttl, tint = F.blank, F.umap, F.ttl, F.tint
FOCAL_TIME, FOCAL_STATE, BACK, FWD = G.FOCAL_TIME, G.FOCAL_STATE, G.BACK, G.FWD
FOCAL_CLUSTER, CATS, CATCOL = G.FOCAL_CLUSTER, G.CATS, G.CATCOL
SIDES = G.SIDES
MARKERS = ["NKX3-1", "AR", "FOLH1", "KLK3", "CHGA", "SYP"]      # author-supported, AR axis first
ZOOM_Q = 0.005                      # the focal region: the central 99% of the focal cells
SHORT = {"AR-high PRAD": "AR-high PRAD", "AR-low PRAD": "AR-low PRAD", "pre / early EMT": "pre/early EMT",
         "intermediate EMT / stem": "interm. EMT/stem", "NEPC ASCL1+": "NEPC ASCL1+",
         "early NEPC ASCL1-": "early NEPC ASCL1\u2212", "terminal NEPC ASCL1-": "terminal NEPC ASCL1\u2212",
         "other NEPC ASCL1-": "other NEPC ASCL1\u2212"}


# ---------------------------------------------------------------- d's own key: fill pattern and ribbon
def key_d(sh, x, y, w, h, short=False):
    """d's own key, on two lines: the eight states above - repeated here, five inches from b's legend,
    because d, e, f and g all colour by state - and below it the fill pattern and the ribbon, which only d
    uses and which nothing else on the page keys."""
    ax = sh.ax(x, y, w, h); blank(ax); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    cx = 0.004
    for s_ in STATES:                                  # line 1: the states, in the legend's order
        ax.add_patch(Rectangle((cx, 0.60), 0.015, 0.30, facecolor=SCOL[s_], lw=0))
        ax.text(cx + 0.021, 0.75, SHORT[s_], va="center", fontsize=4.4, color=st.INK)
        cx += 0.021 + 0.0062 * len(SHORT[s_]) + 0.016
    hl0 = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.40
    c = SCOL["AR-low PRAD"]
    ax.add_patch(Rectangle((0.004, 0.08), 0.015, 0.30, facecolor=c, lw=0))
    ax.text(0.025, 0.23, "retained", va="center", fontsize=4.4, color=st.INK)
    ax.add_patch(Rectangle((0.082, 0.08), 0.015, 0.30, facecolor=tint(c, 0.45), edgecolor=c,
                           hatch="/////", lw=0))
    ax.text(0.103, 0.23, "rejected", va="center", fontsize=4.4, color=st.INK)
    plt.rcParams["hatch.linewidth"] = hl0
    ax.add_patch(Rectangle((0.162, 0.16), 0.045, 0.15, facecolor=c, alpha=0.55, lw=0))
    ax.text(0.213, 0.23, "ribbon: retained \u2192 retained mass" if short else
            "ribbon: retained \u2192 retained mass, on the same axis as the bars (uniform marginals, so a "
            "state's nominal mass is its share of the side's cells)",
            va="center", fontsize=4.4, color=st.INK)
    return ax


# ---------------------------------------------------------------- e: rejection per state, with names
def panel_e(sh, C, x, y, cw, rh, names=True):
    M = np.full((len(STATES), len(SIDES)), np.nan)
    N = np.zeros_like(M)
    for j, (k, side, t) in enumerate(SIDES):
        col = f"retained__{k}__{side}"
        d = C[C[col].notna()]
        for i, s_ in enumerate(STATES):
            q = d[d.state == s_]
            N[i, j] = len(q)
            if len(q):
                M[i, j] = 1 - q[col].astype(bool).mean()
    ax = sh.ax(x, y, len(SIDES) * cw, len(STATES) * rh)
    cmap = plt.get_cmap("Reds").copy(); cmap.set_bad(BG)
    im = ax.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks([]); ax.set_yticks([])
    for i, s_ in enumerate(STATES):
        ax.add_patch(Rectangle((-0.5 - 0.40, i - 0.5), 0.34, 1, facecolor=SCOL[s_], lw=0, clip_on=False))
        if names:
            ax.text(-0.5 - 0.56, i, SHORT[s_], ha="right", va="center", fontsize=4.8, color=st.INK,
                    clip_on=False)
        for j in range(len(SIDES)):
            if N[i, j] == 0:
                continue        # grey, from set_bad: no cell of that state on that side. A rejected
                                # fraction of exactly 0 gets no mark either: white is 0 on this scale,
                                # and the four entries that reach it hold 1, 1, 2 and 33 cells
            if N[i, j] < 30:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="none", edgecolor=st.RULE,
                                       lw=0.35, linestyle=(0, (1.2, 1.0))))
    for j, (k, side, t) in enumerate(SIDES):
        ax.text(j, len(STATES) - 0.5 + 0.26, "s" if side == "source" else "t", ha="center", va="top",
                fontsize=4.4, color=st.INK, clip_on=False)
        if side == "source":
            ax.text(j + 0.5, len(STATES) - 0.5 + 1.00, PSHORT[k], ha="center", va="top", fontsize=4.4,
                    color=st.INK, clip_on=False, rotation=90)
    for s2 in ax.spines.values():
        s2.set_linewidth(st.LW_AXIS); s2.set_color(st.RULE)
    T = pd.DataFrame(M, index=STATES, columns=[f"{k}|{s}" for k, s, _ in SIDES])
    return im, T, pd.DataFrame(N, index=STATES, columns=T.columns)


# ---------------------------------------------------------------- f: four-component mass, every state
def panel_f(sh, C, flows, x, y, cw, rh):
    """For every source state of every pair: retained -> retained inside the same state, retained ->
    retained to other states, mass whose partner is rejected, and nominal mass that never moved. The four
    sum to the state's nominal mass on that side, which the verification in 28_ showed is a partition."""
    rows = []
    for k, _, ts, _ in PAIRS:
        M = F.state_flow(flows, k)
        col = f"retained__{k}__source"
        d = C[C[col].notna()]
        n = len(d)
        for s_ in STATES:
            q = d[d.state == s_]
            if not len(q):
                rows.append({"pair": k, "time": ts, "state": s_, "cells": 0})
                continue
            within = float(M.loc[s_, s_])
            tot = float(M.loc[s_].sum())
            allm = q[f"mass_all__{k}__source"].sum()
            act = q[f"mass_active__{k}__source"].sum()
            rows.append({"pair": k, "time": ts, "state": s_, "cells": len(q), "nominal": len(q) / n,
                         "within_state": within, "to_other_states": tot - within,
                         "partner_rejected": allm - act, "untransported": len(q) / n - allm})
    T = pd.DataFrame(rows)
    ax = sh.ax(x, y, len(PAIRS) * cw, len(STATES) * rh); blank(ax)
    ax.set_xlim(0, len(PAIRS)); ax.set_ylim(len(STATES), 0)
    comp = [("within_state", None), ("to_other_states", "#B9C7CF"), ("partner_rejected", tint(REJ, 0.45)),
            ("untransported", BG)]
    for j, (k, _, _, _) in enumerate(PAIRS):
        for i, s_ in enumerate(STATES):
            r = T[(T.pair == k) & (T.state == s_)].iloc[0]
            if r.cells == 0:
                ax.add_patch(Rectangle((j + 0.06, i + 0.18), 0.88, 0.64, facecolor=BG, lw=0))
                continue
            left = 0.0
            for name, c_ in comp:
                v = r[name] / r.nominal
                if v > 1e-6:
                    ax.add_patch(Rectangle((j + 0.06 + 0.88 * left, i + 0.18), 0.88 * v, 0.64,
                                           facecolor=SCOL[s_] if c_ is None else c_, lw=0))
                left += v
        ax.text(j + 0.5, len(STATES) + 0.30, PSHORT[k], ha="center", va="top", fontsize=4.4, color=st.INK)
    for i in range(len(STATES) + 1):
        ax.plot([0, len(PAIRS)], [i, i], color="white", lw=0.6, zorder=3)
    return T


# ---------------------------------------------------------------- g: all seven state matrices
def panel_g(sh, fits, flows, x, y, cw, gap):
    im = None
    for i, (k, _, _, _) in enumerate(PAIRS):
        M = F.state_flow(flows, k)
        R = M.div(M.sum(1).replace(0, np.nan), axis=0)
        ax = sh.ax(x + i * (len(STATES) * cw + gap), y, len(STATES) * cw, len(STATES) * cw)
        cmap = plt.get_cmap("Blues").copy(); cmap.set_bad(BG)
        im = ax.imshow(np.ma.masked_invalid(R.to_numpy()), cmap=cmap, vmin=0, vmax=1, aspect="auto")
        ax.set_xticks([]); ax.set_yticks([])
        n = len(STATES)
        for j, s_ in enumerate(STATES):
            ax.add_patch(Rectangle((-0.5 - 0.40, j - 0.5), 0.36, 1, facecolor=SCOL[s_], lw=0, clip_on=False))
            ax.add_patch(Rectangle((j - 0.5, n - 0.5 + 0.04), 1, 0.36, facecolor=SCOL[s_], lw=0,
                                   clip_on=False))
        for s2 in ax.spines.values():
            s2.set_linewidth(st.LW_AXIS); s2.set_color(st.RULE)
        am = fits[k]["active_mass"]
        ax.set_title(f"{PSHORT[k]}\nmass {am:.3f}", fontsize=4.6, color=st.INK, pad=2.2, linespacing=1.2)
        if am < 0.10:
            ax.add_patch(Rectangle((-0.5, -0.5), n, n, facecolor="none", edgecolor=REJ, lw=0.8, zorder=5))
    return im


# ---------------------------------------------------------------- h: the focal population, zoomed
def zoom_box(g, q=ZOOM_Q, pad=0.06):
    x0, x1 = g.umap1.quantile([q, 1 - q])
    y0, y1 = g.umap2.quantile([q, 1 - q])
    dx, dy = (x1 - x0) * pad, (y1 - y0) * pad
    return (x0 - dx, x1 + dx, y0 - dy, y1 + dy)


def panel_h(sh, C, g, zb, x, y, s, gap):
    inzoom = C[(C.umap1.between(zb[0], zb[1])) & (C.umap2.between(zb[2], zb[3]))]
    for i, (lab, col) in enumerate((("all cells here", None),
                                    (f"target of {PSHORT[BACK[0]]}", f"retained__{BACK[0]}__{BACK[1]}"),
                                    (f"source of {PSHORT[FWD[0]]}", f"retained__{FWD[0]}__{FWD[1]}"))):
        ax = sh.ax(x + i * (s + gap), y, s, s); blank(ax)
        ax.scatter(inzoom.umap1, inzoom.umap2, s=0.5, c=BG, linewidths=0, rasterized=True)
        if col is None:
            ax.scatter(g.umap1, g.umap2, s=0.5, c=SCOL[FOCAL_STATE], linewidths=0, rasterized=True)
            sub = f"{len(g):,} focal"
        else:
            v = g[col].astype(bool).to_numpy()
            o = np.argsort(v)                       # rejected drawn last
            ax.scatter(g.umap1.to_numpy()[o], g.umap2.to_numpy()[o], s=0.5,
                       c=np.where(v, RET, REJ)[o], linewidths=0, rasterized=True)
            sub = f"{(~v).sum():,} rej \u00b7 {100 * (~v).mean():.0f}%"
        ax.set_xlim(zb[0], zb[1]); ax.set_ylim(zb[2], zb[3])
        ax.set_title(f"{lab}\n{sub}", fontsize=st.FS_SUB, color=st.INK, pad=1.6, linespacing=1.25)
    return inzoom


# ---------------------------------------------------------------- i: the focal transport, named
def panel_i(sh, x, y, w, h):
    T = pd.read_csv(ASSESS / "focal_transport.tsv", sep="\t", index_col=0).reindex(STATES)
    keep = T[(T.incoming_from_8wk > 0) | (T.outgoing_to_16wk > 0)].index.tolist()
    xmax = max(T.incoming_from_8wk.max(), T.outgoing_to_16wk.max()) * 1.45
    for i, (col, sh_, lab, tot) in enumerate((
            ("incoming_from_8wk", "incoming_share", f"in, from {TLAB['w08']}", T.incoming_from_8wk.sum()),
            ("outgoing_to_16wk", "outgoing_share", f"out, to {TLAB['w16']}", T.outgoing_to_16wk.sum()))):
        ax = sh.ax(x + i * (w + 0.12), y, w, h)
        yy = np.arange(len(keep))[::-1]
        ax.barh(yy, T.loc[keep, col], color=[SCOL[s_] for s_ in keep], height=0.70, lw=0)
        ax.set_xlim(0, xmax)
        for j, s_ in enumerate(keep):
            if T.loc[s_, col] > 0:
                ax.text(T.loc[s_, col] + xmax * 0.02, yy[j], f"{100 * T.loc[s_, sh_]:.0f}%", va="center",
                        fontsize=4.6, color=st.INK)
        ax.set_yticks(yy)
        ax.set_yticklabels([SHORT[s_] for s_ in keep] if i == 0 else [""] * len(keep), fontsize=4.6)
        ax.tick_params(axis="y", length=0, pad=1)
        ax.tick_params(axis="x", labelsize=4.4, length=1.4, color=st.RULE, labelcolor=st.INK)
        for s2 in ("top", "right", "left"):
            ax.spines[s2].set_visible(False)
        ax.spines["bottom"].set_linewidth(st.LW_AXIS); ax.spines["bottom"].set_color(st.RULE)
        ax.set_xlabel("retained \u2192 retained mass", fontsize=4.6, labelpad=1)
        ax.set_title(f"{lab} \u00b7 total {tot:.3f}", fontsize=st.FS_SUB, color=st.INK, pad=2.0)
    return T


# ---------------------------------------------------------------- j: markers on the same region
def panel_j(sh, inzoom, g, zb, x, y, s, gap):
    rows = []
    for i, gn in enumerate(MARKERS):
        ax = sh.ax(x + i * (s + gap), y, s, s); blank(ax)
        v = g["expr__" + gn].to_numpy()
        lo, hi = np.percentile(v, [1, 99])
        ax.scatter(inzoom.umap1, inzoom.umap2, s=0.4, c=BG, linewidths=0, rasterized=True)
        o = np.argsort(v)
        ax.scatter(g.umap1.to_numpy()[o], g.umap2.to_numpy()[o], s=0.5, c=np.clip(v[o], lo, hi),
                   cmap="magma_r", linewidths=0, rasterized=True)
        ax.set_xlim(zb[0], zb[1]); ax.set_ylim(zb[2], zb[3])
        ax.set_title(gn, fontsize=st.FS_SUB, color=st.INK, pad=1.4)
        ax.text(0.5, -0.05, f"{lo:.1f}\u2013{hi:.1f}", transform=ax.transAxes, ha="center", va="top",
                fontsize=4.2, color=st.INK)
        rows.append({"gene": gn, "p1": lo, "p99": hi})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- l: programmes, retained vs rejected
def panel_l(sh, g, x, y, w, h, show_or=True):
    """The distributions the contrast is made of, with the significance of the adjusted test above each
    pair and the effect size below it.

    Stars use the usual convention on the **depth-adjusted** p from
    `rejected ~ programme + log10 counts + log10 genes + mito`: *** < 0.001, ** < 0.01, * < 0.05, ns above.
    At n = 11,062 a star is cheap - Proliferation earns *** on a depth-matched AUROC of 0.45 - so the
    matched AUROC is printed under every programme and the panel is read as the pair, never the stars
    alone."""
    D = pd.read_csv(ASSESS / "focal_adjusted_effects.tsv", sep="\t").set_index("term")
    M = pd.read_csv(ASSESS / "focal_depth_matched.tsv", sep="\t").set_index("term")
    shown = ["PRAD", "AD", "NE", "Neuroendocrine"]
    rej = (~g[f"retained__{FWD[0]}__{FWD[1]}"].astype(bool)).to_numpy()
    ax = sh.ax(x, y, w, h)
    lo, hi = np.inf, -np.inf
    for i, name in enumerate(shown):
        v = g[G.PROG[name]].to_numpy()
        lo, hi = min(lo, v.min()), max(hi, v.max())
        for m, c_, off in ((~rej, RET, -0.18), (rej, REJ, 0.18)):
            parts = ax.violinplot([v[m]], positions=[i + off], widths=0.32, showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(c_); b.set_alpha(0.85); b.set_linewidth(0)
            ax.plot([i + off - 0.09, i + off + 0.09], [np.median(v[m])] * 2, color="white", lw=0.8,
                    zorder=3)
    span = hi - lo
    ax.set_ylim(lo - 0.04 * span, hi + 0.20 * span)
    for i, name in enumerate(shown):
        pv = D.loc[name, "p_adj"]
        star = "***" if pv < 1e-3 else "**" if pv < 1e-2 else "*" if pv < 0.05 else "ns"
        yb = hi + 0.07 * span
        ax.plot([i - 0.18, i - 0.18, i + 0.18, i + 0.18], [yb, yb + 0.02 * span, yb + 0.02 * span, yb],
                color=st.RULE, lw=st.LW_AXIS, clip_on=False)
        ax.text(i, yb + 0.035 * span, star, ha="center", va="bottom",
                fontsize=st.FS_SUB if star != "ns" else st.FS_MIN,
                color=st.INK if star != "ns" else st.RULE)
    ax.set_xticks(range(len(shown)))
    ax.set_xticklabels([f"{n}\n{M.loc[n, 'auroc_matched']:.2f}" for n in shown], fontsize=st.FS_MIN,
                       linespacing=1.3)
    ax.tick_params(axis="x", length=0, pad=1)
    ax.tick_params(axis="y", labelsize=st.FS_MIN, length=1.4, color=st.RULE, labelcolor=st.INK)
    ax.set_ylabel("programme score", fontsize=st.FS_AXLAB, labelpad=1)
    for s2 in ("top", "right"):
        ax.spines[s2].set_visible(False)
    for s2 in ("left", "bottom"):
        ax.spines[s2].set_linewidth(st.LW_AXIS); ax.spines[s2].set_color(st.RULE)
    T = D.loc[shown].join(M[["auroc_all", "auroc_matched"]])
    T["stars_on_p_adj"] = ["***" if q < 1e-3 else "**" if q < 1e-2 else "*" if q < 0.05 else "ns"
                           for q in T.p_adj]
    return T


# ---------------------------------------------------------------- the same panels, laid out for slides
SLIDE_W, SLIDE_H = 12.14, 6.24          # the deck's own content box, so a sheet fills a slide exactly


def enlarge(sh, scale=1.95, floor=10.0):
    """Slide type. The sheet is placed on the slide at its own size, so the figure's 4-6 pt labels are not
    magnified by anything and have to grow absolutely. Every piece of text on the sheet is scaled and
    floored; nothing is dropped, because a label too small to read on a slide is still the label."""
    for t in sh.fig.texts:
        if t.get_text():
            t.set_fontsize(max(floor, t.get_fontsize() * scale))
    for ax in sh.fig.axes:
        items = list(ax.texts) + [ax.title, ax.xaxis.label, ax.yaxis.label]
        items += list(ax.get_xticklabels()) + list(ax.get_yticklabels())
        leg = ax.get_legend()
        if leg is not None:
            items += list(leg.get_texts())
        for t in items:
            if t.get_text():
                t.set_fontsize(max(floor, t.get_fontsize() * scale))


def slides(out, C, flows, fits, links, box, S, g, zb):
    """One sheet per slide, each laid out for the slide's shape. The panels are the figure's own functions
    called at slide sizes - nothing is cropped out of the printed page, which is why the type stays at its
    own size instead of being magnified with the image."""
    made = []

    def ttl(*_a, **_k):
        """Slides carry no caption above a panel: the letter and the panel itself, nothing else. Shadowing
        the module's ttl here switches every caption in this function off in one place, so the layout keeps
        the room it reserved for them as air between the rows."""
        return None

    def sheet():
        sh = st.Sheet(SLIDE_W, SLIDE_H)
        return sh, [SLIDE_H - 0.12]

    def row(cur, title_h, content_h, gap=0.14):
        t = cur[0] - title_h
        y = t - content_h
        cur[0] = y - gap
        return t, y

    # ---- 1: a, b, c
    sh, cur = sheet()
    t, y = row(cur, 0.20, 2.16)
    F.panel_a(sh, C, 0.10, y - 0.10, 5.30, 2.26)
    sh.panel("a", 0.02, t); ttl(sh, 0.18, t, "study design (schematic)")
    F.panel_b1(sh, C, box, 5.72, y, 2.16, 2.16)
    sh.panel("b", 5.58, t); ttl(sh, 5.74, t, "joint UMAP, all 51,726 cells")
    kb = sh.ax(8.12, y + 0.18, 3.90, 1.90); blank(kb); kb.set_xlim(0, 1); kb.set_ylim(0, 1)
    for i, s_ in enumerate(STATES):
        kb.scatter([0.02], [0.95 - i * 0.092], s=14, c=SCOL[s_], linewidths=0)
        kb.text(0.06, 0.95 - i * 0.092, SLAB[s_], va="center", fontsize=st.FS_LEGEND, color=st.INK)
    for i, (c_, t_) in enumerate(((RET, "retained"), (REJ, "rejected"), (BG, "no cell / no mass"))):
        kb.scatter([0.02], [0.17 - i * 0.075], s=14, c=c_, linewidths=0)
        kb.text(0.06, 0.17 - i * 0.075, t_, va="center", fontsize=st.FS_LEGEND, color=st.INK)
    t, y = row(cur, 0.18, 0.74 + 0.18)
    F.panel_b2(sh, C, box, 0.40, y, 0.74, 0.44)
    ttl(sh, 0.18, t, "one collection at a time; cells of other times in light grey")
    cs = 0.70
    t, y = row(cur, 0.20, 2 * cs + 0.26 + 0.26)
    _plab, _tlab = F.PLAB, F.TLAB
    F.PLAB = {k: PSHORT[k] for k in PSHORT}
    F.TLAB = {"w00": "pre", "w02": "2", "w04": "4", "w08": "8", "w12": "12", "w16": "16",
              "w20R": "20R", "w22R": "22R"}
    F.panel_c(sh, C, box, 0.60, y + cs + 0.26, cs, 0.26)
    F.PLAB, F.TLAB = _plab, _tlab
    sh.panel("c", 0.02, t)
    ttl(sh, 0.18, t, "retained and rejected, all seven pairs \u00d7 both sides \u00b7 a middle collection "
                     "carries two independent gates, never merged")
    print(f"  slide1 spare {cur[0]:.2f} in"); assert cur[0] > -0.02, cur[0]
    made.append(("slide1_abc", sh))

    # ---- 2: d, e
    sh, cur = sheet()
    t, y = row(cur, 0.20, 2.30 + 0.34 + 0.40)
    F.panel_bars(sh, C, flows, S, 0.80, y + 0.74, 10.90, 2.30)
    key_d(sh, 0.80, y + 0.08, 10.90, 0.42, short=True)
    sh.panel("d", 0.02, t)
    ttl(sh, 0.80, t, "composition of every fitted side \u00b7 the ribbon is never rescaled per pair")
    eh = 0.165
    t, y = row(cur, 0.20, len(STATES) * eh + 0.80)
    im_e, Te, Tn = panel_e(sh, C, 2.70, y + 0.80, 0.300, eh)
    sh.panel("e", 0.02, t)
    ttl(sh, 0.18, t, "rejected fraction per state and side")
    cax = sh.ax(7.20, y + 0.90, 0.07, len(STATES) * eh - 0.20)
    cb = plt.colorbar(im_e, cax=cax); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=st.FS_MIN, length=1.6, color=st.RULE, labelcolor=st.INK)
    cb.set_label("rejected", fontsize=st.FS_MIN, labelpad=2, color=st.INK)
    print(f"  slide2 spare {cur[0]:.2f} in"); assert cur[0] > -0.02, cur[0]
    made.append(("slide2_de", sh))

    # ---- 3: f, g
    sh, cur = sheet()
    fh = 0.300
    t, y = row(cur, 0.20, len(STATES) * fh + 0.46)
    fy = y + 0.46
    axn = sh.ax(0.10, fy, 2.10, len(STATES) * fh); blank(axn)
    axn.set_xlim(0, 1); axn.set_ylim(len(STATES), 0)
    for i, s_ in enumerate(STATES):
        axn.add_patch(Rectangle((0.86, i + 0.22), 0.09, 0.56, facecolor=SCOL[s_], lw=0))
        axn.text(0.82, i + 0.5, SHORT[s_], ha="right", va="center", fontsize=st.FS_LEGEND, color=st.INK)
    Tf = panel_f(sh, C, flows, 2.26, fy, 1.10, fh)
    sh.panel("f", 0.02, t)
    ttl(sh, 0.18, t, "where each source state's nominal mass goes")
    kf = sh.ax(10.10, fy + 0.20, 2.00, len(STATES) * fh - 0.30); blank(kf)
    kf.set_xlim(0, 1); kf.set_ylim(0, 1)
    for i, (c_, t_) in enumerate(((SCOL["AR-low PRAD"], "retained \u2192 retained, same state"),
                                  ("#B9C7CF", "retained \u2192 retained, other states"),
                                  (tint(REJ, 0.45), "partner rejected"), (BG, "never transported"))):
        kf.add_patch(Rectangle((0.0, 0.80 - i * 0.17), 0.07, 0.10, facecolor=c_, lw=0))
        kf.text(0.10, 0.85 - i * 0.17, t_, va="center", fontsize=st.FS_LEGEND, color=st.INK)
    kf.text(0.0, 0.08, "each bar is that state's own nominal mass", fontsize=st.FS_MIN, color=st.INK)
    gc = 0.200
    t, y = row(cur, 0.20, len(STATES) * gc + 0.46)
    im_g = panel_g(sh, fits, flows, 0.42, y, gc, 0.36)
    sh.panel("g", 0.02, t)
    ttl(sh, 0.18, t, "state \u2192 state mass, row-normalised \u00b7 red frame: total under 0.10")
    ca = sh.ax(11.30, y + 0.10, 0.07, len(STATES) * gc - 0.20)
    cbg = plt.colorbar(im_g, cax=ca); cbg.outline.set_visible(False)
    cbg.ax.tick_params(labelsize=st.FS_MIN, length=1.6, color=st.RULE, labelcolor=st.INK)
    cbg.set_label("share of row", fontsize=st.FS_MIN, labelpad=2, color=st.INK)
    print(f"  slide3 spare {cur[0]:.2f} in"); assert cur[0] > -0.02, cur[0]
    made.append(("slide3_fg", sh))

    # ---- 4: h, i, j
    sh, cur = sheet()
    fs = 1.86
    t, y = row(cur, 0.22, fs + 0.44)
    panel_h(sh, C, g, zb, 0.34, y, fs, 0.20)
    sh.panel("h", 0.02, t)
    ttl(sh, 0.18, t, f"{SLAB[FOCAL_STATE]} at {TLAB[FOCAL_TIME]}, {len(g):,} cells, in the focal region of "
                     f"the same UMAP \u00b7 its two fits, never merged")
    cnt = G.panel_cross(sh, g, 6.10, y - 0.06, 2.46, fs + 0.46)
    Ti = panel_i(sh, 9.70, y + 0.26, 1.08, fs - 0.42)
    sh.panel("i", 8.74, t); ttl(sh, 8.90, t, "its own transport: mass and conditional share", fs=st.FS_SUB)
    ms = 1.62
    t, y = row(cur, 0.20, ms + 0.46)
    panel_j(sh, C[(C.umap1.between(zb[0], zb[1])) & (C.umap2.between(zb[2], zb[3]))], g, zb,
            0.52, y + 0.26, ms, 0.26)
    sh.panel("j", 0.02, t)
    ttl(sh, 0.18, t, "the same cells and the same region, AR axis then NE")
    print(f"  slide4 spare {cur[0]:.2f} in"); assert cur[0] > -0.02, cur[0]
    made.append(("slide4_hij", sh))

    # ---- 5: k, l
    sh, cur = sheet()
    kh = 5.00
    t, y = row(cur, 0.22, kh + 0.60)
    Dv, im_k, vstyle, vorder = G.panel_volcano(sh, 0.80, y + 0.40, 5.00, kh)
    sh.fig.axes[-1].set_title("")
    sh.panel("k", 0.02, t)
    ttl(sh, 0.18, t, "rejected vs retained, one cluster")
    kv = sh.ax(1.10, y + kh - 0.70, 1.80, 0.80); blank(kv); kv.set_xlim(0, 1); kv.set_ylim(0, 1)
    for i, kind in enumerate(vorder):
        kv.scatter([0.05], [0.86 - i * 0.26], s=16, c=vstyle[kind][0], linewidths=0)
        kv.text(0.13, 0.86 - i * 0.26, kind, va="center", fontsize=st.FS_LEGEND, color=st.INK)
    panel_l(sh, g, 7.00, y + 0.40, 4.00, kh)
    sh.fig.axes[-1].set_title("")
    sh.panel("l", 6.30, t); ttl(sh, 6.46, t, "programme scores of the same cells")
    print(f"  slide5 spare {cur[0]:.2f} in"); assert cur[0] > -0.02, cur[0]
    made.append(("slide5_kl", sh))

    sdir = out / "slides"; sdir.mkdir(parents=True, exist_ok=True)
    for name, sheet_ in made:
        enlarge(sheet_)
        sheet_.save(sdir, name, dpi=300)
    print("wrote", sdir)


# ---------------------------------------------------------------- the page
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    ap.add_argument("--what", default="main", choices=["main", "supp", "slides"])
    a = ap.parse_args()
    out = RES / "figures" / "ltl331" / a.version
    out.mkdir(parents=True, exist_ok=True)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)

    C, flows, fits, links, gsea, deg_i, cj = F.load()
    C = G.add_columns(C)
    assert len(C) == 51726
    box = F.umap_bounds(C)
    st.apply()
    g = G.focal(C)
    zb = zoom_box(g)
    S = F.side_table(C)
    if a.what == "supp":
        G.supplement(out, sd, C, flows, fits, box, S, g)
        return
    if a.what == "slides":
        slides(out, C, flows, fits, links, box, S, g, zb)
        return

    W, H = 7.09, 9.72
    sh = st.Sheet(W, H)

    def ttl(*_a, **_k):
        """The page carries no caption above a panel either: the letter and the panel, nothing else. What
        those lines used to say - the ribbon is never rescaled, a middle collection carries two gates that
        are never merged, the red frame is a total under 0.10, dotted is under 30 cells - is in the figure
        caption in CELL_AUDIT, where a reader looks for it."""
        return None

    cur = H - 0.10
    GAP = 0.035
    bands = []                      # (top, bottom) of each row, so the slide cutter need not measure

    def row(title_h, content_h):
        nonlocal cur
        t = cur - title_h
        y = t - content_h
        bands.append((cur, y))
        cur = y - GAP
        return t, y

    # ================= Level I: the global landscape
    t, y = row(0.14, 1.07)
    F.panel_a(sh, C, 0.10, y - 0.06, 3.30, 1.13)
    sh.panel("a", 0.02, t); ttl(sh, 0.15, t, "study design (schematic)")
    F.panel_b1(sh, C, box, 3.64, y, 1.07, 1.07)
    sh.panel("b", 3.54, t); ttl(sh, 3.66, t, "joint UMAP, all 51,726 cells")
    kb = sh.ax(4.81, y + 0.02, 2.23, 1.03); blank(kb); kb.set_xlim(0, 1); kb.set_ylim(0, 1)
    for i, s_ in enumerate(STATES):
        kb.scatter([0.02], [0.96 - i * 0.092], s=9, c=SCOL[s_], linewidths=0)
        kb.text(0.06, 0.96 - i * 0.092, SLAB[s_], va="center", fontsize=st.FS_MIN, color=st.INK)
    for i, (c_, t_) in enumerate(((RET, "retained"), (REJ, "rejected"), (BG, "no cell / no mass"))):
        kb.scatter([0.02], [0.18 - i * 0.068], s=9, c=c_, linewidths=0)
        kb.text(0.06, 0.18 - i * 0.068, t_, va="center", fontsize=st.FS_MIN, color=st.INK)

    t, y = row(0.12, 0.40 + 0.12)
    F.panel_b2(sh, C, box, 0.22, y, 0.40, 0.20)
    ttl(sh, 0.10, t, "one collection at a time; cells of other times in light grey", fs=st.FS_SUB)

    cs = 0.312
    t, y = row(0.14, 2 * cs + 0.17 + 0.24)
    # 23_'s panel_c titles its columns with the long pair names and its facets with the long time names,
    # both of which collide at this pitch. Short names for this call only; 23_ is left as it is.
    _plab, _tlab = F.PLAB, F.TLAB
    F.PLAB = {k: PSHORT[k] for k in PSHORT}
    F.TLAB = {"w00": "pre", "w02": "2", "w04": "4", "w08": "8", "w12": "12", "w16": "16",
              "w20R": "20R", "w22R": "22R"}
    Rt = F.panel_c(sh, C, box, 0.32, y + cs + 0.17, cs, 0.17)
    F.PLAB, F.TLAB = _plab, _tlab
    Rt.to_csv(sd / "c_rejected_per_pair_side.tsv", sep="\t", index=False)
    sh.panel("c", 0.02, t)
    ttl(sh, 0.18, t, "retained and rejected, every pair \u00d7 side")

    # ================= Level II: state-specific correspondence
    t, y = row(0.14, 0.58 + 0.24 + 0.10 + 0.22)     # 0.22 at the foot for d's two-line key
    F.panel_bars(sh, C, flows, S, 0.52, y + 0.46, 6.30, 0.58)
    key_d(sh, 0.52, y, 6.30, 0.20)
    S.to_csv(sd / "d_side_composition.tsv", sep="\t", index=False)
    sh.panel("d", 0.02, t)
    ttl(sh, 0.80, t, "composition of every fitted side; the ribbon is never rescaled")

    eh = 0.058
    t, y = row(0.17, len(STATES) * eh + 0.42)      # 0.42 below for the s/t row and the
    ey = y + 0.42                                  # rotated pair labels
    im_e, Te, Tn = panel_e(sh, C, 1.26, ey, 0.082, eh)
    Te.to_csv(sd / "e_rejection_state_by_side.tsv", sep="\t")
    Tn.to_csv(sd / "e_cells_state_by_side.tsv", sep="\t")
    sh.panel("e", 0.02, t)
    ttl(sh, 0.15, t, "rejected fraction per state and side", fs=st.FS_SUB)
    cax = sh.ax(2.52, ey + 0.04, 0.026, len(STATES) * eh - 0.08)
    cb = plt.colorbar(im_e, cax=cax); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=4.2, length=1.2, color=st.RULE, labelcolor=st.INK)
    cb.set_label("rejected", fontsize=4.2, labelpad=1, color=st.INK)
    Tf = panel_f(sh, C, flows, 3.00, ey, 0.40, eh)
    Tf.to_csv(sd / "f_mass_four_components.tsv", sep="\t", index=False)
    sh.panel("f", 2.78, t)
    ttl(sh, 3.00, t, "where each source state's nominal mass goes, all seven pairs", fs=st.FS_SUB)
    kf = sh.ax(5.94, ey + 0.02, 1.10, len(STATES) * eh); blank(kf); kf.set_xlim(0, 1); kf.set_ylim(0, 1)
    for i, (c_, t_) in enumerate(((SCOL["AR-low PRAD"], "retained \u2192 retained, same state"),
                                  ("#B9C7CF", "retained \u2192 retained, other states"),
                                  (tint(REJ, 0.45), "partner rejected"),
                                  (BG, "never transported"))):
        kf.add_patch(Rectangle((0.0, 0.80 - i * 0.22), 0.11, 0.13, facecolor=c_, lw=0))
        kf.text(0.15, 0.865 - i * 0.22, t_, va="center", fontsize=4.4, color=st.INK)
    kf.text(0.0, 0.03, "each bar is that state's own nominal mass", fontsize=4.2, color=st.INK)

    gc = 0.055
    t, y = row(0.14, len(STATES) * gc + 0.26)
    im_g = panel_g(sh, fits, flows, 0.46, y, gc, 0.21)
    sh.panel("g", 0.02, t)
    ttl(sh, 0.15, t, "state \u2192 state retained \u2192 retained mass, row-normalised, with each pair's total "
                     "beside it \u00b7 red frame: total under 0.10 \u00b7 absolute matrices in the supplement")
    ca = sh.ax(6.10, y + 0.02, 0.026, len(STATES) * gc - 0.04)
    cbg = plt.colorbar(im_g, cax=ca); cbg.outline.set_visible(False)
    cbg.ax.tick_params(labelsize=4.2, length=1.2, color=st.RULE, labelcolor=st.INK)
    cbg.set_label("share of row", fontsize=4.2, labelpad=1, color=st.INK)

    # ================= Level III: the focal population
    fs = 0.54
    t, y = row(0.15, fs + 0.24)
    inzoom = panel_h(sh, C, g, zb, 0.32, y, fs, 0.07)
    sh.panel("h", 0.02, t)
    ttl(sh, 0.18, t, f"{SLAB[FOCAL_STATE]} at {TLAB[FOCAL_TIME]}, {len(g):,} cells \u00b7 its two fits")
    cnt = G.panel_cross(sh, g, 2.12, y - 0.04, 1.54, fs + 0.22)
    Ti = panel_i(sh, 4.86, y + 0.02, 0.98, fs - 0.02)
    Ti.to_csv(sd / "i_focal_transport.tsv", sep="\t")
    sh.panel("i", 3.78, t)
    ttl(sh, 3.90, t, "its own transport: mass and conditional share", fs=st.FS_SUB)
    pd.DataFrame({"cells": cnt}).to_csv(sd / "h_two_gates_crossed.tsv", sep="\t")

    ms = 0.335
    t, y = row(0.13, ms + 0.22)
    Tj = panel_j(sh, inzoom, g, zb, 0.36, y + 0.10, ms, 0.05)
    Tj.to_csv(sd / "j_marker_ranges.tsv", sep="\t", index=False)
    sh.panel("j", 0.02, t)
    ttl(sh, 0.18, t, "the same cells, AR axis then NE")

    kh = 0.86
    t, y = row(0.15, kh + 0.46)
    Dv, im_k, vstyle, vorder = G.panel_volcano(sh, 0.62, y + 0.20, 1.64, kh)
    sh.fig.axes[-1].set_title(f"cluster {FOCAL_CLUSTER}, {TLAB[FOCAL_TIME]}, source of {PSHORT[FWD[0]]} "
                              f"\u00b7 8,466 vs 1,316 cells", fontsize=st.FS_SUB, color=st.INK, pad=2.0)
    Dv.to_csv(sd / "k_de_volcano.tsv.gz", sep="\t", index=False)
    sh.panel("k", 0.02, t)
    kv = sh.ax(0.70, y + kh - 0.22, 0.52, 0.26); blank(kv); kv.set_xlim(0, 1); kv.set_ylim(0, 1)
    for i, kind in enumerate(vorder):
        kv.scatter([0.06], [0.86 - i * 0.28], s=9, c=vstyle[kind][0], linewidths=0)
        kv.text(0.16, 0.86 - i * 0.28, kind, va="center", fontsize=4.2, color=st.INK)
    Tl = panel_l(sh, g, 3.00, y + 0.20, 1.60, kh)
    Tl.to_csv(sd / "l_programmes.tsv", sep="\t")
    sh.panel("l", 2.46, t)
    ttl(sh, 2.58, t, "programme scores of the same cells", fs=st.FS_SUB)
    assert cur > 0.02, f"the page overflows: the cursor ended at {cur:.3f} in"
    print(f"  layout: {cur:.3f} in left at the foot")

    sh.save(out, "Figure_ltl331_v3", dpi=400)
    json.dump({"version": a.version, "cells": int(len(C)), "zoom_box": [float(v) for v in zb],
               "page": [W, H],
               "rows": [{"name": nm, "top": round(t_, 4), "bottom": round(b_, 4)}
                        for nm, (t_, b_) in zip(["ab", "collections", "c", "d", "ef", "g", "hi", "j", "kl"],
                                                bands)],
               "focal": {"time": FOCAL_TIME, "state": FOCAL_STATE, "cells": int(len(g)),
                         "categories": {k: int(v) for k, v in cnt.items()}},
               "levels": {"I": ["a", "b", "c"], "II": ["d", "e", "f", "g"],
                          "III": ["h", "i", "j", "k", "l"]}},
              open(out / "figure_provenance.json", "w"), indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()

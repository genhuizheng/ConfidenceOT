"""Figure 5: ConfidenceOT on the embryonic pancreas time course, GSE132188.

    python 25_pancreas_figure.py --analysis <dir holding pancreas/> --ot <dir holding Pancreas_* units>
                                 --out <dir> --version V5

Built in the same visual language as Figure 3 (22_zebrafish_fig3_nbt.py) and Figure 4 (23_ltl331_figure.py):
one plain-language line above each panel, blocks allocated from the top so no two can collide, the composition
drawn as ONE alluvial across the whole time course, the state-to-state mass as row-normalised matrices with a red
frame where the active mass is small, real coupling links on the UMAP, feature panels that each carry their own
1st-99th percentile range, and a hallmark GSEA heat map.

Reads only the frozen rerun: fits from TACC job 1284916, tables from job 1285692. No OT is fitted, no
preprocessing reselected, no gate or calibration touched.

The data. GSE132188, Bastidas-Ponce et al., Development 2019 (PMID 31160421): pancreatic epithelium of
Ngn3-Venus fusion mice at E12.5, E13.5, E14.5 and E15.5, 10x, one sample per stage (GSM3852752-5), so there is
no biological replicate. **NVF+ endocrine progenitors were enriched by FACS**, so every composition here is of a
sorted population, not of the embryonic pancreas: a direction across stages is informative, an absolute
proportion or a loss / gain rate is not. Labels are the authors' own `clusters_fig6_broad_final`.

Compartments. The 16 author clusters are kept everywhere except the state-to-state matrices, where 16 x 16 would
be unreadable. There they are grouped by the authors' own naming: the "Prlf." prefix marks the proliferating form
of the same compartment, Ngn3 low / high EP and Fev+ are the endocrine-progenitor step of their roadmap, and
Alpha / Beta / Delta / Epsilon are its endocrine end. Nothing is renamed and no cluster is dropped.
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
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle, Ellipse, Polygon, Rectangle
from matplotlib.transforms import blended_transform_factory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "app_bio_20261201"))
import nbt_style as st  # noqa: E402

TIMES = ["E12.5", "E13.5", "E14.5", "E15.5"]
PAIRS = [("E12.5-E13.5", "Pancreas_E12.5_to_E13.5", "E12.5", "E13.5"),
         ("E13.5-E14.5", "Pancreas_E13.5_to_E14.5", "E13.5", "E14.5"),
         ("E14.5-E15.5", "Pancreas_E14.5_to_E15.5", "E14.5", "E15.5")]
PSHORT = {"E12.5-E13.5": "12.5\u219213.5", "E13.5-E14.5": "13.5\u219214.5",
          "E14.5-E15.5": "14.5\u219215.5"}

STATES = ["Multipotent",
          "Tip", "Prlf. Tip", "Prlf. Acinar", "Mat. Acinar",
          "Trunk", "Prlf. Trunk", "Prlf. Ductal", "Ductal",
          "Ngn3 low EP", "Ngn3 high EP", "Fev+",
          "Alpha", "Beta", "Delta", "Epsilon"]
# Palette grouped by the authors' own lineage families, so a reader can tell the groups apart at print size.
# The grouping is for the eye only: it does not redefine any lineage, and all 16 author clusters are kept.
#   multipotent      one violet          tip / acinar      orange (tip) and brown (acinar)
#   trunk / ductal   teal and blue       endocrine progenitor  pink to magenta
#   endocrine        four separated hues, each far from the families above
# One hue per lineage family, a luminance ladder inside it. Desaturated throughout, as nbt_style asks: the one
# saturated accent of this figure is kept for "rejected" and is never a cell state.
# Built to the character of Figure 4: one hue per lineage family, and inside a family a dark member paired with
# a light one, at the same middling saturation, on a page that is mostly white and light grey. All 16 author
# clusters are kept; the grouping is for the eye and redefines no lineage.
# Built from the project's own hues so Figure 5 sits beside Figure 3 and Figure 4 rather than next to them:
# one nbt_style.PAL anchor per lineage family, with the light companions those two figures already use, and a
# dark / light pair inside each family. PAL anchors: tcr #2C6E9B, peptide #B4702A, mhc #4E8A6B,
# mutation #7D3C98. The accent #C0392B is NOT given to any state: on this page red means rejected and nothing
# else. All 16 author clusters are kept; the grouping is for the eye and redefines no lineage.
SCOL = {"Multipotent": "#2D1B3D",                                   # Figure 4's near-black plum
        # tip and acinar: the peptide ochre
        "Tip": "#B4702A", "Prlf. Tip": "#E0C49A", "Mat. Acinar": "#7A4A1E", "Prlf. Acinar": "#C9A06A",
        # trunk and ductal: the tcr blue, with Figure 4's navy and Figure 3's pale steel
        "Trunk": "#1A3A5C", "Prlf. Trunk": "#6E9BBF", "Ductal": "#2C6E9B", "Prlf. Ductal": "#A7C4D9",
        # endocrine progenitors: the mhc green, with Figure 3's sage
        "Ngn3 low EP": "#8FB8A0", "Ngn3 high EP": "#4E8A6B", "Fev+": "#255C44",
        # the four endocrine fates: the mutation violet, with Figure 3's light violet
        "Alpha": "#7D3C98", "Beta": "#4A1F5C", "Delta": "#9E9AC8", "Epsilon": "#C9A8DC"}
FAMILY = {"multipotent": ["Multipotent"],
          "tip / acinar": ["Tip", "Prlf. Tip", "Mat. Acinar", "Prlf. Acinar"],
          "trunk / ductal": ["Trunk", "Prlf. Trunk", "Ductal", "Prlf. Ductal"],
          "endocrine progenitor": ["Ngn3 low EP", "Ngn3 high EP", "Fev+"],
          "endocrine": ["Alpha", "Beta", "Delta", "Epsilon"]}
COMP = {"Multipotent": "multipotent", "Tip": "tip", "Prlf. Tip": "tip",
        "Trunk": "trunk", "Prlf. Trunk": "trunk", "Ductal": "ductal", "Prlf. Ductal": "ductal",
        "Mat. Acinar": "acinar", "Prlf. Acinar": "acinar",
        "Ngn3 low EP": "Ngn3 EP", "Ngn3 high EP": "Ngn3 EP", "Fev+": "Ngn3 EP",
        "Alpha": "endocrine", "Beta": "endocrine", "Delta": "endocrine", "Epsilon": "endocrine"}
COMPS = ["multipotent", "tip", "trunk", "ductal", "acinar", "Ngn3 EP", "endocrine"]
CCOL = {"multipotent": SCOL["Multipotent"], "tip": SCOL["Tip"], "trunk": SCOL["Trunk"],
        "ductal": SCOL["Ductal"], "acinar": SCOL["Mat. Acinar"], "Ngn3 EP": SCOL["Ngn3 high EP"],
        "endocrine": SCOL["Beta"]}
TCOL = {"E12.5": "#1A3A5C", "E13.5": "#A7C4D9", "E14.5": "#B4702A", "E15.5": "#7A4A1E"}

RET, REJ, BG = st.RULE, "#C0392B", "#E6E8EA"
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
CMAP_REJ = LinearSegmentedColormap.from_list("rej", ["#FFFFFF", "#F2C4BF", "#C0392B"])
CMAP_MASS = LinearSegmentedColormap.from_list(
    "mass", ["#E8EEF4", "#9FB7CC", "#2C6E9B", "#12304A"])   # Figure 3's own mass ramp
ACTIVE_FLOOR = 0.10          # declared before drawing, as in Figure 4: a red frame marks a small active mass
GSEA_MIN_CELLS = 300         # declared before drawing: a GSEA column needs this many cells of that cluster on
                             # that side, otherwise the enrichment rests on too few cells to show

GENES_E = [("Sox9", "progenitor"), ("Ptf1a", "tip"), ("Cpa1", "acinar"), ("Krt19", "ductal"),
           ("Neurog3", "endocrine progenitor"), ("Fev", "transition"), ("Ins1", "beta"),
           ("Gcg", "alpha"), ("Sst", "delta"), ("Ghrl", "epsilon"), ("Mki67", "cycling")]


# ---------------------------------------------------------------- load
def load(a):
    AN, OT = a.analysis / "pancreas", a.ot
    hdr = pd.read_csv(AN / "cells.tsv.gz", sep="\t", nrows=0).columns
    keep = [c for c in hdr if not c.startswith(("expr__", "score__"))]
    keep += [f"expr__{g}" for g, _ in GENES_E if f"expr__{g}" in hdr]
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", usecols=keep, low_memory=False)
    C["state"] = C.cell_type.astype(str)
    assert set(C.state) <= set(STATES), sorted(set(C.state) - set(STATES))
    C["comp"] = C.state.map(COMP)
    flows = {k: pd.read_csv(OT / u / "flows_cell_type.tsv", sep="\t") for k, u, _, _ in PAIRS}
    fits = {k: json.loads((OT / u / "fit.json").read_text()) for k, u, _, _ in PAIRS}
    links = {k: pd.read_csv(AN / f"links_{k}.tsv.gz", sep="\t") for k, _, _, _ in PAIRS}
    gsea = pd.read_csv(AN / "gsea_hallmark.tsv.gz", sep="\t")
    cj = json.loads((AN / "cells.json").read_text())
    return C, flows, fits, links, gsea, cj


def gate_open(f):
    g = f["coordinates"]["gate_forward"]
    return bool(g["ref"] > g["dis"] and g["obs"] > g["dis"])


# ---------------------------------------------------------------- helpers
def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def umap_bounds(C, pad=0.03):
    x0, x1 = C.umap1.min(), C.umap1.max(); y0, y1 = C.umap2.min(), C.umap2.max()
    dx, dy = (x1 - x0) * pad, (y1 - y0) * pad
    return x0 - dx, x1 + dx, y0 - dy, y1 + dy


def umap(ax, C, box, colours, s=0.35, order=None, bg=None):
    blank(ax)
    colours = np.asarray(colours)
    if bg is not None and bg.any():
        ax.scatter(C.umap1[bg], C.umap2[bg], s=s, c=BG, linewidths=0, rasterized=True)
        C = C[~bg]; colours = colours[~bg]
    if order is not None:
        o = np.argsort(order[~bg] if bg is not None else order)
        C = C.iloc[o]; colours = colours[o]
    ax.scatter(C.umap1, C.umap2, s=s, c=colours, linewidths=0, rasterized=True)
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])


def ttl(sh, x, y, s, fs=None):
    sh.text(x, y, s, fontsize=fs or st.FS_TITLE, color=st.INK, va="bottom")


def tint(c, f=0.35):
    r, g, b = matplotlib.colors.to_rgb(c)
    return (1 - f + f * r, 1 - f + f * g, 1 - f + f * b)


# ---------------------------------------------------------------- a: design
def panel_a(sh, C, x, y, w, h):
    ax = sh.ax(x, y, w, h); blank(ax); ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    k = dict(color=st.INK, lw=st.LW_BOX, fill=False)

    ax.add_patch(Ellipse((11, 88), 17, 10, **k))                       # the pregnant dam
    ax.add_patch(Ellipse((8, 87), 5.2, 4.2, **k))
    for xx in (6.6, 9.4):
        ax.add_patch(Circle((xx, 87), 1.0, color=st.INK))
    ax.text(11, 80.0, "Ngn3-Venus fusion mouse\n(NVF) embryos", ha="center", va="top",
            fontsize=st.FS_CARTOON, color=st.INK, linespacing=1.2)
    ax.annotate("", xy=(33, 88), xytext=(21, 88),
                arrowprops=dict(arrowstyle="-|>", color=st.INK, lw=st.LW_ARROW,
                                mutation_scale=st.ARROW_MS))
    ax.text(27, 91.5, "dissect\npancreas", ha="center", va="bottom", fontsize=st.FS_CARTOON,
            color=st.INK, linespacing=1.2)

    ax.add_patch(Ellipse((40, 88), 11, 7, **k))                        # FACS gate
    ax.text(40, 88, "NVF+", ha="center", va="center", fontsize=st.FS_CARTOON_SM, color=st.INK)
    ax.text(40, 80.0, "FACS enrichment of\nendocrine progenitors", ha="center", va="top",
            fontsize=st.FS_CARTOON, color=st.INK, linespacing=1.2)
    ax.annotate("", xy=(58, 88), xytext=(47, 88),
                arrowprops=dict(arrowstyle="-|>", color=st.INK, lw=st.LW_ARROW,
                                mutation_scale=st.ARROW_MS))
    ax.add_patch(Rectangle((58, 83.0), 21, 10, **k))
    ax.text(68.5, 88, "10x scRNA-seq\none sample per stage", ha="center", va="center",
            fontsize=st.FS_CARTOON_SM, color=st.INK, linespacing=1.2)

    n = C.drop_duplicates("cell_id").time.astype(str).value_counts()
    xs = np.linspace(14, 84, len(TIMES))
    ax.plot([xs[0] - 5, xs[-1] + 4], [52, 52], color=st.INK, lw=st.LW_AXIS, solid_capstyle="butt")
    ax.annotate("", xy=(xs[-1] + 9, 52), xytext=(xs[-1] + 4, 52),
                arrowprops=dict(arrowstyle="-|>", color=st.INK, lw=st.LW_ARROW,
                                mutation_scale=st.ARROW_MS))
    for t, xx in zip(TIMES, xs):
        ax.plot([xx, xx], [52, 57], color=TCOL[t], lw=st.LW_AXIS, solid_capstyle="butt")
        ax.add_patch(Circle((xx, 58.8), 1.6, facecolor=TCOL[t], edgecolor="none"))
        ax.text(xx, 62.5, t, ha="center", va="bottom", fontsize=st.FS_CARTOON, color=TCOL[t])
        ax.text(xx, 48, f"{n[t]:,}", ha="center", va="top", fontsize=st.FS_CARTOON_SM, color=st.INK)
    ax.text(0.5, 48, "cells", ha="left", va="top", fontsize=st.FS_CARTOON_SM, color=st.INK)
    ax.text(xs[-1] + 10, 56, "embryonic\nday", ha="center", va="bottom", fontsize=st.FS_CARTOON,
            color=st.INK, linespacing=1.2)
    ax.text(50, 40, "one sample per stage: no biological replicate", ha="center", va="top",
            fontsize=st.FS_CARTOON, color=st.INK)

    ax.text(50, 31, "three adjacent-pair ConfidenceOT fits, all 36,351 cells", ha="center", va="top",
            fontsize=st.FS_CARTOON, color=st.INK)
    for i in range(len(TIMES) - 1):
        xa, xb = xs[i], xs[i + 1]
        yy = 20 - (i % 2) * 6
        ax.annotate("", xy=(xb - 0.8, yy), xytext=(xa + 0.8, yy),
                    arrowprops=dict(arrowstyle="-|>", color=st.RULE, lw=st.LW_ARROW,
                                    mutation_scale=st.ARROW_MS))
        ax.plot([xa, xa], [yy, 50], color=st.GUIDE, lw=st.LW_GUIDE, zorder=0)
        ax.plot([xb, xb], [yy, 50], color=st.GUIDE, lw=st.LW_GUIDE, zorder=0)
    ax.text(50, 2, "a middle stage is fitted twice: target of one pair, source of the next",
            ha="center", va="bottom", fontsize=st.FS_CARTOON, color=st.INK)


# ---------------------------------------------------------------- b
def panel_b2(sh, C, box, x, y, s, g):
    for i, t in enumerate(TIMES):
        ax = sh.ax(x + i * (s + g), y, s, s)
        m = (C.time.astype(str) == t).to_numpy()
        umap(ax, C, box, C.state.map(SCOL).to_numpy(), s=0.25, bg=~m)
        ax.set_title(f"{t}  n={m.sum():,}", fontsize=st.FS_SUB, color=TCOL[t], pad=1.4)


# ---------------------------------------------------------------- c
def panel_c(sh, C, box, x, y, s, g):
    rows = []
    for j, side in enumerate(("source", "target")):
        for i, (k, _, ts, tt) in enumerate(PAIRS):
            t = ts if side == "source" else tt
            v = C[f"retained__{k}__{side}"].to_numpy()
            m = ~pd.isna(v)
            ax = sh.ax(x + i * (s + g), y - j * (s + g + 0.15), s, s)
            cols = np.where(np.where(m, v, False).astype(bool), RET, REJ)
            umap(ax, C, box, cols, s=0.25, bg=~m)
            rej, tot = int((~v[m].astype(bool)).sum()), int(m.sum())
            ax.set_title(f"{t}  {100 * rej / tot:.0f}% rej", fontsize=st.FS_SUB, color=st.INK, pad=1.4)
            rows.append({"pair": k, "side": side, "time": t, "cells": tot, "rejected": rej,
                         "rejected_fraction": rej / tot})
        sh.text(x - 0.08, y - j * (s + g + 0.15) + s / 2, side, fontsize=st.FS_AXLAB, color=st.INK,
                rotation=90, ha="center", va="center")
    for i, (k, _, _, _) in enumerate(PAIRS):
        sh.text(x + i * (s + g) + s / 2, y + s + 0.19, PSHORT[k], fontsize=st.FS_SUB, color=st.INK,
                ha="center")
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- d: one alluvial across the course
def side_table(C):
    rows = []
    for k, _, ts, tt in PAIRS:
        for side, t in (("source", ts), ("target", tt)):
            col = f"retained__{k}__{side}"
            sub = C[C[col].notna()]
            for s_ in STATES:
                g = sub[sub.state == s_]
                rows.append({"pair": k, "side": side, "time": t, "state": s_, "cells": len(g),
                             "retained": int(g[col].astype(bool).sum()),
                             "rejected": int((~g[col].astype(bool)).sum()), "side_cells": len(sub)})
    T = pd.DataFrame(rows)
    T["share_of_side"] = T.cells / T.side_cells
    return T


def state_flow(flows, k):
    F = flows[k]
    F = F[F.support == "active"].copy()
    return (F.pivot_table(index="source_group", columns="target_group", values="mass", aggfunc="sum")
            .reindex(index=STATES, columns=STATES).fillna(0.0))


def comp_flow(flows, k):
    F = flows[k]
    F = F[F.support == "active"].copy()
    F["s"] = F.source_group.map(COMP); F["t"] = F.target_group.map(COMP)
    return (F.pivot_table(index="s", columns="t", values="mass", aggfunc="sum")
            .reindex(index=COMPS, columns=COMPS).fillna(0.0))


def panel_bars(sh, C, flows, S, x, y, w, h):
    """One bar per fitted side, stacked by the authors' cluster; solid retained, hatched rejected; ribbons carry
    the retained-to-retained mass in the bars' own units, never renormalised per pair."""
    ax = sh.ax(x, y, w, h)
    bw, gap = 0.085, 0.05
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45

    def bar(x0, k, side):
        g = S[(S.pair == k) & (S.side == side)].set_index("state").reindex(STATES).fillna(0)
        share = g.share_of_side.to_numpy()
        ret = (g.retained / g.side_cells.replace(0, np.nan)).fillna(0).to_numpy()
        y0 = np.concatenate([[0], np.cumsum(share)])[:-1]
        for i, s_ in enumerate(STATES):
            if share[i] <= 0:
                continue
            ax.add_patch(Rectangle((x0, y0[i]), bw, ret[i], facecolor=SCOL[s_], lw=0))
            if share[i] - ret[i] > 1e-12:
                ax.add_patch(Rectangle((x0, y0[i] + ret[i]), bw, share[i] - ret[i],
                                       facecolor=tint(SCOL[s_]), edgecolor=SCOL[s_],
                                       hatch="//////", lw=0))
        ax.text(x0 + (bw if side == "target" else 0), -0.030, f"{100 * (1 - ret.sum()):.0f}%",
                ha="right" if side == "target" else "left", va="bottom", fontsize=st.FS_MIN,
                color=st.INK)
        return y0, ret

    for ki, (k, _, _, _) in enumerate(PAIRS):
        xs_, xt_ = ki + gap / 2, ki + 1 - gap / 2 - bw
        ys, rs = bar(xs_, k, "source"); yt, rt = bar(xt_, k, "target")
        M = state_flow(flows, k).to_numpy()
        o_s, o_t = ys.copy(), yt.copy()
        xl, xr = xs_ + bw, xt_
        xx = np.linspace(xl, xr, 40); ww = (1 - np.cos(np.pi * (xx - xl) / (xr - xl))) / 2
        for i in range(len(STATES)):
            for j in range(len(STATES)):
                ha = M[i, j]
                if ha <= 0:
                    continue
                top = o_s[i] + (o_t[j] - o_s[i]) * ww
                bot = o_s[i] + ha + (o_t[j] + ha - o_s[i] - ha) * ww
                o_s[i] += ha; o_t[j] += ha
                ax.add_patch(Polygon(np.c_[np.r_[xx, xx[::-1]], np.r_[top, bot[::-1]]], closed=True,
                                     facecolor=SCOL[STATES[i]], alpha=0.45, lw=0))
        assert (o_s - ys <= rs + 1e-9).all(), f"{k}: ribbons leave more than the source retains"
        assert (o_t - yt <= rt + 1e-9).all(), f"{k}: ribbons bring more than the target retains"
    plt.rcParams["hatch.linewidth"] = hl
    ax.set_xlim(-0.06, len(PAIRS) + 0.06); ax.set_ylim(1.0, -0.085)
    ax.set_xticks(range(len(TIMES)))
    ax.set_xticklabels(TIMES, fontsize=st.FS_TICK)
    ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"], fontsize=st.FS_TICK)
    ax.set_ylabel("fraction of the side's cells", fontsize=st.FS_AXLAB, labelpad=2)
    st.tidy(ax)
    ax.spines["left"].set_bounds(0, 1)
    ax.tick_params(length=1.6, width=st.LW_AXIS)


# ---------------------------------------------------------------- e: matrices and links
def panel_e(sh, fits, flows, x, y, cw, rh, g):
    tabs = []
    im = None
    for i, (k, _, _, _) in enumerate(PAIRS):
        M = comp_flow(flows, k)
        R = M.div(M.sum(1).replace(0, np.nan), axis=0)
        ax = sh.ax(x + i * (len(COMPS) * cw + g), y, len(COMPS) * cw, len(COMPS) * rh)
        cmap = CMAP_MASS.copy(); cmap.set_bad(BG)
        im = ax.imshow(np.ma.masked_invalid(R.to_numpy()), cmap=cmap, vmin=0, vmax=1, aspect="auto")
        ax.set_xticks([]); ax.set_yticks([])
        n = len(COMPS)
        for j, cmp_ in enumerate(COMPS):
            ax.add_patch(Rectangle((-0.5 - 0.42, j - 0.5), 0.38, 1, facecolor=CCOL[cmp_], lw=0,
                                   clip_on=False))
            ax.add_patch(Rectangle((j - 0.5, n - 0.5 + 0.04), 1, 0.38, facecolor=CCOL[cmp_], lw=0,
                                   clip_on=False))
        for s in ax.spines.values():
            s.set_linewidth(st.LW_AXIS); s.set_color(st.RULE)
        am, op = fits[k]["active_mass"], gate_open(fits[k])
        ax.set_title(f"{PSHORT[k]} \u00b7 {'open' if op else 'closed'}\nactive {am:.3f}",
                     fontsize=st.FS_MIN, color=st.INK, pad=3.6, linespacing=1.3)
        if am < ACTIVE_FLOOR:
            ax.add_patch(Rectangle((-0.5, -0.5), n, n, facecolor="none", edgecolor=REJ, lw=0.9,
                                   zorder=5))
        T = M.reset_index(names="source").melt(id_vars="source", var_name="target", value_name="mass")
        T["pair"] = k
        tabs.append(T)
    return im, pd.concat(tabs, ignore_index=True)


def panel_e_links(sh, C, links, fits, box, x, y, w, h, k, nmax=120):
    ax = sh.ax(x, y, w, h); blank(ax)
    ends = {p[0]: (p[2], p[3]) for p in PAIRS}[k]
    sub = C[C.time.astype(str).isin(list(ends))]
    ax.scatter(C.umap1, C.umap2, s=0.18, c=BG, linewidths=0, rasterized=True)
    ax.scatter(sub.umap1, sub.umap2, s=0.22, c=sub.state.map(SCOL).to_numpy(), linewidths=0,
               rasterized=True)
    L = links[k]
    L = L[L["rule"].str.startswith("500")].nlargest(nmax, "mass")
    pos = C.set_index("cell_id")[["umap1", "umap2"]]
    L = L[L.source_id.isin(pos.index) & L.target_id.isin(pos.index)]
    segs = [[(pos.umap1[a], pos.umap2[a]), (pos.umap1[b], pos.umap2[b])]
            for a, b in zip(L.source_id, L.target_id)]
    lw = 0.12 + 0.9 * (L.mass / L.mass.max()).to_numpy()
    ax.add_collection(LineCollection(segs, colors=st.INK, linewidths=lw, alpha=0.55, zorder=3))
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
    am, op = fits[k]["active_mass"], gate_open(fits[k])
    ax.set_title(f"{PSHORT[k]} \u00b7 MNN {'open' if op else 'closed'}\nactive {am:.3f} \u00b7 "
                 f"{len(L)} links", fontsize=st.FS_MIN, color=st.INK, pad=1.6, linespacing=1.3)
    return len(L)


# ---------------------------------------------------------------- f: markers
def panel_f(sh, C, box, x, y, s, g, ncol=11):
    items = [(f"expr__{gn}", gn, grp) for gn, grp in GENES_E if f"expr__{gn}" in C.columns]
    scales = []
    for i, (col, lab, grp) in enumerate(items):
        r, c = divmod(i, ncol)
        ax = sh.ax(x + c * (s + g), y - r * (s + g + 0.13), s, s)
        v = C[col].to_numpy().astype(float)
        lo, hi = np.nanpercentile(v, 1), np.nanpercentile(v, 99)
        o = np.argsort(v)
        blank(ax)
        ax.scatter(C.umap1.to_numpy()[o], C.umap2.to_numpy()[o], s=0.22, c=v[o], cmap="magma_r",
                   vmin=lo, vmax=max(hi, lo + 1e-9), linewidths=0, rasterized=True)
        ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
        ax.set_title(f"{lab}\n{grp}", fontsize=st.FS_SUB, color=st.INK, pad=1.4, linespacing=1.2,
                     style="italic")
        ax.text(0.98, 0.04, f"{lo:.1f}\u2013{hi:.1f}", transform=ax.transAxes, ha="right",
                va="bottom", fontsize=st.FS_MIN, color=st.INK)
        scales.append({"panel": lab, "column": col, "p1": float(lo), "p99": float(hi)})
    return pd.DataFrame(scales), len(items)


# ---------------------------------------------------------------- g: hallmark GSEA
def gsea_matrix(gsea, nsets=10, min_cells=0):
    G = gsea[(gsea.label == "cell_type") & (gsea.level == "cells")].copy()
    G["cells_in_group"] = G.rejected_cells + G.retained_cells
    G = G[G.cells_in_group >= min_cells]
    G["col"] = G.pair.map(PSHORT) + " " + G.side.str[0] + " " + G.value.astype(str)
    order = {k: i for i, (k, _, _, _) in enumerate(PAIRS)}
    sorder = {s_: i for i, s_ in enumerate(STATES)}
    G["_o"] = (G.pair.map(order) * 1000 + (G.side == "target") * 100
               + G.value.astype(str).map(sorder).fillna(99))
    cols = G.sort_values("_o").col.drop_duplicates().tolist()
    sig = G[G.fdr < 0.05]
    top = (sig.groupby("Term").NES.apply(lambda v: np.abs(v).mean())
           .sort_values(ascending=False).head(nsets).index.tolist())
    M = G[G.Term.isin(top)].pivot_table(index="Term", columns="col", values="NES", aggfunc="mean")
    F = G[G.Term.isin(top)].pivot_table(index="Term", columns="col", values="fdr", aggfunc="min")
    cols = [c for c in cols if c in M.columns]
    return M.reindex(index=top, columns=cols), F.reindex(index=top, columns=cols), G


def panel_g(sh, gsea, x, y, cw, rh, nsets=10):
    M, F, G = gsea_matrix(gsea, nsets=nsets)
    ax = sh.ax(x, y, cw * M.shape[1], rh * M.shape[0])
    v = np.nanmax(np.abs(M.to_numpy())) if M.size else 1.0
    im = ax.imshow(M.to_numpy(), cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
    ax.set_xticks(range(M.shape[1])); ax.set_yticks(range(M.shape[0]))
    ax.set_xticklabels(list(M.columns), fontsize=st.FS_MIN, color=st.INK, rotation=90)
    ax.set_yticklabels([t.replace("HALLMARK_", "").replace("_", " ").title() for t in M.index],
                       fontsize=st.FS_MIN, color=st.INK)
    ax.tick_params(length=1.0, width=st.LW_AXIS, pad=1.0)
    for s in ax.spines.values():
        s.set_linewidth(st.LW_AXIS); s.set_color(st.RULE)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(F.iat[i, j]) and F.iat[i, j] < 0.05:
                ax.plot(j, i, marker="o", ms=1.4, color=st.INK, mec="none")
    pk = [c.split(" ")[0] for c in M.columns]
    for j in range(1, len(pk)):
        if pk[j] != pk[j - 1]:
            ax.axvline(j - 0.5, color="white", lw=1.4)
    return im, M, F, G


PROG = ["Multipotent", "Tip", "Prlf. Tip", "Trunk", "Prlf. Trunk"]
ACIN = ["Prlf. Acinar", "Mat. Acinar"]


def rejection_table(C):
    """rejected fraction and n for every state x pair x side; NaN where the state is absent on that side."""
    rows = []
    for k, _, ts, tt in PAIRS:
        for side, t in (("source", ts), ("target", tt)):
            col = f"retained__{k}__{side}"
            sub = C[C[col].notna()]
            for s_ in STATES:
                g = sub[sub.state == s_]
                rows.append({"pair": k, "side": side, "time": t, "state": s_, "n": len(g),
                             "rej": (1 - g[col].astype(bool).mean()) if len(g) else np.nan})
    return pd.DataFrame(rows)


def panel_c_heat(sh, R, x, y, cw, rh):
    """One cell per state x (pair, side): rejected fraction, with the cell count printed. A state absent from a
    side is N/A, never 0% rejection."""
    cols = [(k, sd) for k, _, _, _ in PAIRS for sd in ("source", "target")]
    M = np.full((len(STATES), len(cols)), np.nan)
    N = np.zeros_like(M, dtype=int)
    for j, (k, sd) in enumerate(cols):
        for i, s_ in enumerate(STATES):
            r = R[(R.pair == k) & (R.side == sd) & (R.state == s_)]
            if len(r) and r.n.iat[0] > 0:
                M[i, j] = r.rej.iat[0]; N[i, j] = int(r.n.iat[0])
    ax = sh.ax(x, y, cw * len(cols), rh * len(STATES))
    cmap = CMAP_REJ.copy(); cmap.set_bad("#C8C8C8")   # Figure 3's own N/A grey
    im = ax.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(len(STATES)):
        for j in range(len(cols)):
            if np.isnan(M[i, j]):
                ax.text(j, i, "N/A", ha="center", va="center", fontsize=st.FS_MIN, color=st.RULE)
            else:
                ax.text(j, i, f"{N[i, j]:,}", ha="center", va="center", fontsize=st.FS_MIN,
                        color="white" if M[i, j] > 0.55 else st.INK)
    ax.set_yticks(range(len(STATES)))
    ax.set_yticklabels(STATES, fontsize=st.FS_MIN, color=st.INK)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(["src", "tgt"] * len(PAIRS), fontsize=st.FS_MIN, color=st.INK)
    # the pair name once over its own two columns, so the three fits read as three blocks; drawn in a
    # blended transform so it cannot stretch the matrix's own limits
    tr = blended_transform_factory(ax.transData, ax.transAxes)
    for i, (k, _, _, _) in enumerate(PAIRS):
        c0, c1 = 2 * i, 2 * i + 1
        ax.plot([c0 - 0.4, c1 + 0.4], [1.035, 1.035], color=st.RULE, lw=st.LW_AXIS,
                transform=tr, clip_on=False)
        ax.text((c0 + c1) / 2, 1.055, PSHORT[k], ha="center", va="bottom", fontsize=st.FS_MIN,
                color=st.INK, transform=tr, clip_on=False)
    for i, s_ in enumerate(STATES):
        ax.add_patch(Rectangle((-0.5 - 0.34, i - 0.5), 0.30, 1, facecolor=SCOL[s_], lw=0,
                               clip_on=False))
    ax.tick_params(length=1.0, width=st.LW_AXIS, pad=5.0)
    for sp in ax.spines.values():
        sp.set_linewidth(st.LW_AXIS); sp.set_color(st.RULE)
    return im


def panel_e_full(sh, fits, flows, x, y, cw, g):
    """The full 16 x 16 state-to-state mass of each pair, row-normalised."""
    im = None
    for i, (k, _, _, _) in enumerate(PAIRS):
        M = state_flow(flows, k)
        R = M.div(M.sum(1).replace(0, np.nan), axis=0)
        side = len(STATES) * cw
        ax = sh.ax(x + i * (side + g), y, side, side)
        cmap = CMAP_MASS.copy(); cmap.set_bad(BG)
        im = ax.imshow(np.ma.masked_invalid(R.to_numpy()), cmap=cmap, vmin=0, vmax=1, aspect="equal")
        ax.set_xticks([]); ax.set_yticks([])
        nst = len(STATES)
        for j, s_ in enumerate(STATES):
            ax.add_patch(Rectangle((-0.5 - 0.70, j - 0.5), 0.60, 1, facecolor=SCOL[s_], lw=0,
                                   clip_on=False))
            ax.add_patch(Rectangle((j - 0.5, nst - 0.5 + 0.10), 1, 0.60, facecolor=SCOL[s_], lw=0,
                                   clip_on=False))
        for sp in ax.spines.values():
            sp.set_linewidth(st.LW_AXIS); sp.set_color(st.RULE)
        # the strips carry the states; which axis is which is said once, not three times
        if i == 0:
            ax.set_ylabel("source state", fontsize=st.FS_AXLAB, color=st.INK, labelpad=7)
        if i == 1:
            ax.set_xlabel("target state", fontsize=st.FS_AXLAB, color=st.INK, labelpad=7)
        am = fits[k]["active_mass"]; tot = fits[k]["total_mass"]
        ax.set_title(f"{PSHORT[k]} \u00b7 {'open' if gate_open(fits[k]) else 'closed'}\n"
                     f"active {am:.3f} of {tot:.3f} total ({100 * am / tot:.0f}%)",
                     fontsize=st.FS_MIN, color=st.INK, pad=3.2, linespacing=1.3)
        if am < ACTIVE_FLOOR:
            ax.add_patch(Rectangle((-0.5, -0.5), nst, nst, facecolor="none", edgecolor=REJ, lw=0.9,
                                   zorder=5))
    return im


def panel_prog(sh, C, R, flows, box, x, y, w, h):
    """Progenitor remodelling: where they sit, how they thin out, how they are rejected, and where the mass that
    is retained actually goes."""
    # the last sub-panel carries state names on its own y axis, so it gets a wider gutter than the rest
    g1, g2, g3 = 0.16, 0.32, 0.52
    aw = (w - (g1 + g2 + g3)) / 4.0
    ax1 = sh.ax(x, y, aw, h)
    m = C.state.isin(PROG).to_numpy()
    umap(ax1, C, box, C.state.map(SCOL).to_numpy(), s=0.30, bg=~m)
    ax1.set_title("progenitor states", fontsize=st.FS_SUB, color=st.INK, pad=1.6)

    ax2 = sh.ax(x + aw + g1, y, aw, h)
    st.tidy(ax2)
    one = C.drop_duplicates("cell_id")
    tab = pd.crosstab(one.time.astype(str), one.state).reindex(index=TIMES, columns=PROG).fillna(0)
    bottom = np.zeros(len(TIMES))
    for s_ in PROG:
        ax2.bar(np.arange(len(TIMES)), tab[s_].to_numpy(), 0.64, bottom=bottom, color=SCOL[s_], lw=0)
        bottom += tab[s_].to_numpy()
    for i, v in enumerate(bottom):
        ax2.text(i, v + bottom.max() * 0.03, f"{int(v):,}", ha="center", va="bottom",
                 fontsize=st.FS_MIN, color=st.INK)
    ax2.set_xticks(range(len(TIMES))); ax2.set_xticklabels(TIMES, fontsize=st.FS_MIN, rotation=30,
                                                           ha="right")
    ax2.set_ylim(0, bottom.max() * 1.18)
    ax2.set_ylabel("cells", fontsize=st.FS_AXLAB, labelpad=1)
    ax2.set_title("they thin out", fontsize=st.FS_SUB, color=st.INK, pad=1.6)
    ax2.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)

    ax3 = sh.ax(x + 2 * aw + g1 + g2, y, aw, h)
    st.tidy(ax3)
    for i, s_ in enumerate(PROG):
        v = [R[(R.pair == k) & (R.side == "source") & (R.state == s_)].rej.iat[0] for k, _, _, _ in PAIRS]
        ax3.plot(range(len(PAIRS)), v, marker="o", ms=2.6, lw=0.8, color=SCOL[s_])
    ax3.set_xticks(range(len(PAIRS)))
    ax3.set_xticklabels([PSHORT[k] for k, _, _, _ in PAIRS], fontsize=st.FS_MIN, rotation=30,
                        ha="right")
    ax3.set_ylim(0, 1.05); ax3.set_yticks([0, 0.5, 1])
    ax3.set_ylabel("source rejection", fontsize=st.FS_AXLAB, labelpad=1)
    ax3.set_title("and are rejected as they go", fontsize=st.FS_SUB, color=st.INK, pad=1.6)
    ax3.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)

    ax4 = sh.ax(x + 3 * aw + g1 + g2 + g3, y, aw, h)
    st.tidy(ax4)
    k = PAIRS[1][0]
    M = state_flow(flows, k)
    rows = []
    for s_ in PROG:
        r = M.loc[s_]
        tot = r.sum()
        if tot <= 0:
            continue
        rows.append((s_, (r / tot).sort_values(ascending=False)))
    ypos = np.arange(len(rows))[::-1]
    for yy, (s_, r) in zip(ypos, rows):
        left = 0.0
        for tgt, frac in r.items():
            if frac < 0.02:
                continue
            ax4.barh([yy], [frac], left=left, height=0.62, color=SCOL[tgt], lw=0)
            left += frac
    ax4.set_yticks(ypos); ax4.set_yticklabels([s_ for s_, _ in rows], fontsize=st.FS_MIN)
    ax4.set_xlim(0, 1); ax4.set_xticks([0, 0.5, 1])
    ax4.set_xlabel("share of that state's retained mass", fontsize=st.FS_AXLAB, labelpad=1)
    ax4.set_title(f"where it goes, {PSHORT[k]}", fontsize=st.FS_SUB, color=st.INK, pad=1.6)
    ax4.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)


def panel_acinar(sh, C, flows, box, x, y, w, h):
    """The expanded mature acinar population of E15.5: which of it has an E14.5 counterpart, where that
    counterpart is, and how the two halves differ in the authors' own markers."""
    aw = (w - 3 * 0.16) / 4.0
    k = PAIRS[2][0]

    ax1 = sh.ax(x, y, aw, h)
    m = (C.state.isin(ACIN) & C.time.astype(str).isin(["E14.5", "E15.5"])).to_numpy()
    umap(ax1, C, box, C.state.map(SCOL).to_numpy(), s=0.30, bg=~m)
    ax1.set_title("acinar states, E14.5 and E15.5", fontsize=st.FS_SUB, color=st.INK, pad=1.6)

    ax2 = sh.ax(x + aw + 0.16, y, aw, h)
    g = pd.to_numeric(C[f"retained__{k}__target"], errors="coerce")
    sel = (C.state == "Mat. Acinar") & (C.time.astype(str) == "E15.5") & g.notna()
    cols = np.where(g.fillna(False).astype(bool), RET, REJ)
    umap(ax2, C, box, cols, s=0.30, bg=~sel.to_numpy())
    nr = int(g[sel].sum()); nj = int((~g[sel].astype(bool)).sum())
    ax2.set_title(f"E15.5 mature acinar\n{nr:,} retained, {nj:,} rejected",
                  fontsize=st.FS_SUB, color=st.INK, pad=1.6, linespacing=1.2)

    ax3 = sh.ax(x + 2 * (aw + 0.16), y, aw, h)
    st.tidy(ax3)
    M = state_flow(flows, k)
    col = M["Mat. Acinar"].sort_values(ascending=False)
    col = col[col > 0].head(5)[::-1]
    ax3.barh(np.arange(len(col)), col.to_numpy(), height=0.6,
             color=[SCOL[i] for i in col.index], lw=0)
    for i, (nm, v) in enumerate(col.items()):
        ax3.text(v + col.max() * 0.03, i, f"{100 * v / M['Mat. Acinar'].sum():.0f}%", va="center",
                 fontsize=st.FS_MIN, color=st.INK)
    ax3.set_yticks(range(len(col))); ax3.set_yticklabels(col.index, fontsize=st.FS_MIN)
    ax3.set_xlabel("mass into E15.5 mature acinar", fontsize=st.FS_AXLAB, labelpad=1)
    ax3.set_xlim(0, col.max() * 1.30)
    ax3.set_title("almost all of it from the\nE14.5 proliferating pool", fontsize=st.FS_SUB,
                  color=st.INK, pad=1.6, linespacing=1.2)
    ax3.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)

    ax4 = sh.ax(x + 3 * (aw + 0.16), y, aw, h)
    st.tidy(ax4)
    genes = [g_ for g_ in ("Cpa1", "Mki67", "Sox9") if f"expr__{g_}" in C.columns]
    sub = C[sel]
    keep = g[sel].astype(bool).to_numpy()
    for i, g_ in enumerate(genes):
        v = sub[f"expr__{g_}"].to_numpy()
        for j, (mask, colr) in enumerate(((keep, RET), (~keep, REJ))):
            parts = ax4.violinplot([v[mask]], positions=[i + (j - 0.5) * 0.34], widths=0.30,
                                   showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(colr); b.set_alpha(0.65); b.set_edgecolor("none")
            ax4.plot([i + (j - 0.5) * 0.34 - 0.08, i + (j - 0.5) * 0.34 + 0.08],
                     [np.median(v[mask])] * 2, color=st.INK, lw=st.LW_COMP)
    ax4.set_xticks(range(len(genes)))
    ax4.set_xticklabels(genes, fontsize=st.FS_MIN, style="italic")
    ax4.set_xlim(-0.6, len(genes) - 0.4)
    ax4.set_ylabel("log CP10k", fontsize=st.FS_AXLAB, labelpad=1)
    ax4.set_title("retained vs rejected,\nsame cells", fontsize=st.FS_SUB, color=st.INK, pad=1.6,
                  linespacing=1.2)
    ax4.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--analysis", type=Path, required=True)
    ap.add_argument("--ot", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--version", default="V5")
    a = ap.parse_args()
    out = a.out; out.mkdir(parents=True, exist_ok=True)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)

    C, flows, fits, links, gsea, cj = load(a)
    assert len(C) == cj["cells"] == 36351, (len(C), cj["cells"])
    box = umap_bounds(C)
    st.apply()
    C[["cell_id", "time", "cell_type", "cell_type_fine", "umap1", "umap2"]].to_csv(
        sd / "joint_umap_coordinates.tsv.gz", sep="\t", index=False)

    W, H = 7.09, 9.72                                   # 180 x 247 mm, the full-page limit
    sh = st.Sheet(W, H)
    S = side_table(C); S.to_csv(sd / "d_side_composition.tsv", sep="\t", index=False)

    # Blocks are allocated from the top with the arithmetic written out, so no two can collide.
    R = rejection_table(C); R.to_csv(sd / "c_rejection_per_state.tsv", sep="\t", index=False)

    # ---- a design | b joint UMAP | state key
    r1 = 1.40
    y1 = H - 0.18 - r1
    panel_a(sh, C, 0.10, y1, 3.72, r1); sh.panel("a", 0.02, H - 0.10)
    ax_b = sh.ax(3.96, y1 - 0.02, 1.46, 1.46)
    umap(ax_b, C, box, C.state.map(SCOL).to_numpy(), s=0.5)
    sh.panel("b", 3.86, H - 0.10)
    ttl(sh, 3.96, y1 + 1.47, "joint UMAP, all 36,351 cells")
    kb = sh.ax(5.56, y1 - 0.06, 1.48, 1.50); blank(kb); kb.set_xlim(0, 1); kb.set_ylim(0, 1)
    yy = 0.985
    for fam, mem in FAMILY.items():
        kb.text(0.02, yy, fam, fontsize=st.FS_MIN, color=st.INK, va="center", style="italic")
        yy -= 0.050
        for s_ in mem:
            kb.scatter([0.09], [yy], s=7, c=SCOL[s_], linewidths=0)
            kb.text(0.17, yy, s_, va="center", fontsize=st.FS_MIN, color=st.INK)
            yy -= 0.044
        yy -= 0.006

    # ---- b2 one stage at a time
    b2 = 0.74
    y2 = y1 - 0.26 - b2
    panel_b2(sh, C, box, 0.36, y2, b2, 0.12)
    sh.panel("c", 0.02, y2 + b2 + 0.15)
    ttl(sh, 0.18, y2 + b2 + 0.15, "the same embedding, one stage at a time \u00b7 cells of the "
        "other three stages in light grey")

    # ---- c rejection UMAPs and the per-state rejection heat map
    cs = 0.68
    y3top = y2 - 0.34 - cs
    Rt = panel_c(sh, C, box, 0.40, y3top, cs, 0.12)
    Rt.to_csv(sd / "c_rejected_per_pair_side.tsv", sep="\t", index=False)
    sh.panel("d", 0.02, y3top + cs + 0.30)
    ttl(sh, 0.18, y3top + cs + 0.30,
        "retained and rejected, every pair \u00d7 side \u00b7 a middle stage carries two independent gates "
        "\u00b7 right: the same, inside every author state, with its cell count")
    y3bot = y3top - (cs + 0.12 + 0.17)
    im_c = panel_c_heat(sh, R, 4.26, y3bot + 0.18, 0.280, 0.086)
    cch = sh.ax(6.22, y3bot + 0.52, 0.044, 0.50)
    cbc = plt.colorbar(im_c, cax=cch); cbc.outline.set_linewidth(st.LW_AXIS)
    cbc.ax.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)
    cbc.set_label("rejected fraction", fontsize=st.FS_MIN, labelpad=2)
    kna = sh.ax(6.18, y3bot + 0.24, 0.42, 0.18); blank(kna)
    kna.set_xlim(0, 1); kna.set_ylim(0, 1)
    kna.add_patch(Rectangle((0.02, 0.28), 0.26, 0.46, facecolor="#C8C8C8", lw=0))
    kna.text(0.34, 0.51, "N/A", va="center", fontsize=st.FS_MIN, color=st.INK)
    kc = sh.ax(1.52, y3bot + 0.04, 1.30, 0.42); blank(kc); kc.set_xlim(0, 1); kc.set_ylim(0, 1)
    for i, (c_, t_) in enumerate(((RET, "retained"), (REJ, "rejected"), (BG, "cell of another stage"))):
        kc.scatter([0.06], [0.82 - i * 0.30], s=11, c=c_, linewidths=0)
        kc.text(0.17, 0.82 - i * 0.30, t_, va="center", fontsize=st.FS_MIN, color=st.INK)

    # ---- d one alluvial across the course
    dh = 0.84
    y4 = y3bot - 0.26 - dh
    panel_bars(sh, C, flows, S, 0.66, y4, 4.90, dh)
    sh.panel("e", 0.02, y4 + dh + 0.15)
    ttl(sh, 0.18, y4 + dh + 0.15,
        "composition of every fitted side, stacked by author state \u00b7 solid retained, hatched rejected "
        "\u00b7 ribbon width is the TRUE retained\u2192retained mass, never rescaled")
    kd = sh.ax(5.78, y4 + 0.26, 1.20, 0.38); blank(kd); kd.set_xlim(0, 1); kd.set_ylim(0, 1)
    hl0 = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    for i, (lab_, solid) in enumerate((("retained", True), ("rejected", False))):
        kd.add_patch(Rectangle((0.04, 0.58 - i * 0.44), 0.16, 0.30,
                               facecolor=st.RULE if solid else tint(st.RULE), edgecolor=st.RULE,
                               hatch=None if solid else "//////", lw=0))
        kd.text(0.26, 0.73 - i * 0.44, lab_, va="center", fontsize=st.FS_MIN, color=st.INK)
    plt.rcParams["hatch.linewidth"] = hl0

    # ---- e the full 16 x 16 matrices and real links
    ecw = 0.054
    eside = len(STATES) * ecw
    y5 = y4 - 0.52 - eside
    im_e = panel_e_full(sh, fits, flows, 0.52, y5, ecw, 0.30)
    pd.concat([state_flow(flows, k).reset_index(names="source").melt(
        id_vars="source", var_name="target", value_name="mass").assign(pair=k)
        for k, _, _, _ in PAIRS]).to_csv(sd / "e_state_mass_16x16.tsv", sep="\t", index=False)
    # every pair, not a selection: showing two of the three would be a choice the reader cannot see
    nlinks = [panel_e_links(sh, C, links, fits, box, 4.22 + i * 0.86, y5 - 0.02, 0.78, 0.78, k)
              for i, (k, _, _, _) in enumerate(PAIRS)]
    sh.panel("f", 0.02, y5 + eside + 0.26)
    ttl(sh, 0.18, y5 + eside + 0.26,
        "state \u2192 state mass, all 16 states, row-normalised \u00b7 right: the 120 largest retained"
        "\u2192retained entries, a selection of entries and not a measure of mass")
    cae = sh.ax(3.80, y5 + 0.12, 0.046, 0.52)
    cbe = plt.colorbar(im_e, cax=cae); cbe.outline.set_linewidth(st.LW_AXIS)
    cbe.ax.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)
    cbe.set_label("share of row", fontsize=st.FS_MIN, labelpad=2)

    # ---- f progenitors
    fh = 0.62
    y6 = y5 - 0.40 - fh
    panel_prog(sh, C, R, flows, box, 0.44, y6, 6.50, fh)
    sh.panel("g", 0.02, y6 + fh + 0.15)
    ttl(sh, 0.18, y6 + fh + 0.15,
        "progenitor remodelling \u00b7 the retained mass follows the authors' own roadmap: tip to the "
        "proliferating acinar pool, trunk to ductal and Ngn3")

    # ---- g the expanded acinar population
    gh = 0.62
    y7 = y6 - 0.56 - gh
    panel_acinar(sh, C, flows, box, 0.44, y7, 6.50, gh)
    sh.panel("h", 0.02, y7 + gh + 0.15)
    ttl(sh, 0.18, y7 + gh + 0.15,
        "the expanded E15.5 mature acinar population \u00b7 half of it has an E14.5 counterpart and half "
        "does not, and the two halves differ in the authors' own markers")

    sh.save(out, f"Figure5_pancreas_{a.version}")
    print(f"  main: links {nlinks}")

    # ---------------------------------------------------------------- supplementary
    sp = st.Sheet(W, H)
    y = H - 0.10

    # S-a every marker, two rows
    fs_ = 0.86
    ya = y - 0.22 - fs_
    sc, nit = panel_f(sp, C, box, 0.40, ya, fs_, 0.10, ncol=6)
    sc.to_csv(sd / "s_marker_scales.tsv", sep="\t", index=False)
    sp.panel("a", 0.02, y)
    ttl(sp, 0.18, y, "every marker on the joint UMAP \u00b7 dark = high \u00b7 each panel carries its own "
                     "1st\u201399th percentile range")
    yb = ya - (fs_ + 0.10 + 0.13) - 0.56

    # S-b raw 16 x 16 mass, not row-normalised
    bcw = 0.072
    bside = len(STATES) * bcw
    yb2 = yb - bside
    vmax = max(state_flow(flows, k).to_numpy().max() for k, _, _, _ in PAIRS)
    im_b = None
    for i, (k, _, _, _) in enumerate(PAIRS):
        M_ = state_flow(flows, k)
        ax = sp.ax(0.52 + i * (bside + 0.26), yb2, bside, bside)
        cmap = CMAP_MASS
        im_b = ax.imshow(M_.to_numpy(), cmap=cmap, vmin=0, vmax=vmax, aspect="equal")
        ax.set_xticks([]); ax.set_yticks([])
        for j, s_ in enumerate(STATES):
            ax.add_patch(Rectangle((-0.5 - 0.70, j - 0.5), 0.60, 1, facecolor=SCOL[s_], lw=0,
                                   clip_on=False))
            ax.add_patch(Rectangle((j - 0.5, len(STATES) - 0.5 + 0.10), 1, 0.60,
                                   facecolor=SCOL[s_], lw=0, clip_on=False))
        for spn in ax.spines.values():
            spn.set_linewidth(st.LW_AXIS); spn.set_color(st.RULE)
        ax.set_title(f"{PSHORT[k]} \u00b7 raw mass", fontsize=st.FS_MIN, color=st.INK, pad=3.0)
    sp.panel("b", 0.02, yb2 + bside + 0.34)
    ttl(sp, 0.18, yb2 + bside + 0.34,
        "the same three couplings as raw transported mass on one shared scale, not row-normalised")
    cab = sp.ax(0.52 + 3 * bside + 2 * 0.26 + 0.12, yb2 + 0.20, 0.050, 0.56)
    cbb = plt.colorbar(im_b, cax=cab); cbb.outline.set_linewidth(st.LW_AXIS)
    cbb.ax.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)
    cbb.set_label("transported mass", fontsize=st.FS_MIN, labelpad=2)

    # S-c diagnostics
    axd = sp.ax(5.38, yb2 + 0.10, 1.40, bside - 0.20)
    st.tidy(axd)
    ys_ = np.arange(len(PAIRS))[::-1]
    for yy_, (k, _, _, _) in zip(ys_, PAIRS):
        f_ = fits[k]
        axd.barh([yy_], [f_["total_mass"]], height=0.5, color=BG, lw=0)
        axd.barh([yy_], [f_["active_mass"]], height=0.5,
                 color=(st.INK if gate_open(f_) else REJ), lw=0)
        axd.text(f_["total_mass"] + 0.012, yy_,
                 f"{f_['active_mass']:.3f} of {f_['total_mass']:.3f}", va="center",
                 fontsize=st.FS_MIN, color=st.INK)
    axd.set_yticks(ys_); axd.set_yticklabels([PSHORT[k] for k, _, _, _ in PAIRS],
                                             fontsize=st.FS_MIN)
    axd.set_xlim(0, 1.48); axd.set_xticks([0, 0.5, 1.0]); axd.set_xlabel("transported mass", fontsize=st.FS_AXLAB)
    axd.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)
    sp.panel("c", 5.00, yb2 + bside + 0.34)
    ttl(sp, 5.16, yb2 + bside + 0.34, "effective against total mass")
    sp.text(5.00, yb2 - 0.30, "all three MNN correction gates\nare open; calibration_valid is\nfalse on all three, as on 165 of\n"
                              "165 units of this rerun", fontsize=st.FS_MIN,
            color=st.INK, va="top")

    # S-d the complete GSEA, every column. Placed against the block above it rather than at a fixed
    # offset, so the sheet carries no void: top is set by panel b/c, bottom by the rotated column labels.
    NSET_S, GX, GCW = 16, 1.30, 0.075
    g_top = yb2 - 0.86
    yg = 1.72
    grh = (g_top - yg) / NSET_S
    im_g, M, F, G = panel_g(sp, gsea, GX, yg, GCW, grh, nsets=NSET_S)
    G.to_csv(sd / "s_gsea_hallmark_cell_type.tsv.gz", sep="\t", index=False)
    sp.panel("d", 0.02, yg + M.shape[0] * grh + 0.16)
    ttl(sp, 0.18, yg + M.shape[0] * grh + 0.16,
        "hallmark GSEA, rejected against retained, within one stage \u00d7 pair side \u00d7 author state "
        "\u00b7 every group kept, cell level, exploratory")
    xg = GX + GCW * M.shape[1] + 0.10
    cg = sp.ax(xg, yg + 0.08, 0.050, 0.42)
    cbg = plt.colorbar(im_g, cax=cg); cbg.outline.set_linewidth(st.LW_AXIS)
    cbg.ax.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)
    cbg.set_label("NES", fontsize=st.FS_MIN, labelpad=2)
    sp.text(xg, yg + M.shape[0] * grh - 0.06, "dot: FDR < 0.05", fontsize=st.FS_MIN, color=st.INK,
            va="bottom")
    sp.save(out, f"Figure5_pancreas_supplementary_{a.version}")
    print(f"  supplementary: markers {nit}, GSEA {M.shape[0]} x {M.shape[1]}")


if __name__ == "__main__":
    main()

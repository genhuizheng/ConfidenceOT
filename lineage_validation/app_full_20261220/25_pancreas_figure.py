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

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "app_bio_20261201"))
import nbt_style as st  # noqa: E402

TIMES = ["E12.5", "E13.5", "E14.5", "E15.5"]
PAIRS = [("E12.5-E13.5", "Pancreas_E12.5_to_E13.5", "E12.5", "E13.5"),
         ("E13.5-E14.5", "Pancreas_E13.5_to_E14.5", "E13.5", "E14.5"),
         ("E14.5-E15.5", "Pancreas_E14.5_to_E15.5", "E14.5", "E15.5")]
PSHORT = {"E12.5-E13.5": "12.5\u219213.5", "E13.5-E14.5": "13.5\u219214.5",
          "E14.5-E15.5": "14.5\u219215.5"}

STATES = ["Multipotent", "Tip", "Prlf. Tip", "Trunk", "Prlf. Trunk", "Ductal", "Prlf. Ductal",
          "Mat. Acinar", "Prlf. Acinar", "Ngn3 low EP", "Ngn3 high EP", "Fev+",
          "Alpha", "Beta", "Delta", "Epsilon"]
SCOL = {"Multipotent": "#3F3A6E", "Tip": "#6B63A8", "Prlf. Tip": "#9B94C9",
        "Trunk": "#1F6F6F", "Prlf. Trunk": "#57A3A3", "Ductal": "#8FC4C4", "Prlf. Ductal": "#BFDEDE",
        "Mat. Acinar": "#C0803C", "Prlf. Acinar": "#E0C49A",
        "Ngn3 low EP": "#C98B70", "Ngn3 high EP": "#A24A28", "Fev+": "#6E2E22",
        "Alpha": "#2C6E9B", "Beta": "#C0392B", "Delta": "#3F7A55", "Epsilon": "#A05FA8"}
COMP = {"Multipotent": "multipotent", "Tip": "tip", "Prlf. Tip": "tip",
        "Trunk": "trunk", "Prlf. Trunk": "trunk", "Ductal": "ductal", "Prlf. Ductal": "ductal",
        "Mat. Acinar": "acinar", "Prlf. Acinar": "acinar",
        "Ngn3 low EP": "Ngn3 EP", "Ngn3 high EP": "Ngn3 EP", "Fev+": "Ngn3 EP",
        "Alpha": "endocrine", "Beta": "endocrine", "Delta": "endocrine", "Epsilon": "endocrine"}
COMPS = ["multipotent", "tip", "trunk", "ductal", "acinar", "Ngn3 EP", "endocrine"]
CCOL = {"multipotent": SCOL["Multipotent"], "tip": SCOL["Tip"], "trunk": SCOL["Trunk"],
        "ductal": SCOL["Ductal"], "acinar": SCOL["Mat. Acinar"], "Ngn3 EP": SCOL["Ngn3 high EP"],
        "endocrine": SCOL["Beta"]}
TCOL = {"E12.5": "#3C6E9E", "E13.5": "#8FB2C6", "E14.5": "#C0803C", "E15.5": "#A24A28"}

RET, REJ, BG = st.RULE, "#C0392B", "#E6E8EA"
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
    ax.text(50, 71.5, "the composition below is that of a SORTED population, not of the embryonic "
                      "pancreas", ha="center", va="top", fontsize=st.FS_CARTOON, color=st.INK)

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
    ax.text(50, 41, "one sample per stage: no biological replicate", ha="center", va="top",
            fontsize=st.FS_CARTOON, color=st.INK)

    ax.text(50, 33, "three adjacent-pair ConfidenceOT fits, all 36,351 cells", ha="center", va="top",
            fontsize=st.FS_CARTOON, color=st.INK)
    for i in range(len(TIMES) - 1):
        xa, xb = xs[i], xs[i + 1]
        yy = 23 - (i % 2) * 6
        ax.annotate("", xy=(xb - 0.8, yy), xytext=(xa + 0.8, yy),
                    arrowprops=dict(arrowstyle="-|>", color=st.RULE, lw=st.LW_ARROW,
                                    mutation_scale=st.ARROW_MS))
        ax.plot([xa, xa], [yy, 50], color=st.GUIDE, lw=st.LW_GUIDE, zorder=0)
        ax.plot([xb, xb], [yy, 50], color=st.GUIDE, lw=st.LW_GUIDE, zorder=0)
    ax.text(50, 4, "a middle stage is fitted twice: as the target of one pair\nand the source of the next",
            ha="center", va="bottom", fontsize=st.FS_CARTOON, color=st.INK, linespacing=1.25)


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
        cmap = plt.get_cmap("Blues").copy(); cmap.set_bad(BG)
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
def gsea_matrix(gsea, nsets=10, min_cells=GSEA_MIN_CELLS):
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

    # Blocks are allocated from the top with explicit arithmetic, so no two can collide.
    # ---- a design, b joint UMAP
    r1h = 1.56
    y1 = H - 0.10 - r1h
    panel_a(sh, C, 0.10, y1, 3.74, r1h); sh.panel("a", 0.02, H - 0.10)
    ax_b = sh.ax(4.14, y1, 1.56, 1.56)
    umap(ax_b, C, box, C.state.map(SCOL).to_numpy(), s=0.5)
    sh.panel("b", 4.00, H - 0.10)
    ttl(sh, 4.14, y1 + 1.58, "joint UMAP, all 36,351 cells")
    kb = sh.ax(5.84, y1 + 0.02, 1.20, 1.52); blank(kb); kb.set_xlim(0, 1); kb.set_ylim(0, 1)
    for i, s_ in enumerate(STATES):
        kb.scatter([0.06], [0.97 - i * 0.065], s=8, c=SCOL[s_], linewidths=0)
        kb.text(0.15, 0.97 - i * 0.065, s_, va="center", fontsize=st.FS_MIN, color=st.INK)

    # ---- b2, one stage at a time
    b2s = 0.56
    y2 = y1 - 0.26 - b2s
    panel_b2(sh, C, box, 0.44, y2, b2s, 0.12)
    ttl(sh, 0.12, y2 + b2s + 0.15, "one stage at a time; cells of other stages in light grey")

    # ---- c retained / rejected, pair x side
    cs = 0.56
    y3top = y2 - 0.40 - cs
    Rt = panel_c(sh, C, box, 0.44, y3top, cs, 0.12)
    Rt.to_csv(sd / "c_rejected_per_pair_side.tsv", sep="\t", index=False)
    sh.panel("c", 0.02, y3top + cs + 0.28)
    ttl(sh, 0.18, y3top + cs + 0.28,
        "retained and rejected cells, every pair \u00d7 side \u00b7 a middle stage carries two independent "
        "gates, never merged")
    y3bot = y3top - (cs + 0.12 + 0.15)
    kc = sh.ax(2.95, y3bot + 0.04, 1.20, 0.48); blank(kc); kc.set_xlim(0, 1); kc.set_ylim(0, 1)
    for i, (c_, t_) in enumerate(((RET, "retained"), (REJ, "rejected"), (BG, "cell of another stage"))):
        kc.scatter([0.06], [0.82 - i * 0.30], s=11, c=c_, linewidths=0)
        kc.text(0.17, 0.82 - i * 0.30, t_, va="center", fontsize=st.FS_MIN, color=st.INK)

    # ---- d one alluvial across the course
    dh = 0.92
    y4 = y3bot - 0.26 - dh
    panel_bars(sh, C, flows, S, 0.66, y4, 5.00, dh)
    kd = sh.ax(5.80, y4 + 0.30, 1.10, 0.36); blank(kd); kd.set_xlim(0, 1); kd.set_ylim(0, 1)
    hl0 = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    for i, (lab_, solid) in enumerate((("retained", True), ("rejected", False))):
        kd.add_patch(Rectangle((0.04, 0.60 - i * 0.44), 0.16, 0.30,
                               facecolor=st.RULE if solid else tint(st.RULE), edgecolor=st.RULE,
                               hatch=None if solid else "//////", lw=0))
        kd.text(0.26, 0.75 - i * 0.44, lab_, va="center", fontsize=st.FS_MIN, color=st.INK)
    plt.rcParams["hatch.linewidth"] = hl0
    sh.panel("d", 0.02, y4 + dh + 0.15)
    ttl(sh, 0.18, y4 + dh + 0.15,
        "composition of every fitted side, stacked by the authors' cluster \u00b7 solid retained, hatched "
        "rejected, % below each bar \u00b7 ribbons carry the retained\u2192retained mass")

    # ---- e compartment matrices and the real links
    eh = 0.56
    y5 = y4 - 0.68 - eh
    im_e, Tflow = panel_e(sh, fits, flows, 0.52, y5, 0.056, 0.056, 0.32)
    Tflow.to_csv(sd / "e_compartment_mass.tsv", sep="\t", index=False)
    nl1 = panel_e_links(sh, C, links, fits, box, 3.90, y5 - 0.08, 0.72, 0.72, PAIRS[0][0])
    nl2 = panel_e_links(sh, C, links, fits, box, 4.74, y5 - 0.08, 0.72, 0.72, PAIRS[2][0])
    sh.panel("e", 0.02, y5 + eh + 0.36)
    ttl(sh, 0.18, y5 + eh + 0.36,
        "compartment \u2192 compartment mass, row-normalised \u00b7 red frame: active mass < 0.10, set before "
        "drawing \u00b7 right: the 120 largest links")
    cax = sh.ax(5.62, y5 - 0.02, 0.050, 0.50)
    cb = plt.colorbar(im_e, cax=cax); cb.outline.set_linewidth(st.LW_AXIS)
    cb.ax.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)
    cb.set_label("share of row", fontsize=st.FS_MIN, labelpad=2)

    # ---- f markers, one row
    fs_ = 0.52
    y6 = y5 - 0.08 - 0.44 - fs_
    sc, nit = panel_f(sh, C, box, 0.44, y6, fs_, 0.08)
    sc.to_csv(sd / "f_marker_scales.tsv", sep="\t", index=False)
    sh.panel("f", 0.02, y6 + fs_ + 0.26)
    ttl(sh, 0.18, y6 + fs_ + 0.26,
        "marker evidence, same UMAP \u00b7 dark = high \u00b7 each panel has its own 1st\u201399th percentile "
        "range, printed in its corner")

    # ---- g hallmark GSEA
    grh = 0.078
    M0, _, _ = gsea_matrix(gsea, nsets=10)
    y7 = y6 - 0.36 - M0.shape[0] * grh
    im_g, M, F, G = panel_g(sh, gsea, 1.12, y7, 0.047, grh)
    G.to_csv(sd / "g_gsea_hallmark_cell_type.tsv.gz", sep="\t", index=False)
    sh.panel("g", 0.02, y7 + M.shape[0] * grh + 0.15)
    ttl(sh, 0.18, y7 + M.shape[0] * grh + 0.15,
        "hallmark GSEA, rejected vs retained within one stage, pair side and authors' cluster "
        f"(\u2265 {GSEA_MIN_CELLS} cells) \u00b7 cell level, exploratory: one sample per stage")
    xg = 1.12 + 0.047 * M.shape[1] + 0.10
    cg = sh.ax(xg, y7 + 0.08, 0.050, 0.42)
    cbg = plt.colorbar(im_g, cax=cg); cbg.outline.set_linewidth(st.LW_AXIS)
    cbg.ax.tick_params(labelsize=st.FS_MIN, length=1.2, width=st.LW_AXIS)
    cbg.set_label("NES", fontsize=st.FS_MIN, labelpad=2)
    sh.text(xg, y7 + M.shape[0] * grh - 0.06, "dot: FDR < 0.05", fontsize=st.FS_MIN, color=st.INK,
            va="bottom")

    sh.save(out, f"Figure5_pancreas_{a.version}")
    print(f"  links drawn: {nl1} and {nl2}; marker panels: {nit}; GSEA {M.shape[0]} sets x "
          f"{M.shape[1]} columns")


if __name__ == "__main__":
    main()

"""Figure 4: ConfidenceOT on the LTL331 neuroendocrine transdifferentiation PDX (GSE297328), user 2026-12-28.

Reads the section-6 rerun outputs only. No OT refit, no gate, preprocessing or cell change, one fixed joint UMAP
computed once over all 51,726 cells and reused by every panel.

  a  design: patient-derived LTL331 under the mouse kidney capsule, host castration, eight collections, scRNA-seq
  b1 the fixed joint UMAP, coloured by the authors' four states (18 clusters grouped per Sar et al. preprint)
  b2 the same UMAP, one small panel per time point, chronological
  c  retained / rejected on the same UMAP: every pair (columns) x side (rows). A middle time point appears twice,
     as target of the earlier pair and as source of the later one, and the two gates are never merged
  d  correspondence: state x state retained->retained mass per pair, with the MNN correction gate and the active
     mass printed above each; plus real coupling links on the UMAP for the pair whose gate is open
  e  the states' molecular evidence on the fixed UMAP: AR axis, NE markers, ASCL1 / FOXA2, EMT, and the authors'
     UCell panels
  f  hallmark GSEA, rejected vs retained, for the focal clusters; cell-level and exploratory, because the design
     has one tumour per time point and no biological replicate

Usage: python 23_ltl331_figure.py --version V1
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
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import Rectangle, FancyArrowPatch, Ellipse, Circle, Polygon, PathPatch  # noqa: E402
from matplotlib.path import Path as MPath  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
_spec = importlib.util.spec_from_file_location("nbt_style", ROOT / "lineage_validation" / "app_bio_20261201" / "nbt_style.py")
st = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(st)

RES = ROOT / "results" / "app_full_20261220"
AN = RES / "analysis" / "ltl331"
OT = RES / "ot" / "ltl331"

# ---------------------------------------------------------------- the data's own vocabulary
TIMES = ["w00", "w02", "w04", "w08", "w12", "w16", "w20R", "w22R"]
TLAB = {"w00": "preCx", "w02": "2 wk", "w04": "4 wk", "w08": "8 wk", "w12": "12 wk", "w16": "16 wk",
        "w20R": "20 wk R", "w22R": "22 wk R"}
PAIRS = [("w0-2", "LTL331__w00_preCX_1__w02_2wkCX_2", "w00", "w02"),
         ("w2-4", "LTL331__w02_2wkCX_2__w04_4wkCX_1", "w02", "w04"),
         ("w4-8", "LTL331__w04_4wkCX_1__w08_8wkCX_1", "w04", "w08"),
         ("w8-12", "LTL331__w08_8wkCX_1__w12_12wkCX_2", "w08", "w12"),
         ("w12-16", "LTL331__w12_12wkCX_2__w16_16wkCX_1", "w12", "w16"),
         ("w16-20R", "LTL331__w16_16wkCX_1__w20_20wkCX_1_R", "w16", "w20R"),
         ("w20R-22R", "LTL331__w20_20wkCX_1_R__w22_22wkCX_2_R", "w20R", "w22R")]
PLAB = {k: f"{TLAB[s]}\u2192{TLAB[t]}" for k, _, s, t in PAIRS}
PSHORT = {"w0-2": "pre\u21922", "w2-4": "2\u21924", "w4-8": "4\u21928", "w8-12": "8\u219212",
          "w12-16": "12\u219216", "w16-20R": "16\u219220R", "w20R-22R": "20R\u219222R"}

# Sar et al., bioRxiv 2025.04.25.650369v2, Results, quoted in 22_ltl331_annotation_check.py. The published Genome
# Medicine version could not be read (Springer 503); the caption says so.
# Eight states, every one quoted from Sar et al., bioRxiv 2025.04.25.650369v2:
#   AR-high PRAD        "(1) ARhigh PRAD clusters (11 and 15)"
#   AR-low PRAD         "(2) ARlow PRAD clusters (0, 2, 4, 5, 6, 8, 12, and 16)", less 4 and 6, which the
#                       pseudotime section names separately
#   pre / early EMT     "positioned PRAD clusters 4 and 6 as pre or early EMT states"; 6 is also GEP7, ciliogenesis
#   intermediate        "(3) Intermediate cluster (17): Emerged at 8-12 weeks postCX."
#   NEPC ASCL1+         GEP6 "NEPC ASCL1 positive: 10"; "clusters 13 (ASCL1 negative) and 10 (ASCL1 positive)"
#   early NEPC ASCL1-   "cluster 13 ... its relatively low NE gene signature score ... represents an early NEPC state"
#   terminal NEPC       "one terminal state in NEPC cluster 7"; "cluster 7 was identified as the sole terminal state
#                       among the NE clusters". The four other CellRank terminal states (11, 0, 6, 8) are PRAD.
#   other NEPC ASCL1-   the rest of GEP1 "NEPC ASCL1 negative: 7, 9, 1, 13, 14, 3": 1, 3, 9, 14. 3 is the
#                       proliferative NEPC cluster (GEP5); 10 and 13 "converge onto cluster 14".
STATE_MAP = {11: "AR-high PRAD", 15: "AR-high PRAD",
             0: "AR-low PRAD", 2: "AR-low PRAD", 5: "AR-low PRAD", 8: "AR-low PRAD",
             12: "AR-low PRAD", 16: "AR-low PRAD",
             4: "pre / early EMT", 6: "pre / early EMT",
             17: "intermediate EMT / stem",
             10: "NEPC ASCL1+", 13: "early NEPC ASCL1-", 7: "terminal NEPC ASCL1-",
             1: "other NEPC ASCL1-", 3: "other NEPC ASCL1-", 9: "other NEPC ASCL1-",
             14: "other NEPC ASCL1-"}
STATES = ["AR-high PRAD", "AR-low PRAD", "pre / early EMT", "intermediate EMT / stem",
          "NEPC ASCL1+", "early NEPC ASCL1-", "terminal NEPC ASCL1-", "other NEPC ASCL1-"]
SCOL = {"AR-high PRAD": "#1A3A5C", "AR-low PRAD": "#9CC3E0", "pre / early EMT": "#1F8A5E",
        "intermediate EMT / stem": "#A8D08D", "NEPC ASCL1+": "#E8A33D", "early NEPC ASCL1-": "#D83A2E",
        "terminal NEPC ASCL1-": "#2D1B3D", "other NEPC ASCL1-": "#B9A3D6"}
SLAB = {k: k for k in STATES}
SSHORT = {"AR-high PRAD": "ARh", "AR-low PRAD": "ARl", "pre / early EMT": "pEMT",
          "intermediate EMT / stem": "Int", "NEPC ASCL1+": "A1+", "early NEPC ASCL1-": "eNE",
          "terminal NEPC ASCL1-": "tNE", "other NEPC ASCL1-": "oNE"}

RET, REJ, BG = "#5F666B", "#C0392B", "#E3E6E8"

# panel e: the evidence the preprint names for these states
GENES_E = [("AR", "AR axis"), ("KLK3", "AR axis"), ("NCAM1", "NE"),
           ("ASCL1", "NE subtype"), ("FOXA2", "NE subtype"), ("VIM", "EMT")]
PROGS_E = [("AUTHORS_canonical_annotation_AD", "AD panel"), ("AUTHORS_canonical_annotation_NE", "NE panel"),
           ("AUTHORS_canonical_annotation_EMT", "EMT panel")]
GENES_SHOWN = {g for g, _ in GENES_E}

# panel f: the clusters the preprint puts at the centre of the transition, each with the state it belongs to
FOCAL = [(11, "AR-high PRAD"), (4, "AR-low PRAD, pre/early EMT"), (6, "AR-low PRAD, ciliogenesis"),
         (17, "Intermediate, EMT / stem"), (10, "NEPC ASCL1-positive"), (13, "NEPC ASCL1-negative, early"),
         (7, "NEPC, terminal state"), (1, "NEPC, dominant at 22 wk")]


def load():
    hdr = pd.read_csv(AN / "cells.tsv.gz", sep="\t", nrows=0).columns
    keep = [c for c in hdr if not c.startswith("expr__") and not c.startswith("score__")]
    keep += [f"expr__{g}" for g in GENES_SHOWN if f"expr__{g}" in hdr]
    keep += [f"score__{p}" for p, _ in PROGS_E if f"score__{p}" in hdr]
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", usecols=keep, low_memory=False)
    C["state"] = C.seurat_clusters.map(STATE_MAP)
    assert C.state.notna().all(), "a cluster has no state"
    flows = {k: pd.read_csv(OT / u / "flows_seurat_clusters.tsv", sep="\t") for k, u, _, _ in PAIRS}
    fits = {k: json.load(open(OT / u / "fit.json")) for k, u, _, _ in PAIRS}
    links = {k: pd.read_csv(AN / f"links_{k}.tsv.gz", sep="\t") for k, _, _, _ in PAIRS}
    gsea = pd.read_csv(AN / "gsea_hallmark.tsv.gz", sep="\t")
    deg_i = pd.read_csv(AN / "deg_index.tsv", sep="\t")
    cj = json.load(open(AN / "cells.json"))
    return C, flows, fits, links, gsea, deg_i, cj


def gate_open(f):
    g = f["coordinates"]["gate_forward"]
    return bool(g["ref"] > g["dis"] and g["obs"] > g["dis"])


# ---------------------------------------------------------------- small drawing helpers
def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def umap_bounds(C, pad=0.03):
    x0, x1 = C.umap1.min(), C.umap1.max(); y0, y1 = C.umap2.min(), C.umap2.max()
    dx, dy = (x1 - x0) * pad, (y1 - y0) * pad
    return x0 - dx, x1 + dx, y0 - dy, y1 + dy


def umap(ax, C, box, colours, s=0.35, order=None, bg=None):
    """colours: a Series aligned to C, or an array of colour strings. bg: cells drawn first in BG."""
    blank(ax)
    if bg is not None and bg.any():
        ax.scatter(C.umap1[bg], C.umap2[bg], s=s, c=BG, linewidths=0, rasterized=True)
        C = C[~bg]; colours = colours[~bg]
    if order is not None:
        o = np.argsort(order[~bg] if bg is not None else order)
        C = C.iloc[o]; colours = np.asarray(colours)[o]
    ax.scatter(C.umap1, C.umap2, s=s, c=colours, linewidths=0, rasterized=True)
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])


def ttl(sh, x, y, s, fs=None):
    sh.text(x, y, s, fontsize=fs or st.FS_TITLE, color=st.INK, va="bottom")


# ---------------------------------------------------------------- a: design
# The icons are the project's own line art, vectorised by 26_cartoon_assets.py; see assets/cartoons.json.
_CART = json.loads((HERE / "assets" / "cartoons.json").read_text(encoding="utf-8"))

# The schematic keeps its own palette, deliberately disjoint from the state colours of panels b-g, so that no
# shape in the drawing can be read as a key. Pale coral is tumour tissue wherever it appears; the relapsed
# collections are the same tissue in a warmer, still unsaturated tone.
CART = {"fill": "#EFF1F2", "blue": "#D3E0E6", "pink": "#E7C3B8", "rule": st.RULE, "stroke": st.INK}
CART_RELAPSE = dict(CART, pink="#CE8E78")
OTC = "#5B7C8D"                       # the analysis layer, which is not an experimental step
STROKE_W = _CART["stroke_width_icon_heights"]
STROKE_BOOST = 0.15                   # pt added to every outline: the traced art alone is under 0.2 pt


def cartoon(ax, name, x, y, ih, w_in, h_in, col=None):
    """Draw icon `name` with its lower-left corner at (x, y) in the axes' 0-100 units, `ih` inches tall and
    with its aspect ratio kept: the axes box is w_in x h_in inches, so one x unit and one y unit are not the
    same length. Layers flagged `edge` are stroked at the traced artwork's own line weight instead of being
    filled outline regions, which is how the drawn prostate matches the traced mice. Returns the icon's
    width in x units."""
    ic = _CART["icons"][name]
    col = col or CART
    sx, sy = 100.0 / w_in * ih, 100.0 / h_in * ih
    lw = STROKE_W * ih * 72.0 + STROKE_BOOST
    for L in ic["layers"]:
        edge, is_open = L.get("edge", False), L.get("open", False)
        verts, codes = [], []
        for poly in L["polys"]:
            q = np.asarray(poly, float)
            q[:, 0] = x + q[:, 0] * sx
            q[:, 1] = y + q[:, 1] * sy
            verts.extend(q.tolist())
            codes.extend([MPath.MOVETO] + [MPath.LINETO] * (len(q) - 1))
            if not is_open:
                verts.append(q[0].tolist()); codes.append(MPath.CLOSEPOLY)
        path = MPath(verts, codes)
        if is_open:
            ax.add_patch(PathPatch(path, fill=False, edgecolor=col[L["class"]], lw=lw * 0.6, zorder=3))
        elif edge:
            ax.add_patch(PathPatch(path, facecolor=col[L["class"]], edgecolor=col["stroke"], lw=lw,
                                   joinstyle="round", zorder=3))
        else:
            ax.add_patch(PathPatch(path, facecolor=col[L["class"]], edgecolor=col[L["class"]],
                                   lw=STROKE_BOOST if L["class"] == "stroke" else 0, zorder=3))
    return ic["aspect"] * sx


def icon_anchor(name, cls):
    """The right edge, at mid height, of one colour class of an icon, in the icon's own unit-height
    coordinates: lets a leader point at a part of the drawing without hard-coding where the artist put it."""
    polys = [p for L in _CART["icons"][name]["layers"] if L["class"] == cls for p in L["polys"]]
    q = np.concatenate([np.asarray(p, float) for p in polys])
    return q[:, 0].max(), q[:, 1].mean()


def panel_a(sh, C, x, y, w, h):
    """The design, as a schematic in three layers: how the model was made, when each tumour was collected,
    and which collections ConfidenceOT compared. Every number on it - the time points, the cell counts, the
    number of fitted pairs - is read from the same table the other panels use."""
    ax = sh.ax(x, y, w, h); blank(ax); ax.set_xlim(0, 100); ax.set_ylim(0, 100)

    def cap(cx, ty, lines, col=st.INK):
        ax.text(cx, ty, lines, ha="center", va="top", fontsize=st.FS_CARTOON, color=col, linespacing=1.3)

    def dot(cx, cy, r_in, fc):
        ax.add_patch(Ellipse((cx, cy), 2 * r_in * 100.0 / w, 2 * r_in * 100.0 / h, facecolor=fc,
                             edgecolor=st.INK, lw=0.2, zorder=3))

    def arrow(x0, x1, yy, label):
        ax.annotate("", xy=(x1, yy), xytext=(x0, yy),
                    arrowprops=dict(arrowstyle="-|>", color=st.INK, lw=st.LW_ARROW,
                                    mutation_scale=st.ARROW_MS))
        ax.text((x0 + x1) / 2, yy + 2.2, label, ha="center", va="bottom", fontsize=st.FS_CARTOON,
                color=st.INK, linespacing=1.3)

    # ---- 1. how the model was made, and what one collection is
    mid, cty = 85.0, 73.0
    ihp, ihm, iht = 0.40, 0.29, 0.17
    xp = 7.0
    wp = cartoon(ax, "prostate", xp, mid - 0.5 * ihp / h * 100.0, ihp, w, h)
    cap(xp + wp / 2, cty, "patient prostate tumour\nLTL331, PRAD AR+")
    arrow(xp + wp + 2.0, xp + wp + 13.0, mid, "graft")
    xm = xp + wp + 15.0
    wm = cartoon(ax, "mouse_graft", xm, mid - 0.5 * ihm / h * 100.0, ihm, w, h)
    cap(xm + wm / 2, cty, "male NOD-SCID host, 11th generation\ngraft under the renal capsule")
    kx, ky = icon_anchor("mouse_graft", "blue")          # the kidney, wherever the artwork places it
    ax.plot([xm + kx * 100.0 / w * ihm + 0.8, xm + wm * 0.78],
            [mid - 0.5 * ihm / h * 100.0 + ky * 100.0 / h * ihm - 0.8, cty + 1.0],
            color=st.RULE, lw=st.LW_GUIDE, zorder=4, solid_capstyle="round")
    arrow(xm + wm + 2.0, xm + wm + 13.0, mid, "collect")
    xt = xm + wm + 15.0
    wt = cartoon(ax, "tumour", xt, mid - 0.5 * iht / h * 100.0, iht, w, h)
    ax.annotate("", xy=(xt + wt + 7.5, mid), xytext=(xt + wt + 1.5, mid),
                arrowprops=dict(arrowstyle="-|>", color=st.INK, lw=st.LW_ARROW, mutation_scale=st.ARROW_MS))
    rng = np.random.default_rng(0)                        # a fixed scatter: decoration, not data
    for dx, dy in rng.uniform(-1, 1, (11, 2)) * [3.2, 5.2]:
        dot(xt + wt + 12.0 + dx, mid + dy, 0.016, CART["pink"])
    cap(xt + wt / 2 + 6.0, cty, "tumour collected, dissociated\n10x 3\u2032 v3.1 scRNA-seq")

    # ---- 2. when each tumour was collected
    n = C.time.value_counts()
    xs = np.linspace(9, 90, len(TIMES))
    ax.plot([xs[0] - 4, xs[-1] + 4], [41, 41], color=st.INK, lw=st.LW_AXIS, solid_capstyle="butt")
    for t, xx in zip(TIMES, xs):
        relapse = t.endswith("R")
        tw = cartoon(ax, "tumour", xx, 43.0, 0.085, w, h, CART_RELAPSE if relapse else CART)
        ax.plot([xx + tw / 2, xx + tw / 2], [41, 42.6], color=st.INK, lw=st.LW_AXIS, solid_capstyle="butt")
        ax.text(xx + tw / 2, 50.5, TLAB[t], ha="center", va="bottom", fontsize=st.FS_CARTOON,
                color="#A24A28" if relapse else st.INK)
        ax.text(xx + tw / 2, 38.5, f"{n[t]:,}", ha="center", va="top", fontsize=st.FS_CARTOON_SM,
                color=st.INK)
    ax.text(0.5, 38.5, "cells", ha="left", va="top", fontsize=st.FS_CARTOON_SM, color=st.INK)
    xcx = (xs[0] + xs[1]) / 2 - 1.0                        # week 0 sits between preCx and the 2 wk collection
    ax.plot([xcx, xcx], [37, 57], color="#A24A28", lw=st.LW_ARROW, linestyle=(0, (2.0, 1.4)), zorder=2)
    ax.text(xcx + 1.4, 57.5, "host castration, week 0", ha="left", va="bottom", fontsize=st.FS_CARTOON,
            color="#A24A28")
    ax.text(100, 57.5, "warm: relapsed tumours", ha="right", va="bottom", fontsize=st.FS_CARTOON,
            color="#A24A28")
    ax.text(50, 33.5, "eight separately collected tumours, one per time point: no biological replicate "
                      "\u00b7 equally spaced, not to scale", ha="center", va="top",
            fontsize=st.FS_CARTOON, color=st.INK)

    # ---- 3. which collections ConfidenceOT compared. A separate layer, in its own colour, because these
    # arrows are a computational correspondence and not an observed transition.
    ax.add_patch(Rectangle((1.0, 2.0), 98.0, 26.0, facecolor="#F3F6F7", edgecolor="none", zorder=0))
    ax.text(2.6, 25.0, "ConfidenceOT analysis", ha="left", va="top", fontsize=st.FS_CARTOON, color=OTC)
    for i in range(len(TIMES) - 1):
        xa, xb = xs[i] + 1.4, xs[i + 1] + 1.4
        yy = 17.0 - (i % 2) * 5.0
        ax.annotate("", xy=(xb - 0.6, yy), xytext=(xa + 0.6, yy),
                    arrowprops=dict(arrowstyle="-|>", color=OTC, lw=st.LW_ARROW, mutation_scale=st.ARROW_MS))
        ax.plot([xa, xa], [yy, 21.5], color=st.GUIDE, lw=st.LW_GUIDE, zorder=1)
        ax.plot([xb, xb], [yy, 21.5], color=st.GUIDE, lw=st.LW_GUIDE, zorder=1)
    ax.text(50, 3.0, "seven adjacent-pair fits \u00b7 a middle time point is fitted twice, as the target of "
                     "one pair and the source of the next", ha="center", va="bottom",
            fontsize=st.FS_CARTOON, color=st.INK)


# ---------------------------------------------------------------- b
def panel_b1(sh, C, box, x, y, w, h):
    ax = sh.ax(x, y, w, h)
    umap(ax, C, box, C.state.map(SCOL).to_numpy(), s=0.5)
    return ax


def panel_b2(sh, C, box, x, y, s, g):
    for i, t in enumerate(TIMES):
        ax = sh.ax(x + i * (s + g), y, s, s)
        m = (C.time == t).to_numpy()
        umap(ax, C, box, C.state.map(SCOL).to_numpy(), s=0.25, bg=~m)
        ax.set_title(f"{TLAB[t]}  n={m.sum():,}", fontsize=st.FS_SUB, color=st.INK, pad=1.4)


# ---------------------------------------------------------------- c
def panel_c(sh, C, box, x, y, s, g):
    rows = []
    for j, side in enumerate(("source", "target")):
        for i, (k, _, ts, tt) in enumerate(PAIRS):
            t = ts if side == "source" else tt
            col = f"retained__{k}__{side}"
            ax = sh.ax(x + i * (s + g), y - j * (s + g + 0.13), s, s)
            v = C[col].to_numpy()
            m = ~pd.isna(v)
            cols = np.where(np.where(m, v, False).astype(bool), RET, REJ)
            umap(ax, C, box, cols, s=0.25, bg=~m)
            rej = int((~v[m].astype(bool)).sum()); tot = int(m.sum())  # noqa: E702
            ax.set_title(f"{TLAB[t]}  {100 * rej / tot:.0f}% rej", fontsize=st.FS_SUB, color=st.INK, pad=1.4)
            rows.append({"pair": k, "side": side, "time": t, "cells": tot, "rejected": rej,
                         "rejected_fraction": rej / tot})
        sh.text(x - 0.07, y - j * (s + g + 0.13) + s / 2, side, fontsize=st.FS_AXLAB, color=st.INK,
                rotation=90, ha="center", va="center")
    for i, (k, _, _, _) in enumerate(PAIRS):
        sh.text(x + i * (s + g) + s / 2, y + s + 0.17, PLAB[k], fontsize=st.FS_SUB, color=st.INK, ha="center")
    return pd.DataFrame(rows)


def tint(c, f=0.35):
    r, g, b = matplotlib.colors.to_rgb(c)
    return (1 - f + f * r, 1 - f + f * g, 1 - f + f * b)


def side_table(C):
    """cells, rejected and retained per pair x side x state. One row per state of each fitted side; the same time
    point appears twice, once as a target and once as a source, and the two are never pooled."""
    rows = []
    for k, _, ts, tt in PAIRS:
        for side, t in (("source", ts), ("target", tt)):
            col = f"retained__{k}__{side}"
            sub = C[C[col].notna()]
            for state in STATES:
                g = sub[sub.state == state]
                rows.append({"pair": k, "side": side, "time": t, "state": state, "cells": len(g),
                             "rejected": int((~g[col].astype(bool)).sum()),
                             "retained": int(g[col].astype(bool).sum()),
                             "side_cells": len(sub)})
    T = pd.DataFrame(rows)
    T["share_of_side"] = T.cells / T.side_cells
    T["rejected_fraction"] = np.where(T.cells > 0, T.rejected / T.cells.replace(0, np.nan), np.nan)
    return T


def panel_bars(sh, C, flows, S, x, y, w, h):
    """Composition of every fitted side, stacked by state; solid = retained, hatched = rejected; ribbons between a
    pair's two bars carry its retained->retained mass. A time point in the middle gets two adjacent bars."""
    ax = sh.ax(x, y, w, h)
    bw, gap = 0.085, 0.05
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45

    def bar(x0, k, side):
        g = S[(S.pair == k) & (S.side == side)].set_index("state").reindex(STATES).fillna(0)
        share = g.share_of_side.to_numpy()
        ret = (g.retained / g.side_cells.replace(0, np.nan)).fillna(0).to_numpy()
        y0 = np.concatenate([[0], np.cumsum(share)])[:-1]
        for i, state in enumerate(STATES):
            if share[i] <= 0:
                continue
            ax.add_patch(Rectangle((x0, y0[i]), bw, ret[i], facecolor=SCOL[state], lw=0))
            if share[i] - ret[i] > 0:
                ax.add_patch(Rectangle((x0, y0[i] + ret[i]), bw, share[i] - ret[i],
                                       facecolor=tint(SCOL[state]), edgecolor=SCOL[state], hatch="//////", lw=0))
        ax.text(x0 + (bw if side == "target" else 0), -0.025, f"{100 * (1 - ret.sum()):.0f}%",
                ha="right" if side == "target" else "left", va="bottom", fontsize=st.FS_MIN, color=st.INK)
        return y0, ret

    for ki, (k, _, _, _) in enumerate(PAIRS):
        xs_, xt_ = ki + gap / 2, ki + 1 - gap / 2 - bw
        ys, rs = bar(xs_, k, "source"); yt, rt = bar(xt_, k, "target")
        # Ribbon thickness is the transported mass itself, on the same axis as the bars. The marginals are
        # uniform, so a cell's nominal mass is 1/n on its side and a group's nominal mass equals its share of the
        # side's cells: mass and bar height are the same units. Verified on these seven pairs before drawing -
        # the flow table sums exactly to fit.json's active_mass, and no state's outgoing (incoming) mass exceeds
        # its retained share, the largest ratio being 0.748 of a row and 0.798 of a column. NOTHING is normalised
        # per pair: a pair that transports 0.015 draws ribbons covering 1.5% of a bar, and the uncovered part of
        # a retained segment is retained mass that went nowhere on the retained x retained block.
        M = state_flow(flows, k).to_numpy()
        o_s, o_t = ys.copy(), yt.copy()
        xl, xr = xs_ + bw, xt_
        xx = np.linspace(xl, xr, 40); ww = (1 - np.cos(np.pi * (xx - xl) / (xr - xl))) / 2
        for i, state in enumerate(STATES):
            for j in range(len(STATES)):
                ha = hb = M[i, j]
                if ha <= 0:
                    continue
                top = o_s[i] + (o_t[j] - o_s[i]) * ww
                bot = o_s[i] + ha + (o_t[j] + hb - o_s[i] - ha) * ww
                o_s[i] += ha; o_t[j] += hb
                ax.add_patch(Polygon(np.c_[np.r_[xx, xx[::-1]], np.r_[top, bot[::-1]]], closed=True,
                                     facecolor=SCOL[state], alpha=0.45, lw=0))
        assert (o_s - ys <= rs + 1e-9).all(), f"{k}: ribbons leave more mass than the source side retains"
        assert (o_t - yt <= rt + 1e-9).all(), f"{k}: ribbons bring more mass than the target side retains"
    plt.rcParams["hatch.linewidth"] = hl
    ax.set_xlim(-0.06, len(PAIRS) + 0.06); ax.set_ylim(1.0, -0.12)
    ax.set_xticks(range(len(TIMES))); ax.set_xticklabels([TLAB[t] for t in TIMES], fontsize=st.FS_TICK)
    ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"], fontsize=st.FS_TICK)
    ax.set_ylabel("fraction of the side's cells", fontsize=st.FS_AXLAB, labelpad=2)
    ax.spines["left"].set_bounds(0, 1)
    st.tidy(ax)
    return ax


# ---------------------------------------------------------------- d
def state_flow(flows, k):
    """4x4 active retained->retained mass between states, and its row-normalised form."""
    F = flows[k]
    F = F[F.support == "active"].copy()
    F["s"] = F.source_group.map(STATE_MAP); F["t"] = F.target_group.map(STATE_MAP)
    M = F.pivot_table(index="s", columns="t", values="mass", aggfunc="sum").reindex(
        index=STATES, columns=STATES).fillna(0.0)
    return M


def panel_d(sh, fits, flows, x, y, cw, rh, g):
    ims, tabs = [], []
    for i, (k, _, _, _) in enumerate(PAIRS):
        M = state_flow(flows, k)
        tot = M.to_numpy().sum()
        R = M.div(M.sum(1).replace(0, np.nan), axis=0)
        ax = sh.ax(x + i * (len(STATES) * cw + g), y, len(STATES) * cw, len(STATES) * rh)
        cmap = plt.get_cmap("Blues").copy(); cmap.set_bad(BG)       # grey = the source state sends no mass at all
        im = ax.imshow(np.ma.masked_invalid(R.to_numpy()), cmap=cmap, vmin=0, vmax=1, aspect="auto")
        ims.append(im)
        ax.set_xticks([]); ax.set_yticks([])
        # the state order is carried by colour strips on the left (source) and below (target); b's legend names them
        n = len(STATES)
        for j, state in enumerate(STATES):
            ax.add_patch(Rectangle((-0.5 - 0.42, j - 0.5), 0.38, 1, facecolor=SCOL[state], lw=0,
                                   clip_on=False))
            ax.add_patch(Rectangle((j - 0.5, n - 0.5 + 0.04), 1, 0.38, facecolor=SCOL[state], lw=0,
                                   clip_on=False))
        for s in ax.spines.values():
            s.set_linewidth(st.LW_AXIS); s.set_color(st.RULE)
        am = fits[k]["active_mass"]; op = gate_open(fits[k])
        ax.set_title(f"{PSHORT[k]} \u00b7 {'open' if op else 'closed'}\nactive {am:.3f}",
                     fontsize=st.FS_MIN, color=st.INK, pad=3.6, linespacing=1.3)
        if am < 0.10:                      # declared in CELL_AUDIT 9.6 before the figure was drawn
            ax.add_patch(Rectangle((-0.5, -0.5), len(STATES), len(STATES), facecolor="none",
                                   edgecolor=REJ, lw=0.9, zorder=5))
        T = M.reset_index(names="source_state").melt(id_vars="source_state", var_name="target_state",
                                                      value_name="mass")
        Rm = R.reset_index(names="source_state").melt(id_vars="source_state", var_name="target_state",
                                                      value_name="row_share")
        T = T.merge(Rm, on=["source_state", "target_state"], how="left")
        T["pair"] = k
        T["active_mass_of_pair"] = tot
        tabs.append(T)
    return ims[-1], pd.concat(tabs, ignore_index=True)


def panel_d_links(sh, C, links, fits, box, x, y, w, h, k, nmax=120):
    ax = sh.ax(x, y, w, h); blank(ax)
    ends = {p[0]: (p[2], p[3]) for p in PAIRS}[k]
    sub = C[C.time.isin(list(ends))]
    ax.scatter(C.umap1, C.umap2, s=0.18, c=BG, linewidths=0, rasterized=True)
    ax.scatter(sub.umap1, sub.umap2, s=0.22, c=sub.state.map(SCOL).to_numpy(), linewidths=0, rasterized=True)
    L = links[k].nlargest(nmax, "mass")
    pos = C.set_index("cell_id")[["umap1", "umap2"]]
    ok = L.source_id.isin(pos.index) & L.target_id.isin(pos.index)
    L = L[ok]
    segs = [[(pos.umap1[a], pos.umap2[a]), (pos.umap1[b], pos.umap2[b])]
            for a, b in zip(L.source_id, L.target_id)]
    lw = 0.12 + 0.9 * (L.mass / L.mass.max()).to_numpy()
    ax.add_collection(LineCollection(segs, colors=st.INK, linewidths=lw, alpha=0.55, zorder=3))
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
    op = gate_open(fits[k]); am = fits[k]["active_mass"]
    ax.set_title(f"{PSHORT[k]} \u00b7 MNN {'open' if op else 'closed'}\n"
                 f"active {am:.3f} \u00b7 {len(L)} links",
                 fontsize=st.FS_MIN, color=st.INK, pad=1.6, linespacing=1.3)
    return len(L)


# ---------------------------------------------------------------- e
def panel_e(sh, C, box, x, y, s, g, ncol=6):
    items = [(f"expr__{gname}", f"{gname}", grp) for gname, grp in GENES_E] + \
            [(f"score__{p}", lab, "UCell panel") for p, lab in PROGS_E]
    items = [it for it in items if it[0] in C.columns]
    scales = []
    for i, (col, lab, grp) in enumerate(items):
        r, c = divmod(i, ncol)
        ax = sh.ax(x + c * (s + g), y - r * (s + g + 0.11), s, s)
        v = C[col].to_numpy().astype(float)
        hi = np.nanpercentile(v, 99) if np.isfinite(v).any() else 1.0
        lo = np.nanpercentile(v, 1)
        o = np.argsort(v)
        blank(ax)
        ax.scatter(C.umap1.to_numpy()[o], C.umap2.to_numpy()[o], s=0.22, c=v[o], cmap="magma_r",
                   vmin=lo, vmax=max(hi, lo + 1e-9), linewidths=0, rasterized=True)
        ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
        # Each panel carries its own range, so the range is written on the panel and there is no shared bar:
        # one colour bar would imply one scale across genes and scores, which is not what is drawn.
        ax.set_title(f"{lab}\n{grp}", fontsize=st.FS_SUB, color=st.INK, pad=1.4, linespacing=1.2)
        ax.text(0.98, 0.02, f"{lo:.1f}\u2013{hi:.1f}", transform=ax.transAxes, ha="right", va="bottom",
                fontsize=st.FS_MIN, color=st.INK)
        scales.append({"panel": lab, "column": col, "p1": float(lo), "p99": float(hi)})
    return pd.DataFrame(scales), len(items)


# ---------------------------------------------------------------- f
def gsea_matrix(gsea, nsets=12):
    G = gsea[(gsea.label == "seurat_clusters") & (gsea.level == "cells")].copy()
    G["cluster"] = G.value.astype(int)
    G = G[G.cluster.isin([c for c, _ in FOCAL])]
    G["col"] = G.pair.map(PSHORT) + " " + G.side.str[0] + " c" + G.cluster.astype(str)
    order = {k: i for i, (k, _, _, _) in enumerate(PAIRS)}
    G["_o"] = (G.pair.map(order) * 1000 + (G.side == "target") * 100 + G.cluster)
    cols = G.sort_values("_o").col.drop_duplicates().tolist()
    top = (G[G.fdr < 0.05].groupby("Term").NES.apply(lambda v: np.abs(v).mean())
           .sort_values(ascending=False).head(nsets).index.tolist())
    M = G[G.Term.isin(top)].pivot_table(index="Term", columns="col", values="NES", aggfunc="mean")
    F = G[G.Term.isin(top)].pivot_table(index="Term", columns="col", values="fdr", aggfunc="min")
    cols = [c for c in cols if c in M.columns]
    return M.reindex(index=top, columns=cols), F.reindex(index=top, columns=cols), G


def panel_f(sh, gsea, x, y, cw, rh, nsets=12):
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
    # one white rule between pairs and a strip above saying which pair and which side, so a column can be
    # placed without reading its label
    pk = [c.split(" ")[0] for c in M.columns]
    sd_ = [c.split(" ")[1] for c in M.columns]
    for j in range(1, len(pk)):
        if pk[j] != pk[j - 1]:
            ax.axvline(j - 0.5, color="white", lw=1.4)
    n = M.shape[0]
    for j, (k_, side_) in enumerate(zip(pk, sd_)):
        col = {kk: SCOL[ss] for kk, ss in zip([], [])}.get(k_, st.RULE)
        ax.add_patch(Rectangle((j - 0.5, -0.5 - 0.95), 1, 0.42,
                               facecolor=st.INK if side_ == "s" else st.NEUTRAL, lw=0, clip_on=False))
    ax.text(-0.9, -0.5 - 0.74, "side", ha="right", va="center", fontsize=st.FS_MIN, color=st.INK)
    return im, M, F, G


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    ap.add_argument("--panel-a-only", metavar="TAG", default=None,
                    help="render panel a alone to figures/ltl331/panel_a/<TAG>.png/.pdf/.svg and stop; "
                         "used for the design iterations, which are kept beside the figure")
    a = ap.parse_args()
    out = RES / "figures" / "ltl331" / a.version
    out.mkdir(parents=True, exist_ok=True)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)

    C, flows, fits, links, gsea, deg_i, cj = load()
    assert len(C) == 51726, len(C)
    if a.panel_a_only:
        st.apply()
        pa = RES / "figures" / "ltl331" / "panel_a"; pa.mkdir(parents=True, exist_ok=True)
        s1 = st.Sheet(4.00, 2.16)
        panel_a(s1, C, 0.10, 0.07, 3.80, 1.90)
        s1.panel("a", 0.02, 2.03)
        ttl(s1, 0.18, 2.03, "study design (schematic)")
        s1.fig.savefig(pa / f"{a.panel_a_only}.svg", facecolor="white")
        s1.save(pa, a.panel_a_only, dpi=400)
        print("wrote", pa / f"{a.panel_a_only}.*")
        return
    assert cj["cells"] == 51726
    box = umap_bounds(C)
    st.apply()
    # deliverable: the joint UMAP itself, cell by cell, so every panel can be re-checked against it
    C[["cell_id", "time", "seurat_clusters", "state", "umap1", "umap2"]].to_csv(
        sd / "joint_umap_coordinates.tsv.gz", sep="\t", index=False)

    W, H = 7.09, 9.72                       # 180 x 247 mm, the full-page limit
    sh = st.Sheet(W, H)
    S = side_table(C)
    S.to_csv(sd / "d_side_composition.tsv", sep="\t", index=False)

    # Blocks are allocated from the top, so no two panels can collide.
    # ---- a design, b joint UMAP
    r1h = 1.90
    y1 = H - 0.12 - r1h
    panel_a(sh, C, 0.10, y1, 3.80, r1h)
    sh.panel("a", 0.02, H - 0.12)
    ttl(sh, 0.18, y1 + 1.86, "study design (schematic)")
    panel_b1(sh, C, box, 4.18, y1, 1.84, 1.84)
    sh.panel("b", 4.04, H - 0.12)
    kb = sh.ax(6.08, y1 + 0.26, 0.95, 1.40); blank(kb); kb.set_xlim(0, 1); kb.set_ylim(0, 1)
    for i, state in enumerate(STATES):
        kb.scatter([0.06], [0.95 - i * 0.095], s=9, c=SCOL[state], linewidths=0)
        kb.text(0.15, 0.95 - i * 0.095, SLAB[state], va="center", fontsize=st.FS_MIN, color=st.INK)
    hl0 = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    for i, (lab_, solid) in enumerate((("retained", True), ("rejected", False))):
        kb.add_patch(Rectangle((0.02, 0.12 - i * 0.10), 0.08, 0.065,
                               facecolor=st.RULE if solid else tint(st.RULE),
                               edgecolor=st.RULE, hatch=None if solid else "//////", lw=0))
        kb.text(0.15, 0.152 - i * 0.10, lab_, va="center", fontsize=st.FS_MIN, color=st.INK)
    plt.rcParams["hatch.linewidth"] = hl0
    ttl(sh, 4.18, y1 + 1.86, "joint UMAP, all 51,726 cells")

    # ---- b2, the same UMAP per time point
    b2s = 0.58
    y2 = y1 - 0.13 - 0.13 - b2s
    panel_b2(sh, C, box, 0.34, y2, b2s, 0.10)
    ttl(sh, 0.12, y2 + b2s + 0.15, "one time point at a time; cells of other times in light grey")

    # ---- c retained / rejected per pair and side
    cs = 0.58
    y3top = y2 - 0.12 - 0.14 - 0.12 - cs
    Rt = panel_c(sh, C, box, 0.38, y3top, cs, 0.10)
    Rt.to_csv(sd / "c_rejected_per_pair_side.tsv", sep="\t", index=False)
    sh.panel("c", 0.02, y3top + cs + 0.29)
    ttl(sh, 0.18, y3top + cs + 0.29,
        "retained and rejected cells, every pair \u00d7 side \u00b7 a middle time point carries two independent "
        "gates, never merged")
    y3bot = y3top - (cs + 0.10 + 0.12)
    kc = sh.ax(5.72, y3bot + 0.10, 1.10, 0.46); blank(kc); kc.set_xlim(0, 1); kc.set_ylim(0, 1)
    for i, (c, t) in enumerate(((RET, "retained"), (REJ, "rejected"), (BG, "cell of another time"))):
        kc.scatter([0.06], [0.82 - i * 0.30], s=11, c=c, linewidths=0)
        kc.text(0.17, 0.82 - i * 0.30, t, va="center", fontsize=st.FS_MIN, color=st.INK)

    # ---- d the composition bars with the coupling ribbons
    dh = 1.00
    y4 = y3bot - 0.14 - 0.14 - dh
    panel_bars(sh, C, flows, S, 0.62, y4, 6.15, dh)
    sh.panel("d", 0.02, y4 + dh + 0.14)
    ttl(sh, 0.18, y4 + dh + 0.14,
        "composition of every fitted side, stacked by state \u00b7 solid retained, hatched rejected, % above each "
        "bar \u00b7 ribbon thickness is the transported mass itself, never rescaled per pair")

    # ---- e state x state matrices and two pairs of real links
    dcell = 0.060
    y5 = y4 - 0.22 - 0.16 - 0.16 - 0.92          # d's tick labels, a gap, then e's title
    im_d, Td = panel_d(sh, fits, flows, 0.50, y5 + 0.22, dcell, dcell, 0.14)
    Td.to_csv(sd / "e_state_flows.tsv", sep="\t", index=False)
    nl_open = panel_d_links(sh, C, links, fits, box, 4.82, y5 - 0.02, 0.84, 0.84, "w2-4")
    nl_empty = panel_d_links(sh, C, links, fits, box, 5.72, y5 - 0.02, 0.84, 0.84, "w16-20R")
    sh.panel("e", 0.02, y5 + 1.04)
    ttl(sh, 0.18, y5 + 1.04,
        "state \u2192 state mass, row-normalised \u00b7 rows source, columns target, both in the legend's order "
        "\u00b7 red frame: active mass < 0.10, set before drawing")
    cax = sh.ax(6.68, y5 + 0.30, 0.038, 0.28)
    cb = plt.colorbar(im_d, cax=cax); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=st.FS_MIN, length=1.5, color=st.RULE, labelcolor=st.INK)
    cb.set_label("share of row", fontsize=st.FS_MIN, labelpad=1, color=st.INK)
    kd = sh.ax(6.62, y5 + 0.08, 0.46, 0.12); blank(kd); kd.set_xlim(0, 1); kd.set_ylim(0, 1)
    kd.add_patch(Rectangle((0.0, 0.25), 0.20, 0.5, facecolor=BG, edgecolor="none"))
    kd.text(0.26, 0.5, "no mass", va="center", fontsize=st.FS_MIN, color=st.INK)

    # ---- f markers and programmes
    es = 0.58
    y6 = y5 - 0.14 - 0.14 - 0.16 - es
    Esc, ne = panel_e(sh, C, box, 0.40, y6, es, 0.09, ncol=9)
    Esc.to_csv(sd / "f_panel_scales.tsv", sep="\t", index=False)
    sh.panel("f", 0.02, y6 + es + 0.28)
    ttl(sh, 0.18, y6 + es + 0.28, "marker and programme evidence, same UMAP \u00b7 dark = high \u00b7 each panel "
                                  "has its own 1st\u201399th percentile range, printed in its corner")

    # ---- g hallmark GSEA
    frh = 0.055
    y7 = 0.56
    im_f, Mf, Ff, Gf = panel_f(sh, gsea, 1.25, y7, 0.057, frh, nsets=10)
    Mf.to_csv(sd / "g_gsea_nes.tsv", sep="\t"); Ff.to_csv(sd / "g_gsea_fdr.tsv", sep="\t")
    sh.panel("g", 0.02, y7 + frh * Mf.shape[0] + 0.14)
    ttl(sh, 0.18, y7 + frh * Mf.shape[0] + 0.14,
        "hallmark GSEA, rejected vs retained within one time point, pair side and author cluster \u00b7 "
        "cell level, exploratory: one tumour per time point, so no replicate test exists")
    fx = 1.25 + 0.057 * Mf.shape[1] + 0.12
    fax = sh.ax(fx, y7, 0.040, 0.34)
    cbf = plt.colorbar(im_f, cax=fax); cbf.outline.set_visible(False)
    cbf.ax.tick_params(labelsize=st.FS_MIN, length=1.5, color=st.RULE, labelcolor=st.INK)
    cbf.set_label("NES", fontsize=st.FS_MIN, labelpad=1, color=st.INK)
    sh.text(fx, y7 + 0.44, "dot: FDR < 0.05", fontsize=st.FS_MIN, color=st.INK)
    kg = sh.ax(fx, y7 + 0.52, 0.80, 0.22); blank(kg); kg.set_xlim(0, 1); kg.set_ylim(0, 1)
    for i, (c_, t_) in enumerate(((st.INK, "source side"), (st.NEUTRAL, "target side"))):
        kg.add_patch(Rectangle((0.0, 0.62 - i * 0.44), 0.14, 0.30, facecolor=c_, lw=0))
        kg.text(0.20, 0.77 - i * 0.44, t_, va="center", fontsize=st.FS_MIN, color=st.INK)

    sh.save(out, "Figure4_ltl331", dpi=400)
    json.dump({"version": a.version, "cells": int(len(C)),
               "state_map_source": "Sar et al., bioRxiv 2025.04.25.650369v2; Genome Medicine version unreachable",
               "panel_a_icons": {"generated_by": _CART["generator"], "on": _CART["generated"],
                                 "source_md5": _CART["source_md5"],
                                 "drawn": ["patient_prad", "mouse", "mouse_graft", "patient_nepc"],
                                 "in_asset_unused": []},
               "pairs": {k: {"mnn_gate": "open" if gate_open(fits[k]) else "closed",
                             "active_mass": fits[k]["active_mass"],
                             "source_rejected": fits[k]["dense"]["source_rejected"],
                             "target_rejected": fits[k]["dense"]["target_rejected"]} for k, _, _, _ in PAIRS},
               "links_drawn": {"w2-4": nl_open, "w16-20R": nl_empty}, "e_panels": ne, "gsea_sets_shown": list(Mf.index),
               "gsea_columns": list(Mf.columns)},
              open(out / "figure_provenance.json", "w"), indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()

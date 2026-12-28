"""Zebrafish untreated heart regeneration (Ctrl -> 3 -> 7 -> 30 dpi), application main figure under the frozen
configuration (ranknm512-expected|none|scale|cos|pca50, W_full + symmetric-min MNN gate, ConfidenceOT-UOT M4-E,
eps 0.1, lambda 1, within-side split null, acceptance 0.99, all cells).

Reads ONLY the rerun outputs (no OT fit, no refit, no gate or calibration change):
  results/app_full_20261220/analysis/zebrafish/   (10_application_tables.py zebrafish cells / deg / gsea / links)
  results/app_full_20261220/ot/zebrafish/<unit>/flows_Cell_type.tsv, fit.json
  results/app_full_20261220/summary_all_units.tsv

Panels
  a  design: time points, cells and hearts, the three fitted pairs, rejected fractions per side, calibration flag
  b  joint UMAP (CP10k, log1p, HVG 2000, PCA 50, UMAP 15 / 0.3, seed 0; display only): b1 author cell types;
     b2 retained / rejected per time point and per role (target of the previous pair, source of the next pair);
     b3 OT correspondence: the single largest retained-to-retained coupling entry per source author cell type
  c  c1 composition per time point; c2 transition heatmaps (share of the retained-to-retained mass leaving each
     source display group that lands in each target display group)
  d  fibroblasts: d1 highlight, d2 local crop, d3 retained / rejected per pair and side, d4 marker expression,
     d5 volcano, d6 hallmark GSEA (NES, FDR) and program-score violins
  e  Myelin cells: same framework

Usage: python 20_zebrafish_figure.py --version V1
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
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import Rectangle, FancyArrowPatch  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "lineage_validation" / "app_bio_20261201"))
import nbt_style as st  # noqa: E402

RES = ROOT / "results" / "app_full_20261220"
AN = RES / "analysis" / "zebrafish"
OT = RES / "ot" / "zebrafish"

PAIRS = [("Ctrl-3", "Zebrafish_untreated_Ctrl_to_3dpi", "Ctrl", "3dpi"),
         ("3-7", "Zebrafish_untreated_3dpi_to_7dpi", "3dpi", "7dpi"),
         ("7-30", "Zebrafish_untreated_7dpi_to_30dpi", "7dpi", "30dpi")]
TIMES = ["Ctrl", "3dpi", "7dpi", "30dpi"]
TLAB = {"Ctrl": "Ctrl", "3dpi": "3 dpi", "7dpi": "7 dpi", "30dpi": "30 dpi"}
PLAB = {"Ctrl-3": "Ctrl \u2192 3 dpi", "3-7": "3 \u2192 7 dpi", "7-30": "7 \u2192 30 dpi"}

RET = "#1B2A49"
REJC = "#E7298A"
BG = "#E6E8EA"

FIB_GROUPS = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)",
              "Fibroblasts (const.)", "Fibroblasts (cxcl12a)", "Fibroblasts (cfd)", "other fibroblasts"]
OTHER_GROUPS = ["Epicardium", "Endocardium", "Cardiomyocytes", "Vessels and smooth muscle", "Immune cells",
                "Myelin cells", "other"]
GROUPS = FIB_GROUPS + OTHER_GROUPS
COL = {"Fibroblasts (col11a1a)": "#C0392B", "Fibroblasts (col12a1a)": "#2C6E9B", "Fibroblasts (nppc)": "#7D3C98",
       "Fibroblasts (proliferating)": "#D4A017", "Fibroblasts (const.)": "#4E8A6B", "Fibroblasts (cxcl12a)": "#8FB8A0",
       "Fibroblasts (cfd)": "#A7C4D9", "other fibroblasts": "#C9B79C", "Epicardium": "#B4702A",
       "Endocardium": "#5B5EA6", "Cardiomyocytes": "#D98C8C", "Vessels and smooth muscle": "#9C8F80",
       "Immune cells": "#6F6F6F", "Myelin cells": "#1A8C8C", "other": "#E2D3E6"}
SHORT = {"Fibroblasts (col11a1a)": "col11a1a fib.", "Fibroblasts (col12a1a)": "col12a1a fib.",
         "Fibroblasts (nppc)": "nppc fib.", "Fibroblasts (proliferating)": "prolif. fib.",
         "Fibroblasts (const.)": "const. fib.", "Fibroblasts (cxcl12a)": "cxcl12a fib.",
         "Fibroblasts (cfd)": "cfd fib.", "other fibroblasts": "other fib.", "Epicardium": "epicardium",
         "Endocardium": "endocardium", "Cardiomyocytes": "cardiomyocytes", "Vessels and smooth muscle": "vessels, SMC",
         "Immune cells": "immune", "Myelin cells": "Myelin cells", "other": "neuronal, prolif."}


def group_of(t: str) -> str:
    """Author Cell_type -> display group (same mapping as app_bio_20261201/zf_figure_plot.py)."""
    if t in GROUPS:
        return t
    if t.startswith("Fibroblasts (") or t in ("Valve fibroblasts", "Perivascular cells"):
        return "other fibroblasts"
    for p in ("Epicardium", "Endocardium", "Cardiomyocytes"):
        if t.startswith(p):
            return p
    if t.startswith("Bl.ves.EC") or t == "Smooth muscle cells":
        return "Vessels and smooth muscle"
    if t in ("Macrophages", "Monocytes", "Neutrophils", "T-cells", "B-cells"):
        return "Immune cells"
    if t in ("Neuronal cells", "Proliferating cells"):
        return "other"
    raise SystemExit(f"group_of: unmapped cell type {t!r}")


# --------------------------------------------------------------------------------------------------------- loading
def load():
    hdr = pd.read_csv(AN / "cells.tsv.gz", sep="\t", nrows=0).columns
    keep = [c for c in hdr if not c.startswith("expr__") and not c.startswith("score__HALLMARK")]
    keep += [c for c in hdr if c.startswith("expr__") and c[6:] in GENES_SHOWN]
    keep += [f"score__{s}" for s in PROGRAMS if f"score__{s}" in hdr]
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", usecols=keep, low_memory=False)
    C["group"] = C.Cell_type.map(group_of)
    flows = {k: pd.read_csv(OT / u / "flows_Cell_type.tsv", sep="\t") for k, u, _, _ in PAIRS}
    links = {k: pd.read_csv(AN / f"links_{k}.tsv.gz", sep="\t") for k, _, _, _ in PAIRS}
    summ = pd.read_csv(RES / "summary_all_units.tsv", sep="\t").set_index("unit")
    deg_i = pd.read_csv(AN / "deg_index.tsv", sep="\t")
    gsea = pd.read_csv(AN / "gsea_hallmark.tsv.gz", sep="\t")
    pb = pd.read_csv(AN / "deg_pseudobulk.tsv.gz", sep="\t")
    cj = json.load(open(AN / "cells.json"))
    return C, flows, links, summ, deg_i, gsea, pb, cj


PROGRAMS = ["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
            "HALLMARK_MYC_TARGETS_V1", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_E2F_TARGETS"]
PROG_LAB = {"HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT", "HALLMARK_OXIDATIVE_PHOSPHORYLATION": "OXPHOS",
            "HALLMARK_MYC_TARGETS_V1": "MYC targets V1", "HALLMARK_TNFA_SIGNALING_VIA_NFKB": "TNF\u03b1 via NF-\u03baB",
            "HALLMARK_E2F_TARGETS": "E2F targets"}
FIB_MARKERS = ["col11a1a", "col12a1a", "nppc"]
MYE_MARKERS = ["mbpa", "mpz", "sox10"]
GENES_SHOWN = set(FIB_MARKERS + MYE_MARKERS)

# the focal contrasts: (pair, side, author Cell_type); each is retained vs rejected within ONE time point, pair, side
FIB_CONTRASTS = [("Ctrl-3", "target", "Fibroblasts (col11a1a)"), ("3-7", "source", "Fibroblasts (col11a1a)"),
                 ("3-7", "target", "Fibroblasts (col12a1a)"), ("7-30", "source", "Fibroblasts (col12a1a)"),
                 ("3-7", "target", "Fibroblasts (nppc)"), ("7-30", "source", "Fibroblasts (nppc)")]
MYE_CONTRASTS = [("Ctrl-3", "source", "Myelin cells"), ("Ctrl-3", "target", "Myelin cells"),
                 ("3-7", "source", "Myelin cells"), ("3-7", "target", "Myelin cells"),
                 ("7-30", "source", "Myelin cells"), ("7-30", "target", "Myelin cells")]
MIN_HITS = 3
FIB_VOLCANO = ("7-30", "source", "Fibroblasts (col12a1a)")
MYE_VOLCANO = ("3-7", "target", "Myelin cells")
FIB_VIOLIN = ("7-30", "source", "Fibroblasts (col12a1a)")
MYE_VIOLIN = ("3-7", "target", "Myelin cells")


def time_of(pair, side):
    p = [x for x in PAIRS if x[0] == pair][0]
    return p[2] if side == "source" else p[3]


# ---------------------------------------------------------------------------------------------------------- helpers
def umap_ax(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_aspect("equal", adjustable="datalim")


def scatter(ax, x, y, c, s=0.25, z=1, **kw):
    ax.scatter(x, y, c=c, s=s, lw=0, rasterized=True, zorder=z, **kw)


def bg(ax, C, s=0.15):
    scatter(ax, C.umap1.values, C.umap2.values, BG, s=s, z=0)


def crop(ax, box):
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
    ax.set_aspect("equal", adjustable="box")


def bbox_of(C, mask, pad=0.6, q=(0.02, 0.98)):
    x, y = C.umap1[mask], C.umap2[mask]
    x0, x1 = np.quantile(x, q); y0, y1 = np.quantile(y, q)
    w = max(x1 - x0, y1 - y0) + 2 * pad
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    return (cx - w / 2, cx + w / 2, cy - w / 2, cy + w / 2)


def title(ax, s, **kw):
    ax.set_title(s, fontsize=st.FS_TITLE, color=st.INK, pad=2, loc="left", **kw)


def ital(g):
    return {"fontstyle": "italic"} if any(m in g for m in ("col11a1a", "col12a1a", "nppc", "cxcl12a", "cfd")) else {}


# ------------------------------------------------------------------------------------------------------- panel a
def _bar(ax, x0, y, w, h, frac_rej):
    ax.add_patch(Rectangle((x0, y - h / 2), w * (1 - frac_rej), h, fc=RET, lw=0))
    ax.add_patch(Rectangle((x0 + w * (1 - frac_rej), y - h / 2), w * frac_rej, h, fc=REJC, lw=0))


def panel_a(sh, C, summ, x, y, w, h):
    """Design: four time points (cells, hearts), three fitted pairs; under each pair, as a table aligned to its arrow:
    the rejected share of its source and target cells (bar in the b2 colours), the coupling mass on
    retained x retained over the total coupling mass (fit.json), and the calibration check. Inches inside the panel."""
    ax = sh.ax(x, y, w, h); ax.set_xlim(0, w); ax.set_ylim(0, h); ax.axis("off")
    n = C.groupby("time").size(); hearts = C.groupby("time").replicate.nunique()
    bw, bh, ytop = 0.42, 0.36, h - 0.18
    xs = np.linspace(bw / 2 + 0.03, w - bw / 2 - 0.03, 4)
    for t, xx in zip(TIMES, xs):
        ax.add_patch(Rectangle((xx - bw / 2, ytop - bh), bw, bh, fc="white", ec=st.INK, lw=0.6))
        ax.text(xx, ytop - 0.10, TLAB[t], ha="center", va="center", fontsize=st.FS_TITLE, color=st.INK)
        ax.text(xx, ytop - 0.245, f"{n[t]:,} cells\n{hearts[t]} hearts", ha="center", va="center",
                fontsize=st.FS_MIN, color=st.INK, linespacing=1.2)
    ax.text(xs[0], ytop + 0.06, "uninjured", ha="center", va="bottom", fontsize=st.FS_SUB, color=st.INK)
    ax.plot([xs[1] - bw / 2, xs[3] + bw / 2], [ytop + 0.04] * 2, color=st.INK, lw=0.5)
    ax.text(xs[2], ytop + 0.06, "days after cryoinjury", ha="center", va="bottom", fontsize=st.FS_SUB, color=st.INK)
    ya = ytop - bh / 2
    yh = ytop - bh - 0.14                                   # pair header row
    rows = [yh - 0.19, yh - 0.37, yh - 0.60, yh - 0.84]      # source, target, mass, calibration
    labels = ["source cells", "target cells", "coupling mass:\nretained / all", "held-out acceptance\nreaches 0.99"]
    cols = [0.98, 1.60, 2.22]                               # table columns, each joined to its arrow
    for yy, lab in zip(rows, labels):
        ax.text(0.0, yy, lab, ha="left", va="center", fontsize=st.FS_MIN, color=st.INK, linespacing=1.15)
    for i, (k, u, s, t) in enumerate(PAIRS):
        r = summ.loc[u]
        tot = json.load(open(OT / u / "fit.json"))["total_mass"]
        xa, xb = xs[i] + bw / 2 + 0.015, xs[i + 1] - bw / 2 - 0.015
        ax.add_patch(FancyArrowPatch((xa, ya), (xb, ya), arrowstyle="-|>", mutation_scale=5, lw=0.6, color=st.INK))
        xm = cols[i]
        xc = (xa + xb) / 2
        ax.plot([xc, xc, xm, xm], [ya - 0.03, yh + 0.11, yh + 0.11, yh + 0.07], color=st.INK, lw=0.4,
                ls=(0, (1, 1)))
        ax.text(xm, yh, PLAB[k], ha="center", va="center", fontsize=st.FS_SUB, color=st.INK)
        for yy, f in zip(rows[:2], (r.source_rejected, r.target_rejected)):
            _bar(ax, xm - 0.22, yy, 0.30, 0.075, f)
            ax.text(xm + 0.10, yy, f"{f:.0%}", ha="left", va="center", fontsize=st.FS_MIN, color=st.INK)
        ax.text(xm, rows[2], f"{r.active_mass:.2f} / {tot:.2f}", ha="center", va="center", fontsize=st.FS_MIN,
                color=st.INK)
        ok = bool(r.m4e_inference_valid)
        ax.text(xm, rows[3], "yes" if ok else "no", ha="center", va="center",
                fontsize=st.FS_MIN, color=st.INK, fontstyle="normal" if ok else "italic")
    ax.text(0.0, 0.12, "bars: cells retained (navy) and rejected (magenta); number: % rejected",
            ha="left", va="bottom", fontsize=st.FS_MIN, color=st.INK)


def render_a_only(version):
    out = RES / "figures" / "zebrafish" / "panel_a" / version
    out.mkdir(parents=True, exist_ok=True)
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", usecols=["time", "replicate"])
    summ = pd.read_csv(RES / "summary_all_units.tsv", sep="\t").set_index("unit")
    st.apply()
    sh = st.Sheet(2.60, 2.05)
    panel_a(sh, C, summ, 0.05, 0.05, 2.45, 1.85)
    sh.panel("a", 0.02, 1.90)
    sh.save(out, "panel_a", dpi=600)


# ------------------------------------------------------------------------------------------------------- panel b
def panel_b1(sh, C, x, y, w, h, lx, ly):
    ax = sh.ax(x, y, w, h); umap_ax(ax)
    order = np.random.default_rng(0).permutation(len(C))
    D = C.iloc[order]
    scatter(ax, D.umap1.values, D.umap2.values, D.group.map(COL).values, s=0.18)
    ax.set_title(f"b1  joint UMAP, all {len(C):,} cells, author cell types", fontsize=st.FS_TITLE, color=st.INK,
                 pad=2, loc="left", x=0.0)
    lg = sh.ax(lx, ly, 1.0, h); lg.axis("off"); lg.set_xlim(0, 1); lg.set_ylim(0, 1)
    step = 1 / (len(GROUPS) + 0.5)
    for i, g in enumerate(GROUPS):
        yy = 1 - (i + 0.7) * step
        lg.scatter([0.04], [yy], s=9, c=COL[g], lw=0)
        lg.text(0.12, yy, SHORT[g], va="center", fontsize=st.FS_LEGEND, color=st.INK, **ital(g))
    return ax


def panel_b2(sh, C, x, y, cw, ch, gap):
    """Rows: role of the time point (target of the previous pair / source of the next pair); columns: time."""
    roles = [("target", "as target of previous pair"), ("source", "as source of next pair")]
    axes = []
    for r, (side, lab) in enumerate(roles):
        for j, t in enumerate(TIMES):
            ax = sh.ax(x + j * (cw + gap), y + (1 - r) * (ch + 0.16), cw, ch); umap_ax(ax); axes.append(ax)
            pr = [p for p in PAIRS if (p[3] == t if side == "target" else p[2] == t)]
            bg(ax, C, s=0.08)
            if j == 0:
                ax.text(-0.06, 0.5, lab.replace(" of ", "\nof "), transform=ax.transAxes, rotation=90, ha="right",
                        va="center", fontsize=st.FS_SUB, color=st.INK)
            if r == 0:
                ax.set_title(TLAB[t], fontsize=st.FS_TITLE, color=st.INK, pad=2)
            if not pr:
                ax.text(0.5, 0.5, "no pair", transform=ax.transAxes, ha="center", va="center",
                        fontsize=st.FS_SUB, color=st.INK)
                continue
            k = pr[0][0]
            D = C[C.time == t]
            col = f"retained__{k}__{side}"
            ret = D[col].astype(bool).values
            scatter(ax, D.umap1.values[ret], D.umap2.values[ret], RET, s=0.12, z=1)
            scatter(ax, D.umap1.values[~ret], D.umap2.values[~ret], REJC, s=0.12, z=2)
            ax.text(0.5, -0.02, f"{(~ret).mean():.0%} rejected", transform=ax.transAxes, ha="center",
                    fontsize=st.FS_SUB, color=st.INK, va="top")
    return axes


def panel_b3(sh, C, links, x, y, w, h, gap):
    pos = C.set_index("cell_id")[["umap1", "umap2"]]
    axes = []
    for i, (k, u, s, t) in enumerate(PAIRS):
        ax = sh.ax(x + i * (w + gap), y, w, h); umap_ax(ax); axes.append(ax)
        bg(ax, C, s=0.08)
        L = links[k]
        L = L[L.rule.str.startswith("20 largest")].sort_values("mass", ascending=False)
        L = L.drop_duplicates("source_label")           # the single largest entry per source author cell type
        a = pos.loc[L.source_id].values; b = pos.loc[L.target_id].values
        cols = [COL[group_of(g)] for g in L.source_label]
        ax.add_collection(LineCollection(np.stack([a, b], 1), colors=cols, lw=0.45, alpha=0.9, zorder=3))
        ax.scatter(a[:, 0], a[:, 1], s=3, c=cols, lw=0, zorder=4)
        ax.scatter(b[:, 0], b[:, 1], s=4, facecolors="white", edgecolors=cols, lw=0.4, zorder=4)
        ax.set_title(f"{PLAB[k]}: {len(L)} links", fontsize=st.FS_TITLE, color=st.INK, pad=2)
    return axes


# ------------------------------------------------------------------------------------------------------- panel c
def panel_c1(sh, C, x, y, w, h):
    ax = sh.ax(x, y, w, h)
    comp = pd.crosstab(C.time, C.group, normalize="index").reindex(index=TIMES, columns=GROUPS).fillna(0)
    left = np.zeros(len(TIMES))
    for g in GROUPS:
        ax.barh(range(len(TIMES)), comp[g].values, left=left, color=COL[g], height=0.72, lw=0)
        left += comp[g].values
    ax.set_yticks(range(len(TIMES))); ax.set_yticklabels([TLAB[t] for t in TIMES]); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xlabel("fraction of cells", fontsize=st.FS_AXLAB)
    st.tidy(ax)
    title(ax, "composition")
    return ax


def flow_matrix(F):
    F = F[F.support == "active"].copy()
    F["sg"] = F.source_group.map(group_of); F["tg"] = F.target_group.map(group_of)
    M = F.pivot_table(index="sg", columns="tg", values="mass", aggfunc="sum").reindex(index=GROUPS, columns=GROUPS)
    M = M.fillna(0)
    return M.div(M.sum(1).replace(0, np.nan), axis=0)


CMAP = LinearSegmentedColormap.from_list("seq", ["#FFFFFF", "#9FB7CC", "#2C6E9B", "#12304A"])


def panel_c2(sh, flows, x, y, w, h, gap):
    axes = []
    for i, (k, u, s, t) in enumerate(PAIRS):
        ax = sh.ax(x + i * (w + gap), y, w, h); axes.append(ax)
        M = flow_matrix(flows[k])
        im = ax.imshow(M.values, cmap=CMAP, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
        ax.set_xticks(range(len(GROUPS))); ax.set_yticks(range(len(GROUPS)))
        ax.set_xticklabels([SHORT[g] for g in GROUPS], rotation=90, fontsize=st.FS_MIN)
        ax.set_yticklabels([SHORT[g] for g in GROUPS] if i == 0 else [], fontsize=st.FS_MIN)
        for tl, g in zip(ax.get_xticklabels(), GROUPS):
            tl.set_color(COL[g] if g not in ("other", "Fibroblasts (cfd)", "Fibroblasts (cxcl12a)", "other fibroblasts") else st.INK)
        ax.tick_params(length=0, pad=1)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(f"{PLAB[k]}", fontsize=st.FS_TITLE, color=st.INK, pad=2)
        if i == 0:
            ax.set_ylabel("source group", fontsize=st.FS_SUB, labelpad=1)
    return axes, im


# ------------------------------------------------------------------------------------------------- panels d and e
def side_label(pair, side, short=False):
    t = time_of(pair, side)
    if short:
        return f"{TLAB[t]} {'src' if side == 'source' else 'tgt'}, {PLAB[pair]}"
    return f"{TLAB[t]}, {'source' if side == 'source' else 'target'} of {PLAB[pair]}"


def story_top(sh, C, mask, name, legend_groups, x0, y0, tag, boxmask=None, q=(0.02, 0.98)):
    """Sub-row 1: highlight on the global UMAP, local zoom, retained / rejected per pair and side (2 x 3)."""
    box = bbox_of(C, mask if boxmask is None else boxmask, q=q)
    D = C[mask]
    s1 = 0.86
    ax = sh.ax(x0, y0, s1, s1); umap_ax(ax); bg(ax, C, s=0.06)
    scatter(ax, D.umap1.values, D.umap2.values, D.group.map(COL).values, s=0.10, z=2)
    ax.add_patch(Rectangle((box[0], box[2]), box[1] - box[0], box[3] - box[2], fill=False, ec=st.INK, lw=0.5,
                           ls=(0, (2, 1.5)), zorder=5))
    title(ax, f"{tag}1  {name} ({len(D):,})")
    ax = sh.ax(x0 + s1 + 0.06, y0, s1, s1); umap_ax(ax); bg(ax, C, s=0.4)
    scatter(ax, D.umap1.values, D.umap2.values, D.group.map(COL).values, s=0.45, z=2)
    crop(ax, box)
    title(ax, f"{tag}2  zoom, colours as b1")
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linestyle((0, (2, 1.5))); sp.set_linewidth(0.5); sp.set_color(st.INK)
    cw, g = 0.40, 0.035
    x3 = x0 + 2 * s1 + 0.27
    for r, side in enumerate(["target", "source"]):
        for j, (k, u, s, t) in enumerate(PAIRS):
            tt = t if side == "target" else s
            ax = sh.ax(x3 + j * (cw + g), y0 + (1 - r) * (cw + 0.10), cw, cw); umap_ax(ax)
            E = C[C.time == tt]
            scatter(ax, E.umap1.values, E.umap2.values, BG, s=0.35, z=0)
            Dm = E[mask.loc[E.index]]
            ret = Dm[f"retained__{k}__{side}"].astype(bool).values
            scatter(ax, Dm.umap1.values[ret], Dm.umap2.values[ret], RET, s=0.45, z=1)
            scatter(ax, Dm.umap1.values[~ret], Dm.umap2.values[~ret], REJC, s=0.45, z=2)
            crop(ax, box)
            for sp in ax.spines.values():
                sp.set_visible(True); sp.set_linewidth(0.3); sp.set_color(st.NEUTRAL)
            ax.text(0.5, -0.02, f"{(~ret).sum():,}/{len(ret):,}", transform=ax.transAxes,
                    fontsize=st.FS_MIN, color=st.INK, va="top", ha="center")
            if r == 0:
                ax.set_title(PLAB[k], fontsize=st.FS_MIN, color=st.INK, pad=1.5)
            if j == 0:
                ax.text(-0.06, 0.5, "target" if side == "target" else "source", transform=ax.transAxes,
                        rotation=90, ha="right", va="center", fontsize=st.FS_MIN, color=st.INK)
    sh.text(x3 - 0.16, y0 + 2 * cw + 0.10 + 0.13, f"{tag}3  rejected / all cells of the type",
            fontsize=st.FS_TITLE, color=st.INK)
    return box


def markers_row(sh, C, box, genes, x0, y0, s, tag):
    for i, gname in enumerate(genes):
        ax = sh.ax(x0 + i * (s + 0.04), y0, s, s); umap_ax(ax)
        v = C[f"expr__{gname}"].values
        inside = ((C.umap1 >= box[0]) & (C.umap1 <= box[1]) & (C.umap2 >= box[2]) & (C.umap2 <= box[3])).values
        o = np.argsort(v)
        vmax = np.quantile(v[inside & (v > 0)], 0.99) if (inside & (v > 0)).any() else 1
        ax.scatter(C.umap1.values[o], C.umap2.values[o], c=v[o], s=0.4, lw=0, cmap=CMAP, rasterized=True,
                   vmin=0, vmax=vmax)
        crop(ax, box)
        for sp in ax.spines.values():
            sp.set_visible(True); sp.set_linewidth(0.3); sp.set_color(st.NEUTRAL)
        ax.set_title(gname, fontsize=st.FS_MIN, color=st.INK, pad=1.5, fontstyle="italic")
    sh.text(x0 - 0.02, y0 + s + 0.14, f"{tag}4  markers, log1p CP10k (0 to 99th pct.)", fontsize=st.FS_TITLE,
            color=st.INK)


def volcano(sh, pb, contrast, x, y, w, h, tag, info_y=1.0):
    pair, side, val = contrast
    d = pb[(pb.pair == pair) & (pb.side == side) & (pb.value == val) & (pb.label == "Cell_type")]
    d = d.dropna(subset=["p_bh", "log2fc"])
    ax = sh.ax(x, y, w, h); st.tidy(ax)
    yv = -np.log10(d.p_bh.clip(lower=1e-300))
    sig = d.p_bh < 0.05
    up = sig & (d.log2fc > 0); dn = sig & (d.log2fc < 0)
    ax.scatter(d.log2fc[~sig], yv[~sig], s=1.0, c=st.NEUTRAL, lw=0, rasterized=True)
    ax.scatter(d.log2fc[up], yv[up], s=1.4, c=REJC, lw=0, rasterized=True)
    ax.scatter(d.log2fc[dn], yv[dn], s=1.4, c=RET, lw=0, rasterized=True)
    ax.axhline(-np.log10(0.05), **st.REF_KW)
    ymax = float(yv.max()) if len(yv) else 1.0
    for part, sgn in ((d[up].nsmallest(3, "p_bh"), 1), (d[dn].nsmallest(3, "p_bh"), -1)):
        last = None
        for _, r in part.iterrows():
            yy = -np.log10(max(r.p_bh, 1e-300))
            ty = yy if last is None else min(yy, last - 0.11 * ymax)
            last = ty
            ax.annotate(r.gene, (r.log2fc, yy), xytext=(r.log2fc + sgn * 0.35, ty),
                        fontsize=st.FS_MIN, color=st.INK, fontstyle="italic", va="center",
                        ha="left" if sgn > 0 else "right",
                        arrowprops=dict(arrowstyle="-", lw=0.3, color=st.INK, shrinkA=0.5, shrinkB=0.5,
                                        relpos=(0, 0.5) if sgn > 0 else (1, 0.5)))
    ax.set_xlabel("log2 FC, rejected / retained", fontsize=st.FS_AXLAB, labelpad=1)
    ax.set_ylabel("\u2212log10 FDR", fontsize=st.FS_AXLAB, labelpad=1)
    reps = int(d.replicates_used.iloc[0]) if len(d) else 0
    title(ax, f"{tag}5  {SHORT.get(val, val)}, {side_label(pair, side, True)}")
    ax.text(1.0, info_y, f"{reps} hearts\n{int(up.sum())} up, {int(dn.sum())} down", transform=ax.transAxes,
            fontsize=st.FS_MIN, color=st.INK, va="top", ha="right")
    lo, hi = ax.get_xlim(); ax.set_xlim(lo - 0.25 * (hi - lo), hi)
    ax.set_ylim(top=ax.get_ylim()[1] * 1.12)
    return ax


def gsea_rows(gsea, contrasts):
    rows = []
    for (pair, side, val) in contrasts:
        g = gsea[(gsea.pair == pair) & (gsea.side == side) & (gsea.value == val) & (gsea.label == "Cell_type")]
        lvl = "replicates" if (g.level == "replicates").any() else "cells"
        rows.append(((pair, side, val, lvl), g[g.level == lvl].set_index("Term")))
    return rows


def gsea_matrix(sh, rows, terms, x, y, cw, rh, tag, show_terms=True):
    """Terms as columns, contrasts as rows. Filled = FDR < 0.05; size = |NES|; colour = sign."""
    w, h = cw * len(terms), rh * len(rows)
    ax = sh.ax(x, y, w, h)
    for i, (key, g) in enumerate(rows):
        for j, t in enumerate(terms):
            if t not in g.index:
                continue
            n, f = g.loc[t, "NES"], g.loc[t, "fdr"]
            c = REJC if n > 0 else RET
            ax.scatter(j, i, s=(abs(n) * 2.2) ** 1.6, c=c if f < 0.05 else "white", edgecolors=c, lw=0.45)
    ax.set_xlim(-0.6, len(terms) - 0.4); ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{SHORT.get(v, v)}, {side_label(p, s, True)}{'' if l == 'replicates' else ' (cells)'}"
                        for (p, s, v, l), _ in rows], fontsize=st.FS_MIN)
    ax.set_xticks(range(len(terms)))
    ax.set_xticklabels([TERM_LAB(t) for t in terms] if show_terms else [], rotation=90, fontsize=st.FS_MIN)
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=1)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for j in range(len(terms)):
        ax.axvline(j, color=st.GUIDE, lw=0.3, zorder=0)
    return ax


def TERM_LAB(t):
    t = t.replace("HALLMARK_", "").replace("_", " ").lower()
    rep = {"epithelial mesenchymal transition": "EMT", "oxidative phosphorylation": "OXPHOS",
           "tnfa signaling via nfkb": "TNF\u03b1 via NF-\u03baB", "myc targets v1": "MYC targets V1",
           "myc targets v2": "MYC targets V2", "e2f targets": "E2F targets", "g2m checkpoint": "G2M checkpoint",
           "il6 jak stat3 signaling": "IL6-JAK-STAT3", "il2 stat5 signaling": "IL2-STAT5", "p53 pathway": "p53 pathway",
           "kras signaling dn": "KRAS down", "kras signaling up": "KRAS up", "mtorc1 signaling": "mTORC1",
           "uv response up": "UV response up", "uv response dn": "UV response down",
           "interferon gamma response": "IFN\u03b3 response", "interferon alpha response": "IFN\u03b1 response",
           "reactive oxygen species pathway": "ROS pathway", "tgf beta signaling": "TGF\u03b2 signaling",
           "unfolded protein response": "UPR", "estrogen response early": "estrogen early",
           "estrogen response late": "estrogen late", "inflammatory response": "inflammatory"}
    return rep.get(t, t)


def violins(sh, C, contrast, progs, x, y, w, h, tag):
    pair, side, val = contrast
    t = time_of(pair, side)
    D = C[(C.time == t) & (C.Cell_type == val)]
    ret = D[f"retained__{pair}__{side}"].astype(bool)
    ax = sh.ax(x, y, w, h); st.tidy(ax)
    for i, p in enumerate(progs):
        for j, (m, c) in enumerate([(ret, RET), (~ret, REJC)]):
            v = D.loc[m, f"score__{p}"].values
            if len(v) < 3:
                continue
            parts = ax.violinplot([v], positions=[i * 2.5 + j], widths=0.9, showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(c); b.set_edgecolor(c); b.set_alpha(0.55); b.set_linewidth(0.4)
            ax.plot([i * 2.5 + j - 0.3, i * 2.5 + j + 0.3], [np.median(v)] * 2, color=c, lw=0.8)
    ax.set_xticks([i * 2.5 + 0.5 for i in range(len(progs))])
    ax.set_xticklabels([TERM_LAB(p).replace(" targets", "").replace(" via NF-\u03baB", "") for p in progs],
                       fontsize=st.FS_MIN)
    ax.tick_params(axis="x", pad=1)
    ax.set_ylabel("score_genes", fontsize=st.FS_AXLAB, labelpad=1)
    title(ax, f"{tag}6  {SHORT.get(val, val)}, {side_label(pair, side, True)}")
    ax.text(1.0, 1.0, f"{int(ret.sum()):,} ret., {int((~ret).sum()):,} rej.", transform=ax.transAxes,
            fontsize=st.FS_MIN, color=st.INK, va="top", ha="right")
    return ax


def _dot(ax, x, y, c, s=9, open_=False, lw=0.5):
    ax.scatter([x], [y], s=s, c="white" if open_ else c, edgecolors=c, lw=lw if open_ else 0)


def _txt(ax, x, y, t, **kw):
    ax.text(x, y, t, va="center", fontsize=st.FS_LEGEND, color=st.INK, **kw)


def keys_row(sh, x, y):
    """The merged key for b2, d and e (two rows). Every encoding drawn in those panels is named here once."""
    ax = sh.ax(x, y, 7.05, 0.34); ax.axis("off"); ax.set_xlim(0, 7.05); ax.set_ylim(0, 2)
    # row 1: cells, zoom box, expression ramp, violin median
    y1 = 1.5
    _txt(ax, 0.0, y1, "d, e: retained / rejected / other cells coloured as in b2")
    ax.add_patch(Rectangle((2.55, y1 - 0.28), 0.16, 0.56, fill=False, ec=st.INK, lw=0.5, ls=(0, (2, 1.5))))
    _txt(ax, 2.76, y1, "area shown in d2\u2013d4, e2\u2013e4")
    for i, f in enumerate(np.linspace(0, 1, 12)):
        ax.add_patch(Rectangle((4.18 + i * 0.03, y1 - 0.28), 0.03, 0.56, fc=CMAP(f), lw=0))
    _txt(ax, 4.12, y1, "0", ha="right")
    _txt(ax, 4.56, y1, "99th percentile, log1p CP10k (d4, e4)")
    ax.plot([6.30, 6.45], [y1, y1], color=st.INK, lw=0.8); _txt(ax, 6.50, y1, "median (violins)")
    # row 2: volcano and GSEA
    y2 = 0.45
    _txt(ax, 0.0, y2, "d5, e5:")
    _dot(ax, 0.40, y2, REJC, s=5); _txt(ax, 0.45, y2, "higher in rejected")
    _dot(ax, 1.20, y2, RET, s=5); _txt(ax, 1.25, y2, "higher in retained")
    _dot(ax, 2.00, y2, st.NEUTRAL, s=5); _txt(ax, 2.05, y2, "FDR \u2265 0.05")
    ax.plot([2.60, 2.78], [y2, y2], **st.REF_KW); _txt(ax, 2.82, y2, "FDR 0.05")
    x0 = 3.30
    _txt(ax, x0, y2, "d6, e6:")
    for i, n in enumerate([1.5, 2.0, 2.5]):
        ax.scatter([x0 + 0.38 + i * 0.24], [y2], s=(n * 2.2) ** 1.6, c="white", lw=0.45, edgecolors=st.INK)
        _txt(ax, x0 + 0.44 + i * 0.24, y2, f"{n}")
    _txt(ax, x0 + 1.10, y2, "|NES|;")
    _dot(ax, x0 + 1.40, y2, REJC, s=12); _txt(ax, x0 + 1.46, y2, "NES > 0, higher in rejected;")
    _dot(ax, x0 + 2.55, y2, RET, s=12); _txt(ax, x0 + 2.61, y2, "NES < 0;")
    _dot(ax, x0 + 3.00, y2, st.INK, s=12, open_=True); _txt(ax, x0 + 3.06, y2, "FDR \u2265 0.05")


def b3_key(sh, x, y):
    ax = sh.ax(x, y, 3.5, 0.12); ax.axis("off"); ax.set_xlim(0, 3.5); ax.set_ylim(0, 1)
    c = COL["Fibroblasts (col11a1a)"]
    ax.plot([0.02, 0.30], [0.5, 0.5], color=c, lw=0.45)
    ax.scatter([0.02], [0.5], s=3, c=c, lw=0); ax.scatter([0.30], [0.5], s=4, facecolors="white", edgecolors=c, lw=0.4)
    _txt(ax, 0.36, 0.5, "filled: source cell, open: its target cell; colour: source cell type (b1)")


# ---------------------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    ap.add_argument("--only-a", action="store_true")
    a = ap.parse_args()
    if a.only_a:
        render_a_only(a.version); return
    out = RES / "figures" / "zebrafish" / a.version
    out.mkdir(parents=True, exist_ok=True)
    C, flows, links, summ, deg_i, gsea, pb, cj = load()
    assert len(C) == cj["cells"] == 140379, len(C)
    st.apply()
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    # row 1: a design, b1 joint UMAP + legend
    y1 = H - 2.10
    panel_a(sh, C, summ, 0.05, y1 + 0.05, 2.45, 1.85)
    sh.panel("a", 0.02, H - 0.15)
    panel_b1(sh, C, 2.75, y1, 2.0, 1.92, 4.95, y1 + 0.02)
    sh.panel("b", 2.58, H - 0.15)
    # row 2: b2, b3
    y2 = y1 - 1.86
    panel_b2(sh, C, 0.40, y2 + 0.10, 0.70, 0.70, 0.05)
    sh.text(0.20, y2 + 1.84, "b2  ConfidenceOT call per pair and side", fontsize=st.FS_TITLE, color=st.INK)
    kb = sh.ax(2.05, y2 + 1.80, 1.55, 0.12); kb.axis("off"); kb.set_xlim(0, 1.55); kb.set_ylim(0, 1)
    for xx, c, t in ((0.02, RET, "retained"), (0.50, REJC, "rejected"), (0.98, BG, "other cells")):
        _dot(kb, xx, 0.5, c, s=10); _txt(kb, xx + 0.05, 0.5, t)
    panel_b3(sh, C, links, 3.65, y2 + 0.32, 1.13, 1.13, 0.05)
    sh.text(3.62, y2 + 1.84, "b3  OT correspondence: largest retained\u2192retained entry per source cell type",
            fontsize=st.FS_TITLE, color=st.INK)
    # row 3: c composition + transition heatmaps
    y3 = y2 - 1.58
    panel_c1(sh, C, 0.40, y3 + 0.62, 1.05, 0.80)
    _, im = panel_c2(sh, flows, 2.30, y3 + 0.55, 1.0, 1.0, 0.18)
    cax = sh.ax(5.95, y3 + 0.62, 0.05, 0.80)
    cb = plt.colorbar(im, cax=cax); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=st.FS_MIN, length=1.5)
    cb.set_label("share of the source group's\nretained\u2192retained mass", fontsize=st.FS_MIN)
    sh.panel("c", 0.02, y3 + 1.66)
    sh.text(3.85, y3 - 0.06, "target group (columns), source group (rows)", fontsize=st.FS_SUB, color=st.INK, ha="center")
    # rows 4-6: d (left half) and e (right half)
    fib_mask = C.group.isin(FIB_GROUPS)
    mye_mask = C.Cell_type.eq("Myelin cells")
    rows_f = gsea_rows(gsea, FIB_CONTRASTS); rows_m = gsea_rows(gsea, MYE_CONTRASTS)
    allrows = rows_f + rows_m
    hits = pd.Series(0, dtype=int)
    for _, g in allrows:
        hits = hits.add((g.fdr < 0.05).astype(int), fill_value=0)
    terms = list(hits[hits >= MIN_HITS].index)
    order = np.argsort([-np.nanmean([g.NES.get(t, np.nan) for _, g in allrows]) for t in terms])
    terms = [terms[i] for i in order]
    y4 = y3 - 1.24
    sh.panel("d", 0.02, y4 + 1.12)
    story_top(sh, C, fib_mask, "fibroblasts", ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)"],
              0.12, y4, "d", boxmask=C.group.isin(FIB_GROUPS[:7]))
    sh.panel("e", 3.66, y4 + 1.12)
    story_top(sh, C, mye_mask, "Myelin cells", None, 3.76, y4, "e", q=(0.10, 0.90))
    y5 = y4 - 0.88
    box_f = bbox_of(C, C.group.isin(FIB_GROUPS[:7])); box_m = bbox_of(C, mye_mask, q=(0.10, 0.90))
    markers_row(sh, C, box_f, FIB_MARKERS, 0.12, y5 + 0.05, 0.55, "d")
    volcano(sh, pb, FIB_VOLCANO, 2.15, y5 + 0.14, 1.30, 0.55, "d")
    markers_row(sh, C, box_m, MYE_MARKERS, 3.76, y5 + 0.05, 0.55, "e")
    volcano(sh, pb, MYE_VOLCANO, 5.80, y5 + 0.14, 1.30, 0.55, "e", info_y=0.62)
    y6 = 0.42
    progs = ["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
             "HALLMARK_MYC_TARGETS_V1", "HALLMARK_TNFA_SIGNALING_VIA_NFKB"]
    cw = 0.085
    gsea_matrix(sh, allrows, terms, 1.55, y6, cw, 0.08, "d")
    sh.text(0.05, y6 + 12 * 0.08 + 0.55, "d6, e6  hallmark GSEA,\nrejected vs retained", fontsize=st.FS_TITLE,
            color=st.INK, va="top", linespacing=1.3)
    sh.text(0.05, y6 + 12 * 0.08 + 0.30, f"sets with FDR < 0.05 in \u2265 {MIN_HITS} of 12 rows;\n"
            "rows: heart-level pseudobulk ranking,\n(cells) = cell-level, exploratory;\nblank: < 15 genes of the set ranked, not tested", fontsize=st.FS_MIN,
            color=st.INK, va="top", linespacing=1.25)
    xv = 1.55 + cw * len(terms) + 0.45
    violins(sh, C, FIB_VIOLIN, progs, xv, y6 + 0.88, 7.10 - xv, 0.46, "d")
    violins(sh, C, MYE_VIOLIN, progs, xv, y6 + 0.12, 7.10 - xv, 0.46, "e")
    keys_row(sh, 0.08, 0.01)
    b3_key(sh, 3.65, y2 + 0.16)
    # source data of every panel (the full DEG / GSEA / flow tables stay in analysis/zebrafish/)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)
    pd.crosstab(C.time, C.group).reindex(index=TIMES, columns=GROUPS).to_csv(sd / "c1_composition_cells.tsv", sep="\t")
    pd.concat({k: flow_matrix(flows[k]) for k, _, _, _ in PAIRS}, names=["pair", "source_group"]).to_csv(
        sd / "c2_transition_share_active.tsv", sep="\t")
    pd.concat([links[k][links[k].rule.str.startswith("20 largest")].sort_values("mass", ascending=False)
               .drop_duplicates("source_label") for k, _, _, _ in PAIRS]).to_csv(sd / "b3_links_drawn.tsv", sep="\t",
                                                                                 index=False)
    rej = []
    for k, u, s_, t_ in PAIRS:
        for side, tt in (("source", s_), ("target", t_)):
            D = C[C.time == tt]
            g = D.groupby("Cell_type")[f"retained__{k}__{side}"].agg(cells="size", retained="sum")
            rej.append(g.assign(pair=k, side=side, time=tt, rejected=lambda x: x.cells - x.retained).reset_index())
    pd.concat(rej).to_csv(sd / "b2_d3_e3_rejected_by_cell_type.tsv", sep="\t", index=False)
    pd.concat([g.reset_index().assign(pair=p, side=s_, value=v, level=l) for (p, s_, v, l), g in allrows]).to_csv(
        sd / "d6_e6_gsea_rows_shown_all_terms.tsv", sep="\t", index=False)
    pd.Series(terms, name="term_shown").to_csv(sd / "d6_e6_terms_shown.tsv", sep="\t", index=False)
    print("terms", len(terms))
    sh.save(out, "Figure3_zebrafish", dpi=400)


if __name__ == "__main__":
    main()

"""Franca et al. 2024 HGSOC PDX (GSE247690): the application figure.

    python 11_franca_pdx_figure.py --analysis <dir with franca_per/ franca_res/ franca_biology/> --out <dir>
                                   [--only a b c] [--version V5] [--tables]

Inputs are the tables written by 10_application_tables.py and 12_franca_pdx_biology.py from TACC job 1284916.
Nothing is recomputed, no fit is re-run, no preprocessing is changed, no gate is altered and no sample is excluded.

Main figure (biology):       a design | b persistence views | c persistence rejection, BOTH sides
                             d resistance views | e resistance rejection, BOTH sides | f the cluster-9 chain
Supplementary (diagnostics): MNN correction gate, transported mass, the sample / replicate split of the
                             persistence rejection, and the three between-dose pairs.

Cell identity in this dataset. The deposit is a PDX of one human tumour: CellRanger ran in multi-species mode and
only the cells assigned to human were kept, so there is no immune or stromal compartment and no cell-type axis -
every cell is a malignant epithelial tumour cell. The only identity axis the authors provide is transcriptional
state, their Seurat clusters, and those are numbered BY DECREASING VEHICLE FREQUENCY (pdx_per.R line 503,
pdx_adapt.R line 216): persistence 0 -> 4, resistance 5 -> 9. Cluster 9 holds no vehicle cell at all. That ordering
is the authors', and panel f uses it as the baseline the gate has to beat.

The two gates are different objects and are keyed separately:
  MNN correction gate   a property of the PAIR: open = ref > dis and obs > dis. Open applies the local-MNN
                        displacement before the cost is built; closed moves nothing. It rejects no cell.
  binary rejection gate a property of each CELL, from the ConfidenceOT-UOT fit against the within-side split null
                        at acceptance 0.99. Every "rejected" count and overlay here is this gate.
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
from matplotlib.patches import Circle, Ellipse, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "app_bio_20261201"))
import nbt_style as S  # noqa: E402

# ------------------------------------------------------------------ encodings, each keyed once
PER_ORDER = ["per_V", "per_D1", "per_D2", "per_D3", "per_D4"]
RES_ORDER = ["res_V", "res_R1", "res_R3V", "res_R3"]
PER_NAME = {"per_V": "Vehicle", "per_D1": "0.13", "per_D2": "0.23", "per_D3": "0.33", "per_D4": "0.66"}
RES_NAME = {"res_V": "V (P1)", "res_R1": "R1 (P1)", "res_R3V": "R3.V (P3)", "res_R3": "R3 (P3)"}
PER_COL = {"per_V": "#3C6E9E", "per_D1": "#8FB2C6", "per_D2": "#D9B48A",
           "per_D3": "#C0803C", "per_D4": "#A24A28"}
RES_COL = {"res_V": "#3C6E9E", "res_R1": "#C0803C", "res_R3V": "#4E8A6B", "res_R3": "#A24A28"}

RETAINED, REJECTED, NOCALL = "#5F666B", "#C0392B", "#E3E6E8"
CL_COL = {"0": "#3F3A6E", "1": "#7A6FB5", "2": "#1F6F6F", "3": "#6FBFA8", "4": "#A05FA8",
          "5": "#3F3A6E", "6": "#7A6FB5", "7": "#1F6F6F", "8": "#6FBFA8", "9": "#A05FA8",
          "non_G1": "#D4D8DB"}
G1_COL = {True: "#37536B", False: "#C9A227"}
SAMPLE_COL = ["#3C6E9E", "#8FB2C6", "#C0803C", "#D9B48A", "#4E8A6B", "#8FC4A8",
              "#A24A28", "#C98B70", "#7A6FB5", "#B6AEDC"]

PER_PAIRS = ["V-D1", "V-D2", "V-D3", "V-D4", "D1-D2", "D2-D3", "D3-D4"]
PER_MAIN = ["V-D1", "V-D2", "V-D3", "V-D4"]
PER_AUX = ["D1-D2", "D2-D3", "D3-D4"]
RES_PAIRS = ["V-R1", "V-R3", "R1-R3", "R3V-R3"]
PAIR_SIDE_COND = {
    "V-D1": ("per_V", "per_D1"), "V-D2": ("per_V", "per_D2"), "V-D3": ("per_V", "per_D3"),
    "V-D4": ("per_V", "per_D4"), "D1-D2": ("per_D1", "per_D2"), "D2-D3": ("per_D2", "per_D3"),
    "D3-D4": ("per_D3", "per_D4"),
    "V-R1": ("res_V", "res_R1"), "V-R3": ("res_V", "res_R3"), "R1-R3": ("res_R1", "res_R3"),
    "R3V-R3": ("res_R3V", "res_R3"),
}
REP1 = {"V1", "D1.1", "D2.1", "D3.1", "D4.1"}

# From the fits of job 1284916 (02_ot.py fit.json). Diagnostics; the main figure does not draw them.
GATE = {"V-D1": (0.4425, 0.9739, 0.1906, True), "V-D2": (0.2521, 0.9694, 0.1860, True),
        "V-D3": (0.2435, 0.9656, 0.2074, True), "V-D4": (0.1938, 0.9694, 0.1876, True),
        "D1-D2": (0.5114, 0.9852, 0.2021, True), "D2-D3": (0.8215, 0.9910, 0.4423, True),
        "D3-D4": (0.8136, 0.9949, 0.3159, True),
        "V-R1": (0.1140, 0.9790, 0.3000, False), "V-R3": (0.0890, 0.9830, 0.2700, False),
        "R1-R3": (0.0250, 0.9890, 0.3750, False), "R3V-R3": (0.5760, 0.9830, 0.1980, True)}
MASS = {"V-D1": (0.5195, 0.7340), "V-D2": (0.2647, 0.7221), "V-D3": (0.4286, 0.7233),
        "V-D4": (0.3159, 0.7299), "D1-D2": (0.4237, 0.7220), "D2-D3": (0.6241, 0.7100),
        "D3-D4": (0.6070, 0.7214), "V-R1": (0.0050, 0.7497), "V-R3": (0.0046, 0.7674),
        "R1-R3": (0.0057, 0.7740), "R3V-R3": (0.4952, 0.7425)}
M4E_INFERENCE_VALID = {"V-D1": False, "V-D2": True, "V-D3": True, "V-D4": True, "D1-D2": False,
                       "D2-D3": True, "D3-D4": False, "V-R1": True, "V-R3": False,
                       "R1-R3": True, "R3V-R3": True}

DS = {
    "per": dict(key="franca_per", short="Persistence", order=PER_ORDER, col=PER_COL, name=PER_NAME,
                pairs=PER_PAIRS, clusters=["0", "1", "2", "3", "4"], vehicle="per_V"),
    "res": dict(key="franca_res", short="Resistance", order=RES_ORDER, col=RES_COL, name=RES_NAME,
                pairs=RES_PAIRS, clusters=["5", "6", "7", "8", "9"], vehicle="res_V"),
}


# ------------------------------------------------------------------ loading
def load(a):
    out = {}
    for k, cfg in DS.items():
        d = a.analysis / cfg["key"]
        c = pd.read_csv(d / "cells.tsv.gz", sep="\t", low_memory=False)
        c["author_cluster"] = c["author_cluster"].astype(str)
        c["rep"] = np.where(c["sample"].isin(REP1), "replicate 1", "replicate 2")
        out[k] = dict(cells=c, gates=pd.read_csv(d / "gates_per_side.tsv", sep="\t"),
                      meta=json.loads((d / "cells.json").read_text()), **cfg)
    return out


def gate_series(c, pair, side):
    return pd.to_numeric(c[f"retained__{pair}__{side}"], errors="coerce")


# ------------------------------------------------------------------ drawing helpers
def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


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
    ax.plot([x0, x0 + 2.2], [y0, y0], color=S.INK, lw=S.LW_AXIS, solid_capstyle="butt")
    ax.plot([x0, x0], [y0, y0 + 2.2], color=S.INK, lw=S.LW_AXIS, solid_capstyle="butt")
    ax.text(x0 + 1.1, y0 - 0.35, "UMAP 1", fontsize=S.FS_SUB, color=S.INK, ha="center", va="top")
    ax.text(x0 - 0.35, y0 + 1.1, "UMAP 2", fontsize=S.FS_SUB, color=S.INK, ha="right",
            va="center", rotation=90)


def scatter(ax, c, colours, s=1.0, alpha=0.6, order=None):
    if order is None:
        order = np.arange(len(c))
    ax.scatter(c.umap1.values[order], c.umap2.values[order], s=s, c=np.asarray(colours)[order],
               linewidths=0, alpha=alpha, rasterized=True)


def key_row(sh, x, y, w, items, ms=4.0, fs=None, gap=None):
    """One horizontal key line for an encoding shared by several panels."""
    fs = fs or S.FS_LEGEND
    ax = sh.ax(x, y, w, 0.13)
    blank(ax); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    gap = gap or 1.0 / max(len(items), 1)
    for i, (lab, col) in enumerate(items):
        ax.plot([i * gap], [0.5], marker="o", ms=ms, color=col, mec="none", clip_on=False)
        ax.text(i * gap + 0.016, 0.5, lab, fontsize=fs, color=S.INK, va="center", ha="left")
    return ax


# ------------------------------------------------------------------ panel a: compact design
def mouse(ax, x, y, r=0.012, col=S.INK, aspect=None):
    W = aspect if aspect else ax.figure.get_figwidth() / ax.figure.get_figheight()
    ax.add_patch(Circle((x + r * 1.30, y + r * 0.95 * W), r * 0.50, fc="white", ec=col,
                        lw=S.LW_BOX * 0.9, zorder=2))
    ax.plot([x - r * 1.25, x - r * 2.45, x - r * 2.55],
            [y - r * 0.35 * W, y - r * 0.30 * W, y + r * 0.45 * W],
            color=col, lw=S.LW_BOX * 0.9, zorder=2, solid_capstyle="round")
    ax.add_patch(Ellipse((x, y), r * 2.9, r * 2.0 * W, fc="white", ec=col, lw=S.LW_BOX, zorder=3))
    ax.add_patch(Ellipse((x + r * 1.45, y + r * 0.30 * W), r * 1.25, r * 1.05 * W, fc="white",
                         ec=col, lw=S.LW_BOX, zorder=4))
    ax.plot([x + r * 2.05, x + r * 2.35], [y + r * 0.12 * W, y + r * 0.02 * W],
            color=col, lw=S.LW_BOX * 0.9, zorder=4, solid_capstyle="round")


def tumour(ax, x, y, r=0.009, col="#A24A28", aspect=None):
    """The flank tumour. aspect is the AXES width / height in inches: panel a sits on sheets of
    very different heights, so the figure ratio is wrong on every composite."""
    W = aspect if aspect else ax.figure.get_figwidth() / ax.figure.get_figheight()
    ax.add_patch(Ellipse((x, y), r * 1.9, r * 1.6 * W, fc=col, ec="none", alpha=0.9, zorder=5))


def arrow(ax, x0, y0, x1, y1, col=S.INK, ls="-", lw=None, head=True):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>" if head else "-", color=col, lw=lw or S.LW_ARROW,
                                linestyle=ls, shrinkA=0, shrinkB=0, mutation_scale=S.ARROW_MS))


def panel_a(sh, x0, y0, w, h, data):
    """Both designs side by side, drawn small: the figure is about the biology, not the design."""
    ax = sh.ax(x0, y0, w, h)
    blank(ax); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    pc, rc = data["per"]["cells"], data["res"]["cells"]
    AR = w / h
    R = 0.0115

    ax.text(0.0, 1.00, "Parallel dose response", fontsize=S.FS_TITLE, color=S.INK, va="top", ha="left")
    ax.text(0.0, 0.875, "BRCA2-mutant HGSOC PDX 66799, talazoparib 5 d/week, 50-57 d",
            fontsize=S.FS_SUB, color=S.INK, va="top", ha="left")
    xs = np.linspace(0.030, 0.40, 5)
    ax.add_patch(Ellipse((0.012, 0.73), 0.020, 0.020 * AR, fc="white", ec=S.INK,
                         lw=S.LW_BOX, zorder=4))
    tumour(ax, 0.012, 0.73, r=0.005, aspect=AR)
    ax.text(0.030, 0.73, "one tumour, 10 mice", fontsize=S.FS_CARTOON, color=S.INK,
            ha="left", va="center")
    ax.plot([0.012, 0.012], [0.73 - 0.010 * AR, 0.64], color=S.INK, lw=S.LW_BOX)
    ax.plot([0.012, xs[-1]], [0.64, 0.64], color=S.INK, lw=S.LW_BOX)
    for x, cond in zip(xs, PER_ORDER):
        arrow(ax, x, 0.64, x, 0.53)
        mouse(ax, x, 0.46, r=R, aspect=AR)
        tumour(ax, x - 0.006, 0.455, r=0.0085, col=PER_COL[cond], aspect=AR)
        ax.text(x, 0.355, "Veh" if cond == "per_V" else PER_NAME[cond], fontsize=S.FS_CARTOON,
                color=PER_COL[cond], ha="center", va="top")
        ax.text(x, 0.295, f"{int((pc.condition == cond).sum()):,}", fontsize=S.FS_SUB,
                color=S.INK, ha="center", va="top")
    ax.text(0.0, 0.215, "mg/kg, and cells per arm (2 mice each). Five parallel cohorts\n"
                        "collected once: a dose response, not a time course.",
            fontsize=S.FS_CARTOON, color=S.INK, ha="left", va="top", linespacing=1.35)

    ax.text(0.53, 1.00, "Serial passage", fontsize=S.FS_TITLE, color=S.INK, va="top", ha="left")
    ax.text(0.53, 0.875, "Talazoparib 0.33 mg/kg; remission, relapse, re-treatment",
            fontsize=S.FS_SUB, color=S.INK, va="top", ha="left")
    for px, lab in ((0.605, "P1"), (0.775, "P2"), (0.930, "P3")):
        ax.text(px, 0.735, lab, fontsize=S.FS_CARTOON, color=S.INK, ha="center", va="bottom")
    nodes = {"V": (0.605, 0.640, "res_V", "V"), "R1": (0.605, 0.430, "res_R1", "R1"),
             "R3V": (0.930, 0.640, "res_R3V", "R3.V"), "R3": (0.930, 0.430, "res_R3", "R3")}
    ax.plot([0.540, 0.540], [0.640, 0.430], color=S.INK, lw=S.LW_BOX)
    for yy in (0.640, 0.430):
        arrow(ax, 0.540, yy, 0.562, yy)
    for nm, (x, y, cond, name) in nodes.items():
        mouse(ax, x, y, r=R, aspect=AR)
        tumour(ax, x - 0.006, y - 0.004, r=0.0085, col=RES_COL[cond], aspect=AR)
        ax.text(x + 0.036, y + 0.022, name, fontsize=S.FS_CARTOON, color=RES_COL[cond],
                ha="left", va="center")
        ax.text(x + 0.036, y - 0.024, f"{int((rc.condition == cond).sum()):,}",
                fontsize=S.FS_SUB, color=S.INK, ha="left", va="center")
    hist = (0, (1.8, 1.5))
    ax.add_patch(Rectangle((0.738, 0.388), 0.090, 0.086, fc="white", ec=S.INK, lw=S.LW_BOX,
                           ls=(0, (2.2, 1.6))))
    ax.text(0.783, 0.430, "R2\nno data", fontsize=S.FS_CARTOON, color=S.INK, ha="center",
            va="center", linespacing=1.45)
    arrow(ax, 0.694, 0.430, 0.737, 0.430, ls=hist, lw=S.LW_BOX * 0.9)
    arrow(ax, 0.829, 0.430, 0.884, 0.430, ls=hist, lw=S.LW_BOX * 0.9)
    arrow(ax, 0.829, 0.447, 0.884, 0.622, ls=hist, lw=S.LW_BOX * 0.9)
    ax.text(0.53, 0.215, "Cells per tumour. R3.V is the passage-3 VEHICLE ARM of a lineage\n"
                         "already treated in passage 1, not a drug-naive control.",
            fontsize=S.FS_CARTOON, color=S.INK, ha="left", va="top", linespacing=1.35)
    ax.text(0.0, 0.075, "Every deposited cell is a human malignant epithelial tumour cell - CellRanger ran in "
                        "multi-species mode and only human-assigned cells were kept - so this PDX has\nno immune "
                        "or stromal compartment and no cell-type axis. The identity axis is transcriptional "
                        "state: the authors' clusters, numbered by decreasing vehicle share.",
            fontsize=S.FS_CARTOON, color=S.INK, ha="left", va="top", linespacing=1.4)


# ------------------------------------------------------------------ panels b / d: four biological views
def panel_views(sh, x0, y0, w, h, d):
    """The same joint UMAP four times: condition, tumour, the authors' cluster, cell-cycle phase."""
    c = d["cells"]
    aw = (w - 3 * 0.16) / 4.0
    ah = h - 0.66
    samples = list(dict.fromkeys(c["sample"]))
    smap = {s: SAMPLE_COL[i % len(SAMPLE_COL)] for i, s in enumerate(samples)}

    ax = sh.ax(x0, y0 + 0.66, aw, ah)
    umap_frame(ax, c, f"{d['short']}: condition")
    scatter(ax, c, c.condition.map(d["col"]).values,
            order=np.random.RandomState(0).permutation(len(c)))
    umap_axis_key(ax, c)
    ax.text(0.02, 0.985, f"{len(c):,} cells\none joint UMAP", transform=ax.transAxes,
            fontsize=S.FS_SUB, color=S.INK, va="top", ha="left", linespacing=1.3)

    ax2 = sh.ax(x0 + aw + 0.16, y0 + 0.66, aw, ah)
    umap_frame(ax2, c, f"Tumour ({len(samples)} samples)")
    scatter(ax2, c, c["sample"].map(smap).values,
            order=np.random.RandomState(1).permutation(len(c)))

    ax3 = sh.ax(x0 + 2 * (aw + 0.16), y0 + 0.66, aw, ah)
    umap_frame(ax3, c, "Authors' cluster")
    scatter(ax3, c, c.author_cluster.map(CL_COL).fillna(NOCALL).values,
            order=np.argsort((c.author_cluster != "non_G1").values))

    ax4 = sh.ax(x0 + 3 * (aw + 0.16), y0 + 0.66, aw, ah)
    umap_frame(ax4, c, "Cell-cycle phase")
    scatter(ax4, c, c.is_g1.map(G1_COL).values,
            order=np.random.RandomState(2).permutation(len(c)))

    cond_items = [(d["name"][o], d["col"][o]) for o in d["order"]]
    widest = max(len(lab) for lab, _ in cond_items)
    if widest > 6:                      # "R3.V (P3)" and friends need a line of their own
        half_c = (len(cond_items) + 1) // 2
        key_row(sh, x0, y0 + 0.44, aw, cond_items[:half_c], ms=3.6, gap=1.0 / 2.2)
        key_row(sh, x0, y0 + 0.28, aw, cond_items[half_c:], ms=3.6, gap=1.0 / 2.2)
    else:
        key_row(sh, x0, y0 + 0.44, aw, cond_items, ms=3.6, gap=1.0 / 5.2)
    half = (len(samples) + 1) // 2
    key_row(sh, x0 + aw + 0.16, y0 + 0.44, aw, [(s, smap[s]) for s in samples[:half]],
            ms=3.4, gap=1.0 / 5.2)
    key_row(sh, x0 + aw + 0.16, y0 + 0.28, aw, [(s, smap[s]) for s in samples[half:]],
            ms=3.4, gap=1.0 / 5.2)
    vf = {k: (c[c.author_cluster == k].condition == d["vehicle"]).mean() for k in d["clusters"]}
    key_row(sh, x0 + 2 * (aw + 0.16), y0 + 0.44, aw,
            [(k, CL_COL[k]) for k in d["clusters"]] + [("no cluster", CL_COL["non_G1"])],
            ms=3.6, gap=1.0 / 6.4)
    sh.text(x0 + 2 * (aw + 0.16), y0 + 0.26,
            "numbered by the authors, vehicle share falling:",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="center")
    sh.text(x0 + 2 * (aw + 0.16), y0 + 0.12,
            "   ".join(f"{k} {vf[k]:.0%}" for k in d["clusters"]),
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="center")
    key_row(sh, x0 + 3 * (aw + 0.16), y0 + 0.44, aw,
            [("G1", G1_COL[True]), ("S / G2M", G1_COL[False])], ms=3.6, gap=1.0 / 3.4)
    sh.text(x0 + 3 * (aw + 0.16), y0 + 0.26,
            f"G1 is {int(c.is_g1.sum()):,} of {len(c):,} cells. The",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="center")
    sh.text(x0 + 3 * (aw + 0.16), y0 + 0.12,
            "authors kept only these; here it is a label.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="center")


# ------------------------------------------------------------------ panels c / e: both sides
def panel_rejection(sh, x0, y0, w, h, d, pairs):
    """Source AND target side of every pair, on the same joint UMAP."""
    c = d["cells"]
    cw = (w - 0.10 * (len(pairs) - 1)) / len(pairs)
    ch = (h - 0.96) / 2.0
    for j, p in enumerate(pairs):
        s_cond, t_cond = PAIR_SIDE_COND[p]
        for i, (side, cond) in enumerate((("source", s_cond), ("target", t_cond))):
            ax = sh.ax(x0 + j * (cw + 0.10), y0 + (1 - i) * (ch + 0.40) + 0.20, cw, ch)
            umap_frame(ax, c)
            ax.scatter(c.umap1, c.umap2, s=0.45, c=NOCALL, linewidths=0, rasterized=True)
            g = gate_series(c, p, side); m = g.notna()
            o = np.argsort(g[m].values)
            ax.scatter(c.umap1[m].values[o], c.umap2[m].values[o], s=0.85,
                       c=np.where(g[m] > 0.5, RETAINED, REJECTED)[o], linewidths=0, alpha=0.75,
                       rasterized=True)
            rej = 1 - g[m].mean()
            closed = "" if GATE[p][3] else "  (MNN gate closed)"
            ax.set_title(f"{p}  {side}{closed if i == 0 else ''}\n{d['name'][cond]}   "
                         f"{int(m.sum()):,} cells   rejected {rej:.0%}",
                         fontsize=S.FS_SUB, color=(S.INK if GATE[p][3] or i else REJECTED),
                         pad=1.8, linespacing=1.3)
    key_row(sh, x0, y0, w * 0.75,
            [("retained", RETAINED), ("rejected", REJECTED), ("not on this side", NOCALL)],
            gap=0.145)


# ------------------------------------------------------------------ panel f: the cluster-9 chain
def panel_cluster9(sh, x0, y0, w, h, data):
    """One descriptive evidence chain, with the composition baseline the gate has to beat."""
    c = data["res"]["cells"]
    nine = c.author_cluster == "9"
    top = h * 0.50
    aw = (w - 3 * 0.20) / 4.0

    ax = sh.ax(x0, y0 + h - top, aw, top)
    umap_frame(ax, c, "Authors' cluster 9")
    ax.scatter(c.umap1, c.umap2, s=0.5, c=NOCALL, linewidths=0, rasterized=True)
    ax.scatter(c.umap1[nine], c.umap2[nine], s=0.9, c=CL_COL["9"], linewidths=0, rasterized=True)
    ax.text(0.02, 0.03, f"{int(nine.sum()):,} cells, 0 of them vehicle", transform=ax.transAxes,
            fontsize=S.FS_SUB, color=S.INK, va="bottom", ha="left")

    ax2 = sh.ax(x0 + aw + 0.20, y0 + h - top, aw, top)
    umap_frame(ax2, c, "Cluster 9, by tumour")
    ax2.scatter(c.umap1, c.umap2, s=0.5, c=NOCALL, linewidths=0, rasterized=True)
    nine_cols = {"R3.2": "#A24A28", "R3.V": "#4E8A6B", "R3.1": "#3C6E9E"}
    for smp, col in nine_cols.items():
        m = nine & (c["sample"] == smp)
        ax2.scatter(c.umap1[m], c.umap2[m], s=0.9, c=col, linewidths=0, rasterized=True)
    for i, (smp, col) in enumerate(nine_cols.items()):
        ax2.text(0.02, 0.03 + i * 0.075, f"{smp}  {int((nine & (c['sample'] == smp)).sum()):,}",
                 transform=ax2.transAxes, fontsize=S.FS_SUB, color=col, va="bottom", ha="left")

    ax3 = sh.ax(x0 + 2 * (aw + 0.20) + 0.16, y0 + h - top + 0.36, aw - 0.16, top - 0.58)
    S.tidy(ax3)
    order = ["V1", "V2", "R1.1", "R1.2", "R3.V", "R3.1", "R3.2"]
    vals = [int((nine & (c["sample"] == s)).sum()) for s in order]
    ax3.bar(np.arange(len(order)), vals, 0.62, color=CL_COL["9"], lw=0)
    for i, v in enumerate(vals):
        ax3.text(i, v + max(vals) * 0.035, f"{v:,}", ha="center", va="bottom",
                 fontsize=S.FS_ANNOT, color=S.INK)
    ax3.set_xticks(np.arange(len(order)))
    ax3.set_xticklabels(order, fontsize=S.FS_TICK, rotation=45, ha="right")
    ax3.set_ylim(0, max(vals) * 1.25)
    ax3.set_ylabel("cells in cluster 9", fontsize=S.FS_AXLAB)
    ax3.set_title("Cluster 9 sits in one tumour", fontsize=S.FS_TITLE, color=S.INK, pad=3)
    ax3.tick_params(labelsize=S.FS_TICK)

    ax4 = sh.ax(x0 + 3 * (aw + 0.20) + 0.16, y0 + h - top + 0.36, aw - 0.16, top - 0.58)
    S.tidy(ax4)
    cls = ["5", "6", "7", "8", "9"]
    tgt = c[c.condition == "res_R3"]
    rej, base, ns = [], [], []
    for k in cls:
        m = tgt.author_cluster == k
        rej.append(1 - gate_series(tgt[m], "V-R3", "target").mean())
        base.append(1 - (c[c.author_cluster == k].condition == "res_V").mean())
        ns.append(int(m.sum()))
    xs = np.arange(len(cls))
    ax4.bar(xs, rej, 0.56, color=[CL_COL[k] for k in cls], lw=0)
    ax4.plot(xs, base, marker="_", ms=12, mew=1.4, ls="none", color=S.INK)
    for x, r_, n_ in zip(xs, rej, ns):
        ax4.text(x, r_ + 0.035, f"{n_:,}", ha="center", va="bottom", fontsize=S.FS_ANNOT,
                 color=S.INK, rotation=90)
    ax4.set_xticks(xs); ax4.set_xticklabels([f"c{k}" for k in cls], fontsize=S.FS_TICK)
    ax4.set_ylim(0, 1.30); ax4.set_yticks([0, 0.5, 1.0])
    ax4.set_ylabel("rejected fraction", fontsize=S.FS_AXLAB)
    ax4.set_title("V-R3 target side against\nthe cluster's composition",
                  fontsize=S.FS_TITLE, color=S.INK, pad=3, linespacing=1.3)
    ax4.tick_params(labelsize=S.FS_TICK)
    ax4.text(0.02, 0.97, "bars: rejected fraction", transform=ax4.transAxes, fontsize=S.FS_SUB,
             color=S.INK, va="top", ha="left")
    ax4.text(0.02, 0.89, "dashes: 1 - vehicle share", transform=ax4.transAxes, fontsize=S.FS_SUB,
             color=S.INK, va="top", ha="left")
    ax4.text(0.02, 0.81, "numbers: cells", transform=ax4.transAxes, fontsize=S.FS_SUB,
             color=S.INK, va="top", ha="left")

    bot = h - top - 0.52
    ax5 = sh.ax(x0, y0, w, bot)
    S.tidy(ax5)
    feats = [("expr__CD44", "CD44"), ("expr__SOX17", "SOX17"), ("expr__PAX8", "PAX8"),
             ("expr__KRT8", "KRT8"), ("expr__VIM", "VIM"), ("expr__CDKN2A", "CDKN2A"),
             ("score__AUTHORS_PDX_resistance_cluster_9", "cluster-9\nprogramme"),
             ("score__AUTHORS_Module_D", "module D")]
    r3 = c[c.condition == "res_R3"]
    groups = [("cluster 9 in R3.2", (r3.author_cluster == "9") & (r3["sample"] == "R3.2"), "#A24A28"),
              ("rest of R3.2", (r3.author_cluster != "9") & (r3["sample"] == "R3.2"), "#C98B70"),
              ("all of R3.1", r3["sample"] == "R3.1", "#3C6E9E")]
    for i, (col_, lab) in enumerate(feats):
        for j, (gl, m, gc) in enumerate(groups):
            v = r3.loc[m, col_].values
            parts = ax5.violinplot([v], positions=[i + (j - 1) * 0.26], widths=0.24,
                                   showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(gc); b.set_alpha(0.6); b.set_edgecolor("none")
            ax5.plot([i + (j - 1) * 0.26 - 0.08, i + (j - 1) * 0.26 + 0.08],
                     [np.median(v)] * 2, color=S.INK, lw=S.LW_COMP)
    ax5.set_xticks(np.arange(len(feats)))
    ax5.set_xticklabels([f[1] for f in feats], fontsize=S.FS_TICK, linespacing=1.25)
    ax5.set_xlim(-0.6, len(feats) - 0.4)
    ax5.set_ylabel("log CP10k, or programme score", fontsize=S.FS_AXLAB)
    ax5.set_title("Inside the passage-3 treated tumours: the authors' own markers and gene "
                  "programmes (the last two are scores, not expression)",
                  fontsize=S.FS_TITLE, color=S.INK, pad=3)
    ax5.tick_params(labelsize=S.FS_TICK)
    for j, (gl, m, gc) in enumerate(groups):
        ax5.text(0.012, 0.97 - j * 0.085, f"{gl}   n = {int(m.sum()):,}", transform=ax5.transAxes,
                 fontsize=S.FS_LEGEND, color=gc, va="top", ha="left")


# ------------------------------------------------------------------ supplementary diagnostics
def panel_diagnostics(sh, x0, y0, w, h, data):
    pairs = PER_PAIRS + RES_PAIRS
    aw = (w - 2 * 0.54) / 3.0
    ys = np.arange(len(pairs))[::-1]

    ax = sh.ax(x0, y0, aw, h)
    S.tidy(ax)
    for y, p in zip(ys, pairs):
        obs, ref, dis, op = GATE[p]
        ax.plot([dis, ref], [y, y], color=S.GUIDE, lw=1.4, solid_capstyle="round", zorder=0)
        for v in (dis, ref):
            ax.plot([v], [y], marker="|", ms=5, color=S.INK, mew=0.9)
        ax.plot([obs], [y], marker="o", ms=4.4, color=("#4E8A6B" if op else "#A24A28"), mec="none")
    ax.set_yticks(ys); ax.set_yticklabels(pairs, fontsize=S.FS_TICK)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("symmetric min MNN statistic", fontsize=S.FS_AXLAB)
    ax.set_title("MNN correction gate, one decision per pair", fontsize=S.FS_TITLE,
                 color=S.INK, pad=3)
    ax.tick_params(labelsize=S.FS_TICK)

    ax2 = sh.ax(x0 + aw + 0.54, y0, aw, h)
    S.tidy(ax2)
    for y, p in zip(ys, pairs):
        a_, t_ = MASS[p]
        ax2.barh([y], [t_], height=0.56, color=S.GUIDE, lw=0)
        ax2.barh([y], [a_], height=0.56, color=("#4E8A6B" if GATE[p][3] else "#A24A28"), lw=0)
        ax2.text(t_ + 0.015, y, f"{a_ / t_:.1%}" if a_ / t_ < 0.1 else f"{a_ / t_:.0%}",
                 va="center", ha="left", fontsize=S.FS_ANNOT, color=S.INK)
        if not M4E_INFERENCE_VALID[p]:
            ax2.text(-0.015, y, "*", va="center", ha="right", fontsize=S.FS_TABLE, color=S.INK)
    ax2.set_yticks(ys); ax2.set_yticklabels(pairs, fontsize=S.FS_TICK)
    ax2.set_xlim(0, 1.0)
    ax2.set_xlabel("transported mass", fontsize=S.FS_AXLAB)
    ax2.set_title("Active against total mass", fontsize=S.FS_TITLE, color=S.INK, pad=3)
    ax2.tick_params(labelsize=S.FS_TICK)

    ax3 = sh.ax(x0 + 2 * (aw + 0.54), y0, aw, h)
    S.tidy(ax3)
    cper = data["per"]["cells"]
    for y, p in zip(ys, pairs):
        if p not in PER_PAIRS:
            continue
        g = gate_series(cper, p, "source"); m = g.notna()
        t = 1 - g[m].groupby(cper["rep"][m]).mean()
        ax3.plot([t.min(), t.max()], [y, y], color=S.RULE, lw=S.LW_COMP, zorder=0)
        for i, (gg, v) in enumerate(t.items()):
            ax3.plot([v], [y], marker="o", ms=4.2, mfc=(S.INK if i == 0 else "white"),
                     mec=S.INK, mew=0 if i == 0 else 0.8)
    ax3.set_yticks(ys); ax3.set_yticklabels(pairs, fontsize=S.FS_TICK)
    ax3.set_xlim(0, 1.0)
    ax3.set_xlabel("rejected fraction, source side", fontsize=S.FS_AXLAB)
    ax3.set_title("Persistence: source rejection split by\nthe two biological replicates",
                  fontsize=S.FS_TITLE, color=S.INK, pad=3, linespacing=1.3)
    ax3.tick_params(labelsize=S.FS_TICK)
    for i, lab in enumerate(("replicate 1", "replicate 2")):
        ax3.plot([0.54], [2.4 - i], marker="o", ms=4.2, mfc=(S.INK if i == 0 else "white"),
                 mec=S.INK, mew=0 if i == 0 else 0.8, clip_on=False)
        ax3.text(0.58, 2.4 - i, lab, fontsize=S.FS_LEGEND, color=S.INK, va="center", ha="left")


# ------------------------------------------------------------------ sheets
def sheet(name, wd, ht, draw, out, v, letter=None, lx=0.04):
    S.apply(); sh = S.Sheet(wd, ht)
    if letter:
        sh.panel(letter, lx, ht - 0.06)
    draw(sh)
    sh.save(out, f"{name}_{v}")


SHEETS = {
    "a": lambda d, o, v: sheet("franca_panel_a", 7.2, 2.05,
                               lambda sh: panel_a(sh, 0.40, 0.12, 6.72, 1.78, d), o, v, "a"),
    "b": lambda d, o, v: sheet("franca_panel_b", 7.2, 2.80,
                               lambda sh: panel_views(sh, 0.40, 0.14, 6.72, 2.56, d["per"]),
                               o, v, "b"),
    "c": lambda d, o, v: sheet("franca_panel_c", 7.2, 4.10,
                               lambda sh: panel_rejection(sh, 0.40, 0.12, 6.72, 3.86,
                                                          d["per"], PER_MAIN), o, v, "c"),
    "d": lambda d, o, v: sheet("franca_panel_d", 7.2, 2.80,
                               lambda sh: panel_views(sh, 0.40, 0.14, 6.72, 2.56, d["res"]),
                               o, v, "d"),
    "e": lambda d, o, v: sheet("franca_panel_e", 7.2, 4.10,
                               lambda sh: panel_rejection(sh, 0.40, 0.12, 6.72, 3.86,
                                                          d["res"], RES_PAIRS), o, v, "e"),
    "f": lambda d, o, v: sheet("franca_panel_f", 7.2, 4.50,
                               lambda sh: panel_cluster9(sh, 0.46, 0.42, 6.64, 3.94, d), o, v, "f"),
}


def composite_main(data, out, v):
    heights = [2.10, 2.90, 4.20, 2.90, 4.20, 4.60]
    S.apply(); sh = S.Sheet(7.2, sum(heights))
    y = sum(heights)
    sh.panel("a", 0.04, y - 0.06); panel_a(sh, 0.40, y - 1.90, 6.72, 1.78, data); y -= heights[0]
    sh.panel("b", 0.04, y - 0.06); panel_views(sh, 0.40, y - 2.70, 6.72, 2.56, data["per"]); y -= heights[1]
    sh.panel("c", 0.04, y - 0.06); panel_rejection(sh, 0.40, y - 4.06, 6.72, 3.94,
                                                   data["per"], PER_MAIN); y -= heights[2]
    sh.panel("d", 0.04, y - 0.06); panel_views(sh, 0.40, y - 2.70, 6.72, 2.56, data["res"]); y -= heights[3]
    sh.panel("e", 0.04, y - 0.06); panel_rejection(sh, 0.40, y - 4.06, 6.72, 3.94,
                                                   data["res"], RES_PAIRS); y -= heights[4]
    sh.panel("f", 0.04, y - 0.06); panel_cluster9(sh, 0.46, y - 4.40, 6.64, 3.94, data)
    sh.save(out, f"FrancaPDX_main_{v}")


def composite_persistence(data, out, v):
    """The persistence experiment on its own: its four views, then every one of its seven pairs, both sides."""
    S.apply(); sh = S.Sheet(7.2, 11.8)
    y = 11.8
    sh.panel("a", 0.04, y - 0.06); panel_views(sh, 0.40, y - 2.70, 6.72, 2.56, data["per"]); y -= 2.90
    sh.panel("b", 0.04, y - 0.06); panel_rejection(sh, 0.40, y - 4.06, 6.72, 3.94,
                                                   data["per"], PER_MAIN); y -= 4.20
    sh.panel("c", 0.04, y - 0.06); panel_rejection(sh, 0.40, y - 4.06, 6.72, 3.94,
                                                   data["per"], PER_AUX)
    sh.text(0.40, 0.26, "a, one joint UMAP of all 8,757 cells, four views. b, the four vehicle-to-dose pairs, "
                        "both sides.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.text(0.40, 0.10, "c, the three between-dose pairs, whose source is the LOWER DOSE ARM, not vehicle: "
                        "a correspondence between dose arms, never a trajectory in time.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.save(out, f"FrancaPDX_persistence_{v}")


def composite_resistance(data, out, v):
    """The resistance experiment on its own: its four views, its four pairs, and the cluster-9 chain."""
    S.apply(); sh = S.Sheet(7.2, 12.2)
    y = 12.2
    sh.panel("a", 0.04, y - 0.06); panel_views(sh, 0.40, y - 2.70, 6.72, 2.56, data["res"]); y -= 2.90
    sh.panel("b", 0.04, y - 0.06); panel_rejection(sh, 0.40, y - 4.06, 6.72, 3.94,
                                                   data["res"], RES_PAIRS); y -= 4.20
    sh.panel("c", 0.04, y - 0.06); panel_cluster9(sh, 0.46, y - 4.46, 6.64, 3.94, data)
    sh.text(0.40, 0.26, "a, one joint UMAP of all 26,005 cells, four views. b, the four pairs, both sides; "
                        "three of the four MNN correction gates are closed.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.text(0.40, 0.10, "c, the cluster-9 chain, with the composition baseline the gate has to beat. "
                        "Cluster 9 is a compartment of one tumour, R3.2.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.save(out, f"FrancaPDX_resistance_{v}")


def composite_supp(data, out, v):
    S.apply(); sh = S.Sheet(7.2, 8.0)
    sh.panel("a", 0.04, 7.94)
    panel_diagnostics(sh, 0.70, 5.30, 6.32, 2.40, data)
    sh.panel("b", 0.04, 4.96)
    panel_rejection(sh, 0.40, 0.80, 6.72, 3.94, data["per"], PER_AUX)
    sh.text(0.40, 0.62, "a, diagnostics for all 11 units, none excluded. Dot colour is the MNN correction gate,\n"
                        "open or closed; the ticks are its within-side and disjoint references. Grey bars are the\n"
                        "total transported mass and filled bars the active (retained-to-retained) part.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="top", linespacing=1.45)
    sh.text(0.40, 0.30, "* held-out M4-R inference validation did not pass; the unit is kept and reported.\n"
                        "calibration_valid is false on all 11 units here, and on 165 of 165 units across the 17\n"
                        "applications of this rerun, so it is a property of the frozen pipeline, not of this dataset.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="top", linespacing=1.45)
    sh.text(3.95, 0.62, "b, the three between-dose persistence pairs, both sides. Their source is the\n"
                        "LOWER DOSE ARM, not vehicle: D1-D2 goes from 0.13 to 0.23 mg/kg, and so on.\n"
                        "They are a correspondence between dose arms, never a trajectory in time.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="top", linespacing=1.45)
    sh.save(out, f"FrancaPDX_supplementary_{v}")


# ------------------------------------------------------------------ tables
def write_tables(data, out):
    rows = []
    for which, d in data.items():
        c = d["cells"]
        c[["cell_id", "experiment", "sample", "condition", "replicate", "author_cluster",
           "is_g1", "umap1", "umap2"]].to_csv(
            out / f"franca_{'persistence' if which == 'per' else 'resistance'}_umap.tsv.gz",
            sep="\t", index=False)
        for p_ in d["pairs"]:
            s_cond, t_cond = PAIR_SIDE_COND[p_]
            obs, ref, dis, op = GATE[p_]
            act, tot = MASS[p_]
            for side, cond in (("source", s_cond), ("target", t_cond)):
                g = gate_series(c, p_, side); m = g.notna()
                by = "rep" if which == "per" else "sample"
                strat = (1 - g[m].groupby(c[by][m]).mean()).round(4).to_dict()
                cl = (1 - g[m].groupby(c["author_cluster"][m]).mean()).round(4).to_dict()
                rows.append(dict(
                    experiment=("persistence" if which == "per" else "resistance"), pair=p_,
                    side=side, condition=cond, cells=int(m.sum()),
                    rejected=int((g[m] < 0.5).sum()),
                    rejected_fraction=round(1 - g[m].mean(), 4),
                    mnn_gate="open" if op else "closed", mnn_obs=obs, mnn_within_side_ref=ref,
                    mnn_disjoint_ref=dis, active_mass=act, total_mass=tot,
                    active_over_total=round(act / tot, 4),
                    m4e_inference_valid=M4E_INFERENCE_VALID[p_],
                    rejected_fraction_by_sample_or_replicate="; ".join(
                        f"{k}={v}" for k, v in strat.items()),
                    rejected_fraction_by_author_cluster="; ".join(
                        f"{k}={v}" for k, v in cl.items())))
    pd.DataFrame(rows).to_csv(out / "franca_pair_results.tsv", sep="\t", index=False)

    comp = []
    for which, d in data.items():
        c = d["cells"]
        for k in d["clusters"] + ["non_G1"]:
            m = c.author_cluster == k
            if not m.any():
                continue
            comp.append(dict(experiment=d["short"], author_cluster=k, cells=int(m.sum()),
                             vehicle_share=round((c[m].condition == d["vehicle"]).mean(), 4),
                             **{f"cells_in_{s}": int((m & (c["sample"] == s)).sum())
                                for s in dict.fromkeys(c["sample"])}))
    pd.DataFrame(comp).to_csv(out / "franca_cluster_composition.tsv", sep="\t", index=False)
    print(f"  wrote franca_pair_results.tsv ({len(rows)} rows), franca_cluster_composition.tsv "
          f"and the two UMAP coordinate tables")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--analysis", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", nargs="*", default=None)
    p.add_argument("--version", default="V5")
    p.add_argument("--tables", action="store_true")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    data = load(a)
    for k, sh in SHEETS.items():
        if a.only and k not in a.only:
            continue
        print(f"== panel {k}")
        sh(data, a.out, a.version)
    if a.tables:
        print("== tables"); write_tables(data, a.out)
    if not a.only or "main" in a.only:
        print("== composite main"); composite_main(data, a.out, a.version)
    if not a.only or "per_fig" in a.only:
        print("== composite persistence"); composite_persistence(data, a.out, a.version)
    if not a.only or "res_fig" in a.only:
        print("== composite resistance"); composite_resistance(data, a.out, a.version)
    if not a.only or "supp" in a.only:
        print("== composite supplementary"); composite_supp(data, a.out, a.version)


if __name__ == "__main__":
    main()

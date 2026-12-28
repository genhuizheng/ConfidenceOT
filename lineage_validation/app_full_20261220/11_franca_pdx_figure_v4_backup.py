"""Franca et al. 2024 HGSOC PDX (GSE247690): the application figure, panels a-h.

    python 11_franca_pdx_figure.py --analysis <dir with franca_per/ franca_res/ franca_biology/> --out <dir>
                                   [--only a b c] [--version V1]

Inputs are the tables written by 10_application_tables.py and 12_franca_pdx_biology.py from TACC job 1284916;
nothing is recomputed here and no fit is re-run. One PDF and one PNG per panel (the project's separate-panel rule),
plus three composites: FrancaPDX_main, FrancaPDX_persistence, FrancaPDX_resistance.

Two experiments, never merged: persistence is a PARALLEL DOSE-RESPONSE experiment (V, D1-D4; D1->D4 are not a time
course and no arrow in panel a suggests one) and resistance is a SERIAL PASSAGE experiment (V, R1, R3.V, R3, with
R2 never sequenced). Each has its own joint UMAP, fitted once on all of its cells and shared by every panel of that
experiment.

The two gates are drawn as different things and keyed separately:
  MNN correction gate   a property of the PAIR: open = ref > dis and obs > dis. Open applies the local-MNN
                        displacement before the cost is built; closed moves nothing. It rejects no cell.
  binary rejection gate a property of each CELL, from the ConfidenceOT-UOT fit against the within-side split null
                        at acceptance 0.99. Every "rejected" count and overlay in this figure is this gate.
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
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse, FancyArrow, Rectangle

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
SAMPLE_COL = ["#3C6E9E", "#8FB2C6", "#C0803C", "#D9B48A", "#4E8A6B", "#8FC4A8",
              "#A24A28", "#C98B70", "#7A6FB5", "#B6AEDC"]

PER_PAIRS = ["V-D1", "V-D2", "V-D3", "V-D4", "D1-D2", "D2-D3", "D3-D4"]
PER_MAIN = ["V-D1", "V-D2", "V-D3", "V-D4"]
RES_PAIRS = ["V-R1", "V-R3", "R1-R3", "R3V-R3"]
PAIR_SIDE_COND = {  # pair -> (source condition, target condition)
    "V-D1": ("per_V", "per_D1"), "V-D2": ("per_V", "per_D2"), "V-D3": ("per_V", "per_D3"),
    "V-D4": ("per_V", "per_D4"), "D1-D2": ("per_D1", "per_D2"), "D2-D3": ("per_D2", "per_D3"),
    "D3-D4": ("per_D3", "per_D4"),
    "V-R1": ("res_V", "res_R1"), "V-R3": ("res_V", "res_R3"), "R1-R3": ("res_R1", "res_R3"),
    "R3V-R3": ("res_R3V", "res_R3"),
}
REP1 = {"V1", "D1.1", "D2.1", "D3.1", "D4.1"}

# MNN correction gate, read from the fits of job 1284916 (02_ot.py fit.json, coordinates.gate_forward).
GATE = {  # pair -> (obs, ref, dis, open)
    "V-D1": (0.4425, 0.9739, 0.1906, True), "V-D2": (0.2521, 0.9694, 0.1860, True),
    "V-D3": (0.2435, 0.9656, 0.2074, True), "V-D4": (0.1938, 0.9694, 0.1876, True),
    "D1-D2": (0.5114, 0.9852, 0.2021, True), "D2-D3": (0.8215, 0.9910, 0.4423, True),
    "D3-D4": (0.8136, 0.9949, 0.3159, True),
    "V-R1": (0.1140, 0.9790, 0.3000, False), "V-R3": (0.0890, 0.9830, 0.2700, False),
    "R1-R3": (0.0250, 0.9890, 0.3750, False), "R3V-R3": (0.5760, 0.9830, 0.1980, True),
}
MASS = {  # pair -> (active, total) transported mass, from fit.json
    "V-D1": (0.5195, 0.7340), "V-D2": (0.2647, 0.7221), "V-D3": (0.4286, 0.7233),
    "V-D4": (0.3159, 0.7299), "D1-D2": (0.4237, 0.7220), "D2-D3": (0.6241, 0.7100),
    "D3-D4": (0.6070, 0.7214),
    "V-R1": (0.0050, 0.7497), "V-R3": (0.0046, 0.7674), "R1-R3": (0.0057, 0.7740),
    "R3V-R3": (0.4952, 0.7425),
}
# Held-out M4-R inference validity, per unit (calibration.m4e_inference_valid). False is marked in panel g.
M4E_INFERENCE_VALID = {"V-D1": False, "V-D2": True, "V-D3": True, "V-D4": True, "D1-D2": False,
                       "D2-D3": True, "D3-D4": False, "V-R1": True, "V-R3": False,
                       "R1-R3": True, "R3V-R3": True}

DS = {
    "per": dict(key="franca_per", short="Persistence", order=PER_ORDER, col=PER_COL, name=PER_NAME,
                pairs=PER_PAIRS, main=PER_MAIN, clusters=["0", "1", "2", "3", "4"]),
    "res": dict(key="franca_res", short="Resistance", order=RES_ORDER, col=RES_COL, name=RES_NAME,
                pairs=RES_PAIRS, main=RES_PAIRS, clusters=["5", "6", "7", "8", "9"]),
}


# ------------------------------------------------------------------ loading
def load(a):
    out = {}
    for k, cfg in DS.items():
        d = a.analysis / cfg["key"]
        c = pd.read_csv(d / "cells.tsv.gz", sep="\t", low_memory=False)
        c["author_cluster"] = c["author_cluster"].astype(str)
        c["rep"] = np.where(c["sample"].isin(REP1), "replicate 1", "replicate 2")
        links = {}
        for p in cfg["pairs"]:
            f = d / f"links_{p}.tsv.gz"
            if f.exists():
                t = pd.read_csv(f, sep="\t")
                links[p] = t[t["rule"].str.startswith("500")]
        out[k] = dict(cells=c, links=links, gates=pd.read_csv(d / "gates_per_side.tsv", sep="\t"),
                      meta=json.loads((d / "cells.json").read_text()), **cfg)
    return out


def gate_series(c, pair, side):
    s = pd.to_numeric(c[f"retained__{pair}__{side}"], errors="coerce")
    return s


# ------------------------------------------------------------------ small drawing helpers
def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def umap_limits(c):
    """One square frame per experiment, so every panel of it shares coordinates and no shape is stretched."""
    cx, cy = (c.umap1.min() + c.umap1.max()) / 2, (c.umap2.min() + c.umap2.max()) / 2
    r = max(c.umap1.max() - c.umap1.min(), c.umap2.max() - c.umap2.min()) / 2 + 0.7
    return (cx - r, cx + r), (cy - r, cy + r)


def umap_frame(ax, c, title=None, sub=None):
    blank(ax)
    xl, yl = umap_limits(c)
    ax.set_xlim(*xl); ax.set_ylim(*yl)
    ax.set_aspect("equal", adjustable="box")
    if title:
        ax.set_title(title, fontsize=S.FS_TITLE, color=S.INK, pad=2.2)
    if sub:
        ax.text(0.5, -0.035, sub, transform=ax.transAxes, ha="center", va="top",
                fontsize=S.FS_SUB, color=S.INK)


def scatter(ax, c, colours, s=1.1, alpha=0.55, order=None):
    if order is None:
        order = np.arange(len(c))
    ax.scatter(c.umap1.values[order], c.umap2.values[order], s=s, c=np.asarray(colours)[order],
               linewidths=0, alpha=alpha, rasterized=True)


def umap_axis_key(ax, c):
    """One small L-shaped axis cue instead of ticks, drawn once per sheet."""
    (xl0, _), (yl0, _) = umap_limits(c)
    x0, y0 = xl0 + 0.55, yl0 + 1.15
    ax.plot([x0, x0 + 2.4], [y0, y0], color=S.INK, lw=S.LW_AXIS, solid_capstyle="butt")
    ax.plot([x0, x0], [y0, y0 + 2.4], color=S.INK, lw=S.LW_AXIS, solid_capstyle="butt")
    ax.text(x0 + 1.2, y0 - 0.45, "UMAP 1", fontsize=S.FS_SUB, color=S.INK, ha="center", va="top")
    ax.text(x0 - 0.45, y0 + 1.2, "UMAP 2", fontsize=S.FS_SUB, color=S.INK, ha="right",
            va="center", rotation=90)


def key(ax, items, x=0.0, y=1.0, dy=0.115, ms=4.0, title=None, fs=None):
    """A keyed legend drawn in axis coordinates; items = [(label, colour), ...]."""
    fs = fs or S.FS_LEGEND
    blank(ax)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    yy = y
    if title:
        ax.text(x, yy, title, fontsize=fs, color=S.INK, va="top", ha="left")
        yy -= dy
    for lab, col in items:
        ax.plot([x + 0.02], [yy - 0.028], marker="o", ms=ms, color=col, mec="none",
                transform=ax.transAxes, clip_on=False)
        ax.text(x + 0.09, yy, lab, fontsize=fs, color=S.INK, va="top", ha="left")
        yy -= dy


# ------------------------------------------------------------------ panel a: the two designs
def mouse(ax, x, y, r=0.012, col=S.INK):
    """A small mouse in profile: ear behind the head, body, snout, tail. Drawn back to front."""
    W = ax.figure.get_figwidth() / ax.figure.get_figheight()
    ax.add_patch(Circle((x + r * 1.30, y + r * 0.95 * W), r * 0.50, fc="white", ec=col,
                        lw=S.LW_BOX * 0.9, zorder=2))                      # ear, behind
    ax.plot([x - r * 1.25, x - r * 2.45, x - r * 2.55],
            [y - r * 0.35 * W, y - r * 0.30 * W, y + r * 0.45 * W],
            color=col, lw=S.LW_BOX * 0.9, zorder=2, solid_capstyle="round")  # tail
    ax.add_patch(Ellipse((x, y), r * 2.9, r * 2.0 * W, fc="white", ec=col, lw=S.LW_BOX, zorder=3))
    ax.add_patch(Ellipse((x + r * 1.45, y + r * 0.30 * W), r * 1.25, r * 1.05 * W, fc="white",
                         ec=col, lw=S.LW_BOX, zorder=4))                   # head
    ax.plot([x + r * 2.05, x + r * 2.35], [y + r * 0.12 * W, y + r * 0.02 * W],
            color=col, lw=S.LW_BOX * 0.9, zorder=4, solid_capstyle="round")  # snout


def tumour(ax, x, y, r=0.009, col="#A24A28"):
    """The flank tumour, drawn on the body rather than over the head."""
    W = ax.figure.get_figwidth() / ax.figure.get_figheight()
    ax.add_patch(Ellipse((x, y), r * 1.9, r * 1.6 * W, fc=col, ec="none", alpha=0.9, zorder=5))


def seq_icon(ax, x, y, w=0.030, h=0.030, col=S.INK):
    """A tiny 'sequencing' glyph: a slide with three read lines."""
    W = ax.figure.get_figwidth() / ax.figure.get_figheight()
    ax.add_patch(Rectangle((x - w / 2, y - h * W / 2), w, h * W, fc="white", ec=col,
                           lw=S.LW_BOX, zorder=3))
    for i, f in enumerate((0.72, 0.5, 0.28)):
        ax.plot([x - w * 0.33, x - w * 0.33 + w * 0.66 * (0.55 + 0.2 * i)],
                [y - h * W / 2 + h * W * f] * 2, color=col, lw=S.LW_BOX * 0.8, zorder=4)


def arrow(ax, x0, y0, x1, y1, col=S.INK, ls="-", lw=None, head=True):
    lw = lw or S.LW_ARROW
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>" if head else "-", color=col, lw=lw,
                                linestyle=ls, shrinkA=0, shrinkB=0,
                                mutation_scale=S.ARROW_MS))


def panel_a(sh, x0, y0, w, h, data):
    ax = sh.ax(x0, y0, w, h)
    blank(ax)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    pc, rc = data["per"]["cells"], data["res"]["cells"]

    # ---------------- a1 persistence: five parallel cohorts, no arrow between doses
    ax.text(0.0, 1.00, "Parallel dose-response experiment  (persistence)", fontsize=S.FS_TITLE,
            color=S.INK, va="top", ha="left")
    ax.text(0.0, 0.952, "BRCA2-mutant HGSOC PDX 66799  |  talazoparib 5 d/week  |  treated tumours "
                        "at 50-57 d, vehicles at the humane endpoint  |  NextSeq 500",
            fontsize=S.FS_SUB, color=S.INK, va="top", ha="left")
    xs = np.linspace(0.10, 0.90, 5)
    y_imp, y_bar, y_mouse, y_seq = 0.905, 0.862, 0.790, 0.636
    ax.add_patch(Circle((0.5, y_imp), 0.010, fc="white", ec=S.INK, lw=S.LW_BOX, zorder=4))
    tumour(ax, 0.5, y_imp, r=0.0050)
    ax.text(0.515, y_imp, "one PDX tumour, implanted into 10 mice", fontsize=S.FS_CARTOON,
            color=S.INK, ha="left", va="center")
    ax.plot([0.5, 0.5], [y_imp - 0.011, y_bar], color=S.INK, lw=S.LW_BOX)
    ax.plot([xs[0], xs[-1]], [y_bar, y_bar], color=S.INK, lw=S.LW_BOX)
    for x, cond in zip(xs, PER_ORDER):
        arrow(ax, x, y_bar, x, y_mouse + 0.042)
        mouse(ax, x, y_mouse)
        tumour(ax, x - 0.006, y_mouse - 0.004)
        lab = "Vehicle" if cond == "per_V" else f"{PER_NAME[cond]} mg/kg"
        ax.text(x, y_mouse - 0.060, lab, fontsize=S.FS_CARTOON, color=PER_COL[cond],
                ha="center", va="top")
        ax.text(x, y_mouse - 0.094, f"2 mice   {int((pc.condition == cond).sum()):,} cells",
                fontsize=S.FS_SUB, color=S.INK, ha="center", va="top")
        arrow(ax, x, y_mouse - 0.126, x, y_seq + 0.026)
        seq_icon(ax, x, y_seq)
    ax.text(xs[-1] + 0.045, y_seq, "scRNA-seq\n10 samples\n8,757 cells", fontsize=S.FS_SUB,
            color=S.INK, ha="left", va="center", linespacing=1.35)
    ax.text(0.0, y_seq - 0.062, "D1-D4 are parallel cohorts of mice collected once: a dose "
                                "response, not a time course and not a trajectory",
            fontsize=S.FS_CARTOON, color=S.INK, ha="left", va="top", style="italic")

    # ---------------- a2 resistance: passages, with the history of R3.V drawn
    ax.text(0.0, 0.470, "Serial passage experiment  (resistance)", fontsize=S.FS_TITLE,
            color=S.INK, va="top", ha="left")
    ax.text(0.0, 0.422, "Talazoparib 0.33 mg/kg  |  remission, interruption, relapse, "
                        "re-treatment without further regression  |  NovaSeq 6000",
            fontsize=S.FS_SUB, color=S.INK, va="top", ha="left")
    for px, lab in ((0.14, "Passage 1"), (0.45, "Passage 2"), (0.76, "Passage 3")):
        ax.text(px, 0.368, lab, fontsize=S.FS_CARTOON, color=S.INK, ha="center", va="bottom")
        ax.plot([px - 0.105, px + 0.105], [0.362, 0.362], color=S.INK, lw=S.LW_AXIS)
    nodes = {"V":   (0.14, 0.278, "res_V",   "V",    "vehicle"),
             "R1":  (0.14, 0.120, "res_R1",  "R1",   "talazoparib"),
             "R3V": (0.76, 0.278, "res_R3V", "R3.V", "vehicle arm"),
             "R3":  (0.76, 0.120, "res_R3",  "R3",   "talazoparib")}
    # the passage-1 implant splits into the vehicle and the treated arm
    ax.plot([0.035, 0.035], [0.278, 0.120], color=S.INK, lw=S.LW_BOX)
    ax.plot([0.030, 0.040], [0.199, 0.199], color=S.INK, lw=0)  # spacer, keeps the join visible
    for yy in (0.278, 0.120):
        arrow(ax, 0.035, yy, 0.062, yy)
    ax.text(0.035, 0.320, "PDX 66799", fontsize=S.FS_CARTOON, color=S.INK, ha="left", va="bottom")
    for nm, (x, y, cond, name, sub) in nodes.items():
        col = RES_COL[cond]
        mouse(ax, x - 0.040, y + 0.004)
        tumour(ax, x - 0.046, y - 0.001, col=col)
        n_c = int((rc.condition == cond).sum())
        ax.text(x + 0.012, y + 0.032, name, fontsize=S.FS_CARTOON, color=col, ha="left", va="top")
        ax.text(x + 0.012, y + 0.002, sub, fontsize=S.FS_SUB, color=S.INK, ha="left", va="top")
        ax.text(x + 0.012, y - 0.026, f"{n_c:,} cells", fontsize=S.FS_SUB, color=S.INK,
                ha="left", va="top")
    ax.add_patch(Rectangle((0.45 - 0.072, 0.120 - 0.030), 0.144, 0.060, fc="white", ec=S.INK,
                           lw=S.LW_BOX, ls=(0, (2.4, 1.6))))
    ax.text(0.45, 0.120, "R2\nnot sequenced", fontsize=S.FS_CARTOON, color=S.INK, ha="center",
            va="center", linespacing=1.35)
    hist = (0, (1.8, 1.5))
    arrow(ax, 0.235, 0.120, 0.374, 0.120, ls=hist, lw=S.LW_BOX * 0.9)
    ax.text(0.305, 0.132, "R1* re-implanted", fontsize=S.FS_SUB, color=S.INK, ha="center",
            va="bottom")
    arrow(ax, 0.522, 0.120, 0.700, 0.120, ls=hist, lw=S.LW_BOX * 0.9)
    arrow(ax, 0.522, 0.134, 0.700, 0.262, ls=hist, lw=S.LW_BOX * 0.9)
    ax.text(0.615, 0.215, "one lineage, two arms", fontsize=S.FS_SUB, color=S.INK, ha="center",
            va="bottom", rotation=20)
    ax.text(1.0, 0.040, "R3.V is the passage-3 vehicle ARM of a lineage already treated in "
                        "passage 1 - not a drug-naive control.\nDashed lines are experimental "
                        "history, not an OT correspondence; R2 has no scRNA-seq and no OT result.",
            fontsize=S.FS_CARTOON, color=S.INK, ha="right", va="top", style="italic",
            linespacing=1.35)


# ------------------------------------------------------------------ panels b / e: joint UMAPs
def panel_umap(sh, x0, y0, w, h, d, letter_note=""):
    c = d["cells"]
    n_small = len(d["order"])
    top_h = h * 0.56
    row_y = y0 + h - top_h
    aw = (w - 0.36) / 3.0
    # b1 condition
    ax = sh.ax(x0, row_y, aw, top_h)
    umap_frame(ax, c, f"{d['short']}: {len(c):,} cells, one joint UMAP")
    cols = c.condition.map(d["col"]).values
    scatter(ax, c, cols, order=np.random.RandomState(0).permutation(len(c)))
    umap_axis_key(ax, c)
    # b2 sample
    ax2 = sh.ax(x0 + aw + 0.18, row_y, aw, top_h)
    samples = list(dict.fromkeys(c["sample"]))
    smap = {s: SAMPLE_COL[i % len(SAMPLE_COL)] for i, s in enumerate(samples)}
    umap_frame(ax2, c, f"Sample ({len(samples)} tumours)")
    scatter(ax2, c, c["sample"].map(smap).values,
            order=np.random.RandomState(1).permutation(len(c)))
    # b3 author annotation
    ax3 = sh.ax(x0 + 2 * (aw + 0.18), row_y, aw, top_h)
    umap_frame(ax3, c, "Authors' cluster (G1 cells)")
    scatter(ax3, c, c.author_cluster.map(CL_COL).fillna(NOCALL).values,
            order=np.argsort((c.author_cluster != "non_G1").values))

    # keys under the three
    kh = 0.52
    ka = sh.ax(x0, row_y - kh - 0.05, aw, kh)
    key(ka, [(d["name"][o], d["col"][o]) for o in d["order"]], dy=0.19,
        title="Condition" + (" (mg/kg)" if d["short"] == "Persistence" else ""))
    kb = sh.ax(x0 + aw + 0.18, row_y - kh - 0.05, aw, kh)
    half = (len(samples) + 1) // 2
    key(kb, [(s, smap[s]) for s in samples[:half]], x=0.0, dy=0.185, ms=3.4)
    if len(samples) > half:
        key2 = sh.ax(x0 + aw + 0.18 + aw * 0.47, row_y - kh - 0.05, aw * 0.53, kh)
        key(key2, [(s, smap[s]) for s in samples[half:]], x=0.0, dy=0.185 * half / max(
            1, len(samples) - half) if False else 0.185, ms=3.4)
    kc = sh.ax(x0 + 2 * (aw + 0.18), row_y - kh - 0.05, aw, kh)
    key(kc, [(f"cluster {k}", CL_COL[k]) for k in d["clusters"]] + [("not in the G1 set", CL_COL["non_G1"])],
        dy=0.155, ms=3.4)

    # small multiples, same coordinates
    sh_h = h - top_h - kh - 0.30
    sw = (w - 0.10 * (n_small - 1)) / n_small
    for i, cond in enumerate(d["order"]):
        axs = sh.ax(x0 + i * (sw + 0.10), y0, sw, sh_h)
        umap_frame(axs, c)
        axs.scatter(c.umap1, c.umap2, s=0.6, c=NOCALL, linewidths=0, rasterized=True)
        m = c.condition == cond
        axs.scatter(c.umap1[m], c.umap2[m], s=0.8, c=d["col"][cond], linewidths=0,
                    alpha=0.7, rasterized=True)
        axs.set_title(f"{d['name'][cond]}  n = {int(m.sum()):,}", fontsize=S.FS_SUB,
                      color=d["col"][cond], pad=1.6)


# ------------------------------------------------------------------ panels c / f: rejection overlays
def panel_rejection(sh, x0, y0, w, h, d, pairs):
    c = d["cells"]
    rows, cols_n = 2, len(pairs)
    cw = (w - 0.10 * (cols_n - 1)) / cols_n
    ch = (h - 0.34) / rows
    for j, p in enumerate(pairs):
        s_cond, t_cond = PAIR_SIDE_COND[p]
        for i, (side, cond) in enumerate((("source", s_cond), ("target", t_cond))):
            ax = sh.ax(x0 + j * (cw + 0.10), y0 + (rows - 1 - i) * (ch + 0.34), cw, ch)
            umap_frame(ax, c)
            ax.scatter(c.umap1, c.umap2, s=0.5, c=NOCALL, linewidths=0, rasterized=True)
            g = gate_series(c, p, side)
            m = g.notna()
            colr = np.where(g[m] > 0.5, RETAINED, REJECTED)
            o = np.argsort(g[m].values)  # rejected drawn on top
            ax.scatter(c.umap1[m].values[o], c.umap2[m].values[o], s=0.9,
                       c=colr[o], linewidths=0, alpha=0.75, rasterized=True)
            rej = 1 - g[m].mean()
            name = d["name"][cond]
            gate_note = "" if GATE[p][3] else "   MNN gate closed"
            ax.set_title(f"{p}  {side}{gate_note if i == 0 else ''}\n{name}   "
                         f"rejected {rej:.1%}", fontsize=S.FS_SUB,
                         color=(S.INK if GATE[p][3] or i else REJECTED), pad=1.8,
                         linespacing=1.3)
    ka = sh.ax(x0, y0 - 0.30, w, 0.24)
    blank(ka); ka.set_xlim(0, 1); ka.set_ylim(0, 1)
    for i, (lab, col) in enumerate((("retained", RETAINED), ("rejected", REJECTED),
                                    ("not on this side of the pair", NOCALL))):
        ka.plot([0.03 + i * 0.26], [0.55], marker="o", ms=4.2, color=col, mec="none")
        ka.text(0.055 + i * 0.26, 0.55, lab, fontsize=S.FS_LEGEND, color=S.INK,
                va="center", ha="left")


# ------------------------------------------------------------------ panel d: correspondence summary
def panel_correspondence(sh, x0, y0, w, h, d):
    """Side and replicate are encoded by SHAPE (filled / open), never by colour: colour in this figure
    already means condition, and a second colour meaning would have to be read twice."""
    c, pairs = d["cells"], d["pairs"]
    aw = (w - 0.78) / 3.0
    xs = np.arange(len(pairs))

    # d1 rejected fraction per pair, source and target as a dumbbell
    ax = sh.ax(x0, y0, aw, h)
    S.tidy(ax)
    for j, p in enumerate(pairs):
        sr = 1 - gate_series(c, p, "source").mean()
        tr = 1 - gate_series(c, p, "target").mean()
        ax.plot([j, j], [sr, tr], color=S.RULE, lw=S.LW_COMP, zorder=0)
        ax.plot([j], [sr], marker="o", ms=4.2, color=S.INK, mec="none")
        ax.plot([j], [tr], marker="o", ms=4.2, mfc="white", mec=S.INK, mew=0.8)
    ax.set_xticks(xs); ax.set_xticklabels(pairs, rotation=45, ha="right")
    ax.set_xlim(-0.6, len(pairs) - 0.4); ax.set_ylim(0, 1.0)
    ax.set_ylabel("rejected fraction", fontsize=S.FS_AXLAB)
    ax.set_title("Binary rejection gate, per side", fontsize=S.FS_TITLE, color=S.INK, pad=3)
    ax.tick_params(labelsize=S.FS_TICK)
    ax.plot([0.04], [0.955], marker="o", ms=4.2, color=S.INK, mec="none", transform=ax.transAxes,
            clip_on=False)
    ax.text(0.09, 0.955, "source side", transform=ax.transAxes, fontsize=S.FS_LEGEND,
            color=S.INK, va="center", ha="left")
    ax.plot([0.04], [0.865], marker="o", ms=4.2, mfc="white", mec=S.INK, mew=0.8,
            transform=ax.transAxes, clip_on=False)
    ax.text(0.09, 0.865, "target side", transform=ax.transAxes, fontsize=S.FS_LEGEND,
            color=S.INK, va="center", ha="left")

    # d2 effective coupling
    ax2 = sh.ax(x0 + aw + 0.39, y0, aw, h)
    S.tidy(ax2)
    frac = [MASS[p][0] / MASS[p][1] for p in pairs]
    ax2.bar(xs, frac, 0.6, color=["#A24A28" if not GATE[p][3] else "#4E8A6B" for p in pairs], lw=0)
    for x, f in zip(xs, frac):
        inside = f > 0.80
        ax2.text(x, f - 0.03 if inside else f + 0.025, f"{f:.1%}" if f < 0.1 else f"{f:.0%}",
                 ha="center", va="top" if inside else "bottom", fontsize=S.FS_ANNOT,
                 color="white" if inside else S.INK)
    ax2.set_xticks(xs); ax2.set_xticklabels(pairs, rotation=45, ha="right")
    ax2.set_ylim(0, 1.0)
    ax2.set_ylabel("active / total transported mass", fontsize=S.FS_AXLAB)
    ax2.set_title("Effective coupling", fontsize=S.FS_TITLE, color=S.INK, pad=3)
    ax2.tick_params(labelsize=S.FS_TICK)
    shown = sorted({GATE[p][3] for p in pairs})
    ytxt = 0.955
    for op in shown[::-1]:
        ax2.plot([0.04], [ytxt], marker="s", ms=3.8, color=("#4E8A6B" if op else "#A24A28"),
                 mec="none", transform=ax2.transAxes, clip_on=False)
        ax2.text(0.09, ytxt, "MNN correction gate " + ("open" if op else "closed"),
                 transform=ax2.transAxes, fontsize=S.FS_LEGEND, color=S.INK, va="center", ha="left")
        ytxt -= 0.09

    # d3 source rejection split by replicate (persistence) or by tumour (resistance)
    ax3 = sh.ax(x0 + 2 * (aw + 0.39), y0, aw, h)
    S.tidy(ax3)
    by = "rep" if d["short"] == "Persistence" else "sample"
    groups = list(dict.fromkeys(c[by]))
    fills = [S.INK, "white"] + [S.NEUTRAL] * 8
    for j, p in enumerate(pairs):
        g = gate_series(c, p, "source"); m = g.notna()
        t = (1 - g[m].groupby(c[by][m]).mean())
        ax3.plot([j, j], [t.min(), t.max()], color=S.RULE, lw=S.LW_COMP, zorder=0)
        for gg, v in t.items():
            i = groups.index(gg)
            ax3.plot([j], [v], marker="o", ms=4.2, mfc=fills[i % len(fills)],
                     mec=S.INK, mew=0.8 if fills[i % len(fills)] == "white" else 0)
    ax3.set_xticks(xs); ax3.set_xticklabels(pairs, rotation=45, ha="right")
    ax3.set_xlim(-0.6, len(pairs) - 0.4); ax3.set_ylim(0, 1.0)
    ax3.set_ylabel("rejected fraction, source side", fontsize=S.FS_AXLAB)
    ax3.set_title(f"Source rejection split by {'replicate' if by == 'rep' else 'tumour'}",
                  fontsize=S.FS_TITLE, color=S.INK, pad=3)
    ax3.tick_params(labelsize=S.FS_TICK)
    for i, gname in enumerate(groups[:2]):
        ax3.plot([0.04], [0.955 - i * 0.09], marker="o", ms=4.2, mfc=fills[i], mec=S.INK,
                 mew=0.8 if fills[i] == "white" else 0, transform=ax3.transAxes, clip_on=False)
        ax3.text(0.09, 0.955 - i * 0.09, gname, transform=ax3.transAxes, fontsize=S.FS_LEGEND,
                 color=S.INK, va="center", ha="left")


# ------------------------------------------------------------------ panel g: gate and coupling diagnostics
def panel_g(sh, x0, y0, w, h, compact=False):
    pairs = PER_PAIRS + RES_PAIRS
    aw = (w - 0.45) / 2.0
    ax = sh.ax(x0, y0, aw, h)
    S.tidy(ax)
    ys = np.arange(len(pairs))[::-1]
    for y, p in zip(ys, pairs):
        obs, ref, dis, op = GATE[p]
        ax.plot([dis, ref], [y, y], color=S.GUIDE, lw=1.4, solid_capstyle="round", zorder=0)
        ax.plot([dis], [y], marker="|", ms=5, color=S.INK, mew=0.9)
        ax.plot([ref], [y], marker="|", ms=5, color=S.INK, mew=0.9)
        ax.plot([obs], [y], marker="o", ms=4.4, color=("#4E8A6B" if op else "#A24A28"), mec="none")
    ax.set_yticks(ys); ax.set_yticklabels(pairs, fontsize=S.FS_TICK)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("symmetric min MNN statistic", fontsize=S.FS_AXLAB)
    ax.set_title("MNN correction gate: observed against its two references",
                 fontsize=S.FS_TITLE, color=S.INK, pad=3)
    ax.tick_params(labelsize=S.FS_TICK)
    ky, kx = 1.055, 0.70
    if not compact:
        ax.plot([kx], [ky], marker="o", ms=4.2, color="#4E8A6B", mec="none",
                transform=ax.transAxes, clip_on=False)
        ax.text(kx + 0.03, ky, "gate open", transform=ax.transAxes, ha="left", va="center",
                fontsize=S.FS_LEGEND, color=S.INK)
        ax.plot([kx], [ky - 0.07], marker="o", ms=4.2, color="#A24A28", mec="none",
                transform=ax.transAxes, clip_on=False)
        ax.text(kx + 0.03, ky - 0.07, "gate closed", transform=ax.transAxes, ha="left",
                va="center", fontsize=S.FS_LEGEND, color=S.INK)
        ax.plot([kx], [ky - 0.14], marker="|", ms=5, color=S.INK, mew=0.9,
                transform=ax.transAxes, clip_on=False)
        ax.text(kx + 0.03, ky - 0.14, "within-side and disjoint references",
                transform=ax.transAxes, ha="left", va="center", fontsize=S.FS_LEGEND,
                color=S.INK)

    ax2 = sh.ax(x0 + aw + 0.45, y0, aw, h)
    S.tidy(ax2)
    for y, p in zip(ys, pairs):
        a, t = MASS[p]
        ax2.barh([y], [t], height=0.56, color=S.GUIDE, lw=0)
        ax2.barh([y], [a], height=0.56, color=("#4E8A6B" if GATE[p][3] else "#A24A28"), lw=0)
        ax2.text(t + 0.012, y, f"{a / t:.1%}" if a / t < 0.1 else f"{a / t:.0%}",
                 va="center", ha="left", fontsize=S.FS_ANNOT, color=S.INK)
        if not M4E_INFERENCE_VALID[p]:
            ax2.text(-0.015, y, "*", va="center", ha="right", fontsize=S.FS_TABLE, color=S.INK)
    ax2.set_yticks(ys); ax2.set_yticklabels(pairs, fontsize=S.FS_TICK)
    ax2.set_xlim(0, 1.0)
    ax2.set_xlabel("transported mass", fontsize=S.FS_AXLAB)
    ax2.set_title("Active (retained-to-retained) against total mass",
                  fontsize=S.FS_TITLE, color=S.INK, pad=3)
    ax2.tick_params(labelsize=S.FS_TICK)
    if not compact:
        ax2.text(0.98, 1.055,
                 "* held-out M4-R inference validation did not pass; the unit is kept",
                 transform=ax2.transAxes, ha="right", va="center", fontsize=S.FS_LEGEND,
                 color=S.INK)


# ------------------------------------------------------------------ panel h: the authors' features
def panel_h(sh, x0, y0, w, h, data):
    """Descriptive consistency with what the authors published. Every number names its pair, side,
    condition, tumour and n; nothing here is a test and no cells are pooled across conditions."""
    c = data["res"]["cells"]
    aw = (w - 0.66) / 4.0
    top_h = h * 0.50

    for i, g in enumerate(("SOX17", "CD44")):
        ax = sh.ax(x0 + i * (aw + 0.22), y0 + h - top_h, aw, top_h)
        umap_frame(ax, c, f"{g}")
        v = c[f"expr__{g}"].values
        zero = v <= 0
        ax.scatter(c.umap1[zero], c.umap2[zero], s=0.7, c=NOCALL, linewidths=0, rasterized=True)
        o = np.argsort(v[~zero])
        sc = ax.scatter(c.umap1[~zero].values[o], c.umap2[~zero].values[o], s=0.9,
                        c=v[~zero][o], cmap="YlGnBu", linewidths=0, rasterized=True)
        cax = sh.ax(x0 + i * (aw + 0.22) + aw * 0.18, y0 + h - top_h - 0.17, aw * 0.64, 0.055)
        cb = ax.figure.colorbar(sc, cax=cax, orientation="horizontal")
        cb.ax.tick_params(labelsize=S.FS_TICK, length=1.6, width=S.LW_AXIS, pad=1.2)
        cb.outline.set_linewidth(S.LW_AXIS)
        cb.set_label("log CP10k  (grey: not detected)", fontsize=S.FS_SUB, labelpad=1.5)

    # per-tumour distribution of the two markers
    ax3 = sh.ax(x0 + 2 * (aw + 0.22), y0 + h - top_h, aw * 2 + 0.22, top_h)
    S.tidy(ax3)
    order = ["V1", "V2", "R1.1", "R1.2", "R3.V", "R3.1", "R3.2"]
    for g, col, off in (("SOX17", "#3C6E9E", -0.18), ("CD44", "#A24A28", 0.18)):
        for j, smp in enumerate(order):
            v = c.loc[c["sample"] == smp, f"expr__{g}"].values
            parts = ax3.violinplot([v], positions=[j + off], widths=0.32, showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(col); b.set_alpha(0.55); b.set_edgecolor("none")
            ax3.plot([j + off - 0.11, j + off + 0.11], [np.median(v)] * 2, color=S.INK,
                     lw=S.LW_COMP)
    ax3.set_xticks(np.arange(len(order)))
    ax3.set_xticklabels([f"{smp}\nn = {int((c['sample'] == smp).sum()):,}" for smp in order],
                        fontsize=S.FS_TICK, linespacing=1.3)
    ax3.set_xlim(-0.6, len(order) - 0.4)
    ax3.set_ylabel("log CP10k", fontsize=S.FS_AXLAB)
    ax3.set_title("SOX17 and CD44 in each tumour", fontsize=S.FS_TITLE, color=S.INK, pad=10)
    ax3.tick_params(labelsize=S.FS_TICK)
    for k, (g, col) in enumerate((("SOX17", "#3C6E9E"), ("CD44", "#A24A28"))):
        ax3.plot([0.30 + k * 0.16], [1.045], marker="s", ms=3.8, color=col, mec="none",
                 transform=ax3.transAxes, clip_on=False)
        ax3.text(0.325 + k * 0.16, 1.045, g, transform=ax3.transAxes, fontsize=S.FS_LEGEND,
                 color=S.INK, va="center", ha="left")

    # rejection of the R3 target side, within each authors' cluster, per tumour
    ax4 = sh.ax(x0, y0, w, h * 0.33)
    S.tidy(ax4)
    sub = c[c.condition == "res_R3"]
    cls = [k for k in ["5", "6", "7", "8", "9", "non_G1"] if (sub.author_cluster == k).any()]
    width, fills = 0.36, {"R3.1": S.INK, "R3.2": "white"}
    for i, smp in enumerate(["R3.1", "R3.2"]):
        vals, ns = [], []
        for k in cls:
            m = (sub["sample"] == smp) & (sub.author_cluster == k)
            g = gate_series(sub[m], "V-R3", "target")
            vals.append(1 - g.mean() if m.sum() else np.nan); ns.append(int(m.sum()))
        xpos = np.arange(len(cls)) + (i - 0.5) * width
        ax4.bar(xpos, vals, width, facecolor=fills[smp], edgecolor=S.INK, lw=S.LW_BOX)
        for x, v, nn in zip(xpos, vals, ns):
            ax4.text(x, (v if np.isfinite(v) else 0) + 0.03, f"{nn:,}", ha="center", va="bottom",
                     fontsize=S.FS_ANNOT, color=S.INK, rotation=90)
    ax4.set_xticks(np.arange(len(cls)))
    ax4.set_xticklabels([f"cluster {k}" if k != "non_G1" else "not in the G1 set" for k in cls],
                        fontsize=S.FS_TICK)
    ax4.set_ylim(0, 1.18)
    ax4.set_yticks([0, 0.5, 1.0])
    ax4.set_ylabel("rejected fraction", fontsize=S.FS_AXLAB)
    ax4.set_title("V-R3, target side: rejection inside each of the authors' clusters, "
                  "split by passage-3 tumour (numbers are cells)",
                  fontsize=S.FS_TITLE, color=S.INK, pad=3)
    ax4.tick_params(labelsize=S.FS_TICK)
    for i, smp in enumerate(["R3.1", "R3.2"]):
        ax4.add_patch(Rectangle((0.015, 0.90 - i * 0.14), 0.016, 0.10, transform=ax4.transAxes,
                                facecolor=fills[smp], edgecolor=S.INK, lw=S.LW_BOX, clip_on=False))
        ax4.text(0.038, 0.95 - i * 0.14, smp, transform=ax4.transAxes, fontsize=S.FS_LEGEND,
                 color=S.INK, va="center", ha="left")


# ------------------------------------------------------------------ compact pieces for composites
def mini_umap_condition(sh, x, y, w, h, d, axis_cue=False):
    c = d["cells"]
    ax = sh.ax(x, y, w, h)
    umap_frame(ax, c, f"{d['short']}  {len(c):,} cells")
    scatter(ax, c, c.condition.map(d["col"]).values, s=0.9,
            order=np.random.RandomState(0).permutation(len(c)))
    if axis_cue:
        umap_axis_key(ax, c)
    xs = np.linspace(0.04, 0.96, len(d["order"]))
    for x, cond in zip(xs, d["order"]):
        ax.text(x, -0.045, d["name"][cond], transform=ax.transAxes, fontsize=S.FS_SUB,
                color=d["col"][cond], va="top", ha="center")
    return ax


def mini_rejection_row(sh, x, y, w, h, d, pairs, side="source"):
    c = d["cells"]
    cw = (w - 0.09 * (len(pairs) - 1)) / len(pairs)
    for j, p in enumerate(pairs):
        ax = sh.ax(x + j * (cw + 0.09), y, cw, h)
        umap_frame(ax, c)
        ax.scatter(c.umap1, c.umap2, s=0.4, c=NOCALL, linewidths=0, rasterized=True)
        g = gate_series(c, p, side); m = g.notna()
        o = np.argsort(g[m].values)
        ax.scatter(c.umap1[m].values[o], c.umap2[m].values[o], s=0.7,
                   c=np.where(g[m] > 0.5, RETAINED, REJECTED)[o], linewidths=0, alpha=0.75,
                   rasterized=True)
        sr = 1 - g[m].mean()
        tr = 1 - gate_series(c, p, "target").mean()
        closed = "" if GATE[p][3] else "  gate closed"
        ax.set_title(f"{p}{closed}\nsource {sr:.0%}   target {tr:.0%}", fontsize=S.FS_SUB,
                     color=(S.INK if GATE[p][3] else REJECTED), pad=1.6, linespacing=1.3)


# ------------------------------------------------------------------ sheets
def sheet_a(data, out, v):
    S.apply(); sh = S.Sheet(7.2, 4.1)
    sh.panel("a", 0.04, 4.04)
    panel_a(sh, 0.42, 0.10, 6.70, 3.86, data)
    sh.save(out, f"franca_panel_a_{v}")


def sheet_umap(data, out, v, which, letter):
    S.apply(); sh = S.Sheet(7.2, 3.9)
    sh.panel(letter, 0.04, 3.84)
    panel_umap(sh, 0.42, 0.34, 6.70, 3.42, data[which])
    sh.save(out, f"franca_panel_{letter}_{v}")


def sheet_rej(data, out, v, which, letter, pairs):
    S.apply(); sh = S.Sheet(7.2, 3.6)
    sh.panel(letter, 0.04, 3.54)
    panel_rejection(sh, 0.42, 0.50, 6.70, 2.92, data[which], pairs)
    sh.save(out, f"franca_panel_{letter}_{v}")


def sheet_corr(data, out, v, which, letter):
    S.apply(); sh = S.Sheet(7.2, 2.15)
    sh.panel(letter, 0.04, 2.09)
    panel_correspondence(sh, 0.60, 0.62, 6.40, 1.34, data[which])
    sh.save(out, f"franca_panel_{letter}_{v}")


def sheet_g(data, out, v):
    S.apply(); sh = S.Sheet(7.2, 2.9)
    sh.panel("g", 0.04, 2.84)
    panel_g(sh, 0.70, 0.52, 6.30, 2.18)
    sh.save(out, f"franca_panel_g_{v}")


def sheet_h(data, out, v):
    S.apply(); sh = S.Sheet(7.2, 4.2)
    sh.panel("h", 0.04, 4.14)
    panel_h(sh, 0.56, 0.52, 6.46, 3.46, data)
    sh.save(out, f"franca_panel_h_{v}")


SHEETS = {
    "a": lambda d, o, v: sheet_a(d, o, v),
    "b": lambda d, o, v: sheet_umap(d, o, v, "per", "b"),
    "c": lambda d, o, v: sheet_rej(d, o, v, "per", "c", PER_MAIN),
    "d": lambda d, o, v: sheet_corr(d, o, v, "per", "d"),
    "e": lambda d, o, v: sheet_umap(d, o, v, "res", "e"),
    "f": lambda d, o, v: sheet_rej(d, o, v, "res", "f", RES_PAIRS),
    "g": lambda d, o, v: sheet_g(d, o, v),
    "h": lambda d, o, v: sheet_h(d, o, v),
}


def composite_main(data, out, v):
    """One page: the design, then the persistence line, then the resistance line, then the
    diagnostics. Every pair is reported in full in the per-panel files and in the tables."""
    S.apply(); sh = S.Sheet(7.2, 10.8)

    sh.panel("a", 0.04, 10.74)
    panel_a(sh, 0.42, 8.10, 6.70, 2.58, data)

    sh.panel("b", 0.04, 7.92)
    mini_umap_condition(sh, 0.42, 6.18, 1.60, 1.60, data["per"], axis_cue=True)
    sh.panel("c", 2.18, 7.92)
    mini_rejection_row(sh, 2.50, 6.18, 4.62, 1.60, data["per"], PER_MAIN, "source")
    sh.text(0.42, 6.02, "Persistence, source side of each vehicle-to-dose pair on the joint UMAP: "
                        "retained grey, rejected red, cells not on this side pale",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="top")

    sh.panel("d", 0.04, 5.82)
    panel_correspondence(sh, 0.60, 4.52, 6.40, 1.12, data["per"])

    sh.panel("e", 0.04, 3.86)
    mini_umap_condition(sh, 0.42, 2.26, 1.45, 1.45, data["res"])
    sh.panel("f", 2.05, 3.86)
    mini_rejection_row(sh, 2.37, 2.26, 4.75, 1.45, data["res"], RES_PAIRS, "source")
    sh.text(0.42, 2.12, "Resistance, source side of each pair on its own joint UMAP; three of the "
                        "four MNN correction gates are closed",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="top")

    sh.panel("g", 0.04, 1.92)
    panel_g(sh, 0.72, 0.62, 6.28, 1.14, compact=True)
    sh.text(0.42, 0.24, "Dot and bar colour in g is the MNN correction gate, one decision per "
                        "pair:", fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.text(2.70, 0.24, "open", fontsize=S.FS_SUB, color="#4E8A6B", ha="left", va="bottom")
    sh.text(2.98, 0.24, "or", fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.text(3.14, 0.24, "closed", fontsize=S.FS_SUB, color="#A24A28", ha="left", va="bottom")
    sh.text(3.52, 0.24, "; the ticks are its within-side and disjoint references. A closed gate "
                        "rejects no cell by itself.", fontsize=S.FS_SUB, color=S.INK,
            ha="left", va="bottom")
    sh.text(0.42, 0.08, "* held-out M4-R inference validation did not pass; the unit is kept and "
                        "reported. Grey bars are total transported mass, filled bars the active "
                        "(retained-to-retained) part.",
            fontsize=S.FS_SUB, color=S.INK, ha="left", va="bottom")
    sh.save(out, f"FrancaPDX_main_{v}")


def composite_experiment(data, out, v, which):
    """One experiment per sheet: its joint UMAP, every one of its pairs, and its summaries."""
    d = data[which]
    pairs = d["pairs"]
    tall = 3.9 + 3.6 + 2.15
    S.apply(); sh = S.Sheet(7.2, tall)
    y = tall
    sh.panel("a", 0.04, y - 0.06)
    panel_umap(sh, 0.42, y - 3.56, 6.70, 3.42, d)
    y -= 3.9
    sh.panel("b", 0.04, y - 0.06)
    panel_rejection(sh, 0.42, y - 3.10, 6.70, 2.92, d, pairs)
    y -= 3.6
    sh.panel("c", 0.04, y - 0.06)
    panel_correspondence(sh, 0.60, y - 1.72, 6.40, 1.34, d)
    sh.save(out, f"FrancaPDX_{'persistence' if which == 'per' else 'resistance'}_{v}")


def write_tables(data, out):
    """The two deliverable tables: the joint UMAP coordinates with cell ids, and one row per
    (pair, side) carrying every number this figure draws. Read from the pipeline output only."""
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
                rows.append(dict(
                    experiment=("persistence" if which == "per" else "resistance"), pair=p_,
                    side=side, condition=cond, cells=int(m.sum()),
                    rejected=int((g[m] < 0.5).sum()),
                    rejected_fraction=round(1 - g[m].mean(), 4),
                    mnn_gate="open" if op else "closed", mnn_obs=obs, mnn_within_side_ref=ref,
                    mnn_disjoint_ref=dis, active_mass=act, total_mass=tot,
                    active_over_total=round(act / tot, 4),
                    m4e_inference_valid=M4E_INFERENCE_VALID[p_],
                    rejected_fraction_by_group="; ".join(f"{k}={v}" for k, v in strat.items())))
    t = pd.DataFrame(rows)
    t.to_csv(out / "franca_pair_results.tsv", sep="\t", index=False)
    print(f"  wrote franca_pair_results.tsv  {len(t)} rows "
          f"({t.pair.nunique()} pairs x 2 sides) and the two UMAP coordinate tables")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--analysis", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", nargs="*", default=None)
    p.add_argument("--version", default="V1")
    p.add_argument("--tables", action="store_true", help="write the deliverable tables as well")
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
    if not a.only or "per" in a.only:
        print("== composite persistence"); composite_experiment(data, a.out, a.version, "per")
    if not a.only or "res" in a.only:
        print("== composite resistance"); composite_experiment(data, a.out, a.version, "res")


if __name__ == "__main__":
    main()

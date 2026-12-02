"""Panel a (experimental design) for the ConfidenceOT-UOT framework figures: one schematic per application, drawn on an
equal-aspect axis in inches so cell and heart glyphs stay round. Cell numbers are read from the exported tables (unique
cells per condition); times, doses and replicate structure are the experimental metadata."""
from __future__ import annotations

import numpy as np
from matplotlib.patches import Circle, FancyBboxPatch, Polygon, Rectangle, Wedge

from common import fs, gl

SHOWN = fs.TGT


def _ax(sh, box, title="Design (schematic)"):
    x0, y0, x1, y1 = box
    sh.panel("a", x0, y0, x1, y1, title)
    W, H = x1 - x0 - 0.10, y1 - y0 - 0.32
    ax = sh.ax(x0 + 0.05, y0 + 0.04, W, H); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); fs.blank(ax)
    ax.add_patch(FancyBboxPatch((0.01, 0.01), W - 0.02, H - 0.02, boxstyle="round,pad=0,rounding_size=0.05", fc="#FAFAFA",
                                ec=fs.NEUTRAL, lw=0.6, ls=(0, (2.5, 1.8)), zorder=0))
    return ax, W, H


def _counts(app, col="condition"):
    c = app.cells.drop_duplicates("cell")
    return c.groupby(col).size().to_dict()


def _txt(ax, x, y, s, size=4.9, color=fs.INK, ha="center", va="center", **kw):
    ax.text(x, y, s, ha=ha, va=va, fontsize=size, color=color, linespacing=1.1, zorder=6, **kw)


def _axis(ax, x0, x1, y, ticks, label):
    ax.plot([x0, x1], [y, y], color=fs.RULE, lw=0.6, zorder=2)
    gl.arrow(ax, x1 - 0.02, y, x1 + 0.06, y, color=fs.RULE, lw=0.6, ms=4)
    for x, t in ticks:
        ax.plot([x, x], [y - 0.025, y + 0.025], color=fs.RULE, lw=0.6, zorder=2)
        _txt(ax, x, y - 0.075, t, size=4.7)
    _txt(ax, (x0 + x1) / 2, y - 0.17, label, size=4.8)


def _unit_arrow(ax, x0, y0, x1, y1, shown=False, label=None, rad=0.0, dy_label=0.07):
    from matplotlib.patches import FancyArrowPatch
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=1.3 if shown else 0.6,
                                 color=SHOWN if shown else fs.RULE, connectionstyle=f"arc3,rad={rad}", zorder=3, shrinkA=0, shrinkB=0))
    if label:
        _txt(ax, (x0 + x1) / 2, (y0 + y1) / 2 + dy_label, label, size=4.6, color=SHOWN if shown else fs.INK)


def _heart(ax, x, y, s, injured=False, color="#E9C9C9", ec=fs.INK):
    """Simple ventricle glyph: rounded body with a pointed apex; injury = red wedge at the apex."""
    body = Polygon([(x - s, y + 0.25 * s), (x - 0.75 * s, y + 0.9 * s), (x, y + 0.55 * s), (x + 0.75 * s, y + 0.9 * s), (x + s, y + 0.25 * s),
                    (x, y - s)], closed=True, fc=color, ec=ec, lw=0.5, zorder=4, joinstyle="round")
    ax.add_patch(body)
    if injured:
        ax.add_patch(Polygon([(x - 0.35 * s, y - 0.45 * s), (x + 0.35 * s, y - 0.45 * s), (x, y - s)], closed=True, fc=fs.REJECT, ec="none", zorder=5))


def _wells(ax, x, y, n, color, s=0.035):
    for k in range(n):
        ax.add_patch(Rectangle((x - n * s * 0.6 + k * s * 1.2, y), s, s, fc=gl.tint(color, 0.5), ec=color, lw=0.3, zorder=4))


# --------------------------------------------------------------------------------------------------------------- apps
def sciplex2(sh, app, box):
    ax, W, H = _ax(sh, box)
    n = _counts(app)
    _txt(ax, W / 2, H - 0.10, "A549 lung adenocarcinoma, 24 h drug exposure, hashed wells", size=5.0)
    xv, yv = 0.33, 1.05
    gl.cell_cluster(ax, xv, yv, fs.SRC, n=5, r=0.045, spread=0.09, seed=2)
    _txt(ax, xv, yv - 0.18, "vehicle", color=fs.SRC, size=5.0); _txt(ax, xv, yv - 0.28, f"{n.get('0', 0):,} cells", size=4.6)
    _wells(ax, xv, yv - 0.42, 6, fs.SRC)
    doses = [("5", 1.30, 1.55), ("10", 1.30, 1.05), ("50", 1.30, 0.58)]
    for d, x, y in doses:
        col = {"5": "#E0B98A", "10": fs.TGT, "50": "#6B3D12"}[d]
        gl.cell_cluster(ax, x, y, col, n=4, r=0.04, spread=0.075, seed=int(d))
        _txt(ax, x + 0.15, y + 0.02, f"{d} µM\n{n.get(d, 0):,} cells", size=4.7, ha="left")
        _wells(ax, x, y - 0.14, 6, col, s=0.028)
        _unit_arrow(ax, xv + 0.13, yv, x - 0.12, y, shown=(d == "10"))
    _txt(ax, 0.80, 1.62, "Nutlin-3a (MDM2 inhibitor)", size=4.7)
    _txt(ax, 1.95, 1.05, "↑\ndose", size=4.7)
    _txt(ax, W / 2, 0.30, "OT unit = vehicle -> one dose (same 24 h);\nconcentration, not time. Highlighted: 10 µM.", size=4.6)
    _txt(ax, W / 2, 0.10, "control drug: Dex 1-100 µM (panel k)", size=4.6)


def zebrafish(sh, app, box):
    ax, W, H = _ax(sh, box)
    n = _counts(app); hearts = app.cells.drop_duplicates("cell").groupby("condition")["orig.ident"].nunique().to_dict() if "orig.ident" in app.cells else {}
    _txt(ax, W / 2, H - 0.10, "adult heart, ventricular cryoinjury (Hu 2022)", size=5.0)
    pos = {"Ctrl": (0.28, "uninjured", False), "3dpi": (1.03, "3 dpi", True), "7dpi": (1.78, "7 dpi", True)}
    yh = 1.30
    for k, (cond, (x, lab, inj)) in enumerate(pos.items()):
        _heart(ax, x, yh, 0.15, injured=inj)
        _txt(ax, x, yh - 0.28, f"{n.get(cond, 0):,} cells", size=4.6)
        _txt(ax, x, yh - 0.38, f"{hearts.get(cond, '?')} hearts", size=4.6)
    _unit_arrow(ax, 0.48, yh + 0.05, 0.83, yh + 0.05, label="unit 1", dy_label=0.08)
    _unit_arrow(ax, 1.23, yh + 0.05, 1.58, yh + 0.05, shown=True, label="unit 2 (shown)", dy_label=0.08)
    _axis(ax, 0.15, 1.95, 0.68, [(0.28, "0"), (1.03, "3"), (1.78, "7")], "days after cryoinjury")
    _txt(ax, W / 2, 0.30, "cells in the OT units: 4,000 per side per unit (seeded;\nevery injury fibroblast kept). OT fitted on RNA only.", size=4.6)
    _txt(ax, W / 2, 0.10, "lineage (scar trees, Cre tracing) = published evidence", size=4.6)


def iwr1(sh, app, box):
    ax, W, H = _ax(sh, box)
    n = _counts(app); hearts = app.cells.drop_duplicates("cell").groupby("condition")["orig.ident"].nunique().to_dict() if "orig.ident" in app.cells else {}
    _txt(ax, W / 2, H - 0.10, "injured hearts, harvested at 7 dpi (Hu 2022)", size=5.0)
    for x, cond, col, lab in ((0.45, "NULL", fs.SRC, "morphine"), (1.60, "IWR1", fs.TGT, "morphine + IWR-1")):
        _heart(ax, x, 1.25, 0.16, injured=True, color=gl.tint(col, 0.35))
        _txt(ax, x, 1.55, lab, color=col, size=5.0)
        _txt(ax, x, 0.98, f"{hearts.get(cond, '?')} hearts, {n.get(cond, 0):,} cells", size=4.6)
    _unit_arrow(ax, 0.68, 1.25, 1.37, 1.25, shown=True, label="OT unit", dy_label=0.08)
    gl.pill(ax, 0.72, 0.62, 0.66, 0.16, "IWR-1: Wnt inhibitor", fs.TGT, fs_=4.6)
    _txt(ax, W / 2, 0.30, "same dpi, different treatment: not a time course;\n3 dpi unit in source data", size=4.6)
    _txt(ax, W / 2, 0.10, "4,000 cells per side (seeded)", size=4.6)


def kang(sh, app, box):
    ax, W, H = _ax(sh, box)
    n = _counts(app)
    _txt(ax, W / 2, H - 0.10, "PBMC of 8 lupus donors (Kang 2018)", size=5.0)
    donors = ["101", "107", "1015", "1016", "1039", "1244", "1256", "1488"]
    for k, d in enumerate(donors):
        x = 0.22 + k * 0.235
        shown = d == "1488"
        for y, col in ((1.48, fs.SRC), (0.98, fs.TGT)):
            ax.add_patch(Circle((x, y), 0.075, fc=gl.tint(col, 0.45), ec=SHOWN if shown else col, lw=1.0 if shown else 0.4, zorder=4))
        gl.arrow(ax, x, 1.39, x, 1.08, color=SHOWN if shown else fs.RULE, lw=1.0 if shown else 0.5, ms=4)
        _txt(ax, x, 0.84, d, size=4.6, color=SHOWN if shown else fs.INK)
    _txt(ax, W / 2, 1.66, f"control, {n.get('ctrl', 0):,} cells", size=4.7, color=fs.SRC)
    _txt(ax, W / 2, 0.68, f"IFN-β 6 h (same donor), {n.get('stim', 0):,} cells", size=4.7, color=fs.TGT)
    _txt(ax, W / 2, 0.34, "one OT unit per donor (control -> stimulated);\nshown: donor 1488; panels k, l: all donors", size=4.6)
    _txt(ax, W / 2, 0.10, "no cell-level origin truth", size=4.6)


def larry(sh, app, box):
    ax, W, H = _ax(sh, box)
    n = _counts(app)
    _txt(ax, W / 2, H - 0.10, "LARRY: barcoded mouse LK progenitors (Weinreb 2020)", size=5.0)
    y = 1.20
    xs = (0.22, 0.75, 1.30, 1.82)
    for x, lab, col in zip(xs, ("day 0\nbarcoding", "day 2", "day 4", "day 6"), (fs.NEUTRAL, fs.SRC, fs.TGT, "#6B3D12")):
        gl.cell_cluster(ax, x, y, col, n=4, r=0.045, spread=0.085, seed=int(x * 10))
        _txt(ax, x, y - 0.20, lab, size=4.7)
    for k, c in enumerate(("#B07AA1", "#7FB07F", "#C9A54B")):
        ax.add_patch(Rectangle((0.14 + k * 0.06, y + 0.16), 0.04, 0.10, fc=c, ec="none", zorder=5))
    _txt(ax, 0.22, y + 0.36, "lentiviral\nbarcodes", size=4.6)
    gl.arrow(ax, 0.34, y, 0.61, y, color=fs.RULE, lw=0.6, ms=4)
    _unit_arrow(ax, 0.88, y + 0.03, 1.17, y + 0.03, shown=True, label="shown", dy_label=0.08)
    _unit_arrow(ax, 0.88, y - 0.08, 1.70, y - 0.08, rad=-0.35)
    _axis(ax, 0.12, 1.95, 0.62, [(x, t) for x, t in zip(xs, ("0", "2", "4", "6"))], "days in culture")
    _txt(ax, W / 2, 0.26, "OT units day 2 -> 4 and day 2 -> 6, 4,000 cells per side;\ntruth = Neu / Mono share of a cell's barcode sisters", size=4.6)
    _txt(ax, W / 2, 0.08, "barcodes never used in fitting", size=4.6)


def franca_escalation(sh, app, box):
    ax, W, H = _ax(sh, box)
    n = _counts(app)
    _txt(ax, W / 2, H - 0.10, "Kuramochi (HGSOC) + olaparib escalation (França 2024)", size=5.0)
    st = ["C", "T1", "T2.5", "T5", "T10", "T20", "T40", "T80", "T160", "T320"]
    dose = ["0", "1", "2.5", "5", "10", "20", "40", "80", "160", "320"]
    days = [6, 16, 39, 69, 119, 139, 179, 224, 271, 311]
    xs = 0.20 + np.arange(10) * 0.19; ys = 0.75 + np.arange(10) * 0.085
    for k in range(9):
        ax.plot([xs[k], xs[k + 1], xs[k + 1]], [ys[k], ys[k], ys[k + 1]], color=fs.RULE, lw=0.6, zorder=2)
    for k, (s, d) in enumerate(zip(st, dose)):
        shown = s in ("T80", "T160")
        ax.add_patch(Circle((xs[k], ys[k]), 0.045, fc=gl.tint(SHOWN if shown else fs.SRC, 0.5), ec=SHOWN if shown else fs.SRC, lw=0.9 if shown else 0.4, zorder=4))
        _txt(ax, xs[k] - 0.02, ys[k] + 0.10, d, size=4.5)
        if k % 3 == 0 or k == 9:
            _txt(ax, xs[k], 0.55, f"{days[k]}", size=4.5)
    _unit_arrow(ax, xs[7] + 0.02, ys[7] - 0.07, xs[8] + 0.01, ys[8] - 0.07, shown=True, rad=0.5)
    _txt(ax, (xs[7] + xs[8]) / 2 + 0.03, ys[7] - 0.17, "shown", size=4.6, color=SHOWN)
    _txt(ax, 0.10, 1.62, "olaparib (µM), stepwise escalation", size=4.7, ha="left")
    _txt(ax, W / 2, 0.44, "reported culture day (stages 1, 4, 7, 10)", size=4.6)
    _txt(ax, W / 2, 0.25, "each stage seeds the next; one inDrop sample per stage;\nOT unit = adjacent pair (+ naive -> 10 / 320 µM)", size=4.6)
    _txt(ax, W / 2, 0.08, "A375 + dabrafenib, PC9 + osimertinib: panel k", size=4.6)


def franca_acute(sh, app, box):
    ax, W, H = _ax(sh, box)
    n = _counts(app)
    _txt(ax, W / 2, H - 0.10, "Kuramochi + olaparib, 10x (França 2024)", size=5.0)
    gl.cell_cluster(ax, 0.30, 1.10, fs.SRC, n=5, r=0.045, spread=0.09, seed=3)
    _txt(ax, 0.30, 0.86, f"naive C\n{n.get('C', 0):,} cells", size=4.7, color=fs.SRC)
    for y, lab, conds, col, how in ((1.52, "acute persisters (P)", ("T10.P", "T320.P"), "#B4702A", "9 days at\none dose"),
                                    (0.68, "adapted lines (A)", ("T10.A", "T320.A"), "#6C3A6B", "stepwise\nescalation")):
        gl.cell_cluster(ax, 1.55, y, col, n=4, r=0.04, spread=0.075, seed=int(y * 10))
        _txt(ax, 1.55, y + 0.19, lab, size=4.8, color=col)
        _txt(ax, 1.55, y - 0.20, " | ".join(f"{c.split('.')[0][1:]} µM: {n.get(c, 0):,}" for c in conds), size=4.5)
        _unit_arrow(ax, 0.44, 1.10, 1.41, y, shown=(conds[1] == "T320.P"))
        _txt(ax, 0.92, (1.10 + y) / 2 + (0.13 if y > 1 else -0.13), how, size=4.5)
    _txt(ax, W / 2, 0.30, "matched dose, different history; 2 replicate pools\n(R1, R2); shown: C -> P320, pool R1", size=4.6)
    _txt(ax, W / 2, 0.10, "not combined with the inDrop escalation series", size=4.6)


def watermelon(sh, app, box):
    ax, W, H = _ax(sh, box)
    n = _counts(app)
    _txt(ax, W / 2, H - 0.10, "PC9 (EGFR-mutant LUAD) + osimertinib 300 nM (Oren 2021)", size=5.0)
    xs = {"0": 0.25, "3": 0.80, "7": 1.30, "14": 1.85}
    for rep, y in (("rep1", 1.42), ("rep2", 0.98)):
        for d in ("3", "7"):
            c = f"{d}_{rep}"
            ax.add_patch(Circle((xs[d], y), 0.06, fc=gl.tint(fs.TGT, 0.45), ec=fs.TGT, lw=0.4, zorder=4))
            _txt(ax, xs[d], y - 0.13, f"{n.get(c, 0):,}", size=4.5)
        for k, (g, a) in enumerate((("high", 0.85), ("med", 0.5), ("low", 0.18))):
            ax.add_patch(Rectangle((xs["14"] - 0.21 + k * 0.15, y - 0.05), 0.12, 0.10, fc=gl.tint(fs.REJECT, a), ec=fs.REJECT, lw=0.3, zorder=4))
        tot = sum(n.get(f"14_{rep}_{g}", 0) for g in ("high", "med", "low"))
        _txt(ax, xs["14"] - 0.06, y - 0.13, f"{tot:,}", size=4.5)
        gl.arrow(ax, xs["3"] + 0.08, y, xs["7"] - 0.08, y, color=fs.RULE, lw=0.6, ms=4)
        _unit_arrow(ax, xs["7"] + 0.08, y, xs["14"] - 0.24, y, shown=(rep == "rep1"))
        _txt(ax, xs["3"], y + 0.13, rep, size=4.6)
    ax.add_patch(Circle((xs["0"], 1.20), 0.07, fc=gl.tint(fs.SRC, 0.45), ec=fs.SRC, lw=0.4, zorder=4))
    _txt(ax, xs["0"], 1.05, f"{n.get('0', 0):,}", size=4.5)
    for y in (1.42, 0.98):
        gl.arrow(ax, xs["0"] + 0.08, 1.20, xs["3"] - 0.08, y, color=fs.RULE, lw=0.6, ms=4)
    _txt(ax, xs["14"] - 0.10, 1.66, "day-14 mCherry gates\nhigh / med / low", size=4.5)
    _axis(ax, 0.12, 1.98, 0.66, [(xs["0"], "0"), (xs["3"], "3"), (xs["7"], "7"), (xs["14"], "14")], "days on osimertinib")
    _txt(ax, W / 2, 0.28, "OT units within each replicate; shown: d7 -> d14 rep1;\nnumbers = cells in the OT units (subsampled)", size=4.6)
    _txt(ax, W / 2, 0.09, "lineage barcodes and mCherry never used in fitting", size=4.6)

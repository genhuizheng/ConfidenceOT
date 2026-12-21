"""Figure 2 panel a, redesign (user 2026-12-21). Schematic only: no data is read, nothing is computed.

    python figure2_splatter/panel_a_design.py --round 1 [--out DIR]

Every depicted condition follows the generator and builders (checked 2026-12-21):
  realdata_benchmark/splatter_n5000/20_generate_n5000.R (param set splatter_default, paired):
    5 populations G1-G5, source and target are batch 1 / batch 2 of one Splatter call, 5,000 cells per side
    L0 no technical difference; L1 target lib.loc + log 0.5 (sequencing depth x 0.5); L2 + Splatter dropout on BOTH
    sides; L3 + source / target batch effect (Splatter batch factors); L4 + target-side transcriptional perturbation
    of Group1 (10% of genes; the population stays, shared); L5 + target proportions 0.40 / 0.25 / 0.15 / 0.12 / 0.08
    (source 0.2 each)
  benchmark/20_build_conditions.py via 21_build_conditions_n5000.py: cases remove whole populations from one side
    Case 1 all shared; Case 2a lost: target lacks G5; Case 2b emerged: source lacks G5; Case 3: source G1-G2,
    target G3-G5
  ot_depth_benchmark_20261117/l6_cellnumber_20261216/build_l6.py: L6 = L5 + one side (source or target) keeps
    0.75 / 0.5 / 0.25 of its cells, stratified by population (composition of that side unchanged)
Candidates: A (cases row over levels row), B (cases 2 x 2 beside a levels ladder), C (cases as rows beside a levels
grid). Writes OUT/round<k>/panel_a_<candidate>.{png,pdf,svg}.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "report_20261118"))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

POP = fs.POP[:5]
SRC, TGT, REJ, INK = fs.SRC, fs.TGT, fs.REJECT, fs.INK
LINK = "#7C8388"
F_HEAD, F_LAB, F_SMALL = 7.6, 6.8, 6.4   # smallest text F_SMALL - 0.4 = 6.0 pt (5.2 pt at the 0.86 page scale)


def tint(c, a):
    from matplotlib.colors import to_rgb
    r, g, b = to_rgb(c)
    return (1 - a + a * r, 1 - a + a * g, 1 - a + a * b)


# ------------------------------------------------------------------------------------------------ primitives
def population(ax, x, y, r, k, reject=False, seed=0, n=14):
    """A population as a filled disc of cells; reject = red outline + red cross badge."""
    c = POP[k]
    ax.add_patch(Circle((x, y), r, fc=tint(c, 0.28), ec=c, lw=0.9, zorder=3))
    rng = np.random.default_rng(seed + 11 * k)
    t = rng.uniform(0, 2 * np.pi, n); rr = r * 0.72 * np.sqrt(rng.uniform(0, 1, n))
    ax.scatter(x + rr * np.cos(t), y + rr * np.sin(t), s=2.2, color=c, lw=0, zorder=4)
    ax.text(x, y, f"G{k + 1}", ha="center", va="center", fontsize=F_SMALL, color=INK, zorder=6,
            bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.85))
    if reject:
        ax.add_patch(Circle((x, y), r * 1.12, fc="none", ec=REJ, lw=1.6, zorder=5))
        bx, by = x + r * 0.95, y + r * 0.85
        ax.add_patch(Circle((bx, by), r * 0.36, fc=REJ, ec="white", lw=0.6, zorder=7))
        d = r * 0.16
        ax.plot([bx - d, bx + d], [by - d, by + d], color="white", lw=1.0, zorder=8, solid_capstyle="round")
        ax.plot([bx - d, bx + d], [by + d, by - d], color="white", lw=1.0, zorder=8, solid_capstyle="round")


def link(ax, x0, y0, x1, y1):
    ax.plot([x0, x1], [y0, y1], color=LINK, lw=1.3, zorder=2, solid_capstyle="round")


CASES = [("Case 1", "Fully shared", [0, 1, 2, 3, 4], [0, 1, 2, 3, 4]),
         ("Case 2a", "Population lost", [0, 1, 2, 3, 4], [0, 1, 2, 3]),
         ("Case 2b", "Population emerged", [0, 1, 2, 3], [0, 1, 2, 3, 4]),
         ("Case 3", "Completely disjoint", [0, 1], [2, 3, 4])]


def case_vertical(ax, x0, y0, w, h, case, r=0.075, show_side=True, head=True):
    """Source column (left) and target column (right), populations stacked G1-G5 top to bottom; grey links = true
    correspondence; red = no counterpart (should be rejected)."""
    name, sub, s_, t_ = case
    xs, xt = x0 + w * 0.26, x0 + w * 0.74
    top = y0 + h - (0.36 if head else 0.12)
    step = (top - (y0 + 0.10 + r)) / 4
    if head:
        ax.text(x0 + w / 2, y0 + h - 0.02, name, ha="center", va="top", fontsize=F_HEAD, color=INK, fontweight="bold")
        ax.text(x0 + w / 2, y0 + h - 0.17, sub, ha="center", va="top", fontsize=F_LAB, color=INK)
    if show_side:
        ax.text(xs, top + r + 0.06, "Source", ha="center", va="bottom", fontsize=F_SMALL, color=SRC)
        ax.text(xt, top + r + 0.06, "Target", ha="center", va="bottom", fontsize=F_SMALL, color=TGT)
    for k in range(5):
        y = top - k * step
        if k in s_ and k in t_:
            link(ax, xs + r, y, xt - r, y)
        if k in s_:
            population(ax, xs, y, r, k, reject=k not in t_)
        if k in t_:
            population(ax, xt, y, r, k, reject=k not in s_)


def case_horizontal(ax, x0, y0, w, h, case, r=0.062):
    """Source row (top) and target row (bottom), G1-G5 left to right; vertical links = true correspondence."""
    name, sub, s_, t_ = case
    ax.text(x0, y0 + h / 2 + 0.07, name, ha="left", va="center", fontsize=F_HEAD, color=INK, fontweight="bold")
    ax.text(x0, y0 + h / 2 - 0.09, sub, ha="left", va="center", fontsize=F_LAB, color=INK)
    xa = x0 + 1.02
    step = (w - 1.02 - r - 0.06) / 4
    ys, yt = y0 + h - r - 0.06, y0 + r + 0.06
    for k in range(5):
        x = xa + k * step
        if k in s_ and k in t_:
            link(ax, x, ys - r, x, yt + r)
        if k in s_:
            population(ax, x, ys, r, k, reject=k not in t_)
        if k in t_:
            population(ax, x, yt, r, k, reject=k not in s_)


def case_key(ax, x, y, horizontal=False):
    """One key: grey link = true shared population; red = no counterpart, should be rejected."""
    link(ax, x, y, x + 0.22, y)
    ax.text(x + 0.28, y, "true shared population (ground truth, not an OT coupling)", va="center", fontsize=F_SMALL, color=INK)
    y2 = y - 0.17
    population(ax, x + 0.08, y2, 0.055, 4, reject=True)
    ax.text(x + 0.28, y2, "no counterpart: should be rejected", va="center", fontsize=F_SMALL, color=REJ)


# ------------------------------------------------------------------------------------------------ level icons
def cloud(ax, cx, cy, s, colours, seed=1, n=9, shift=(0, 0), only=None, move=None):
    """Five population clusters in a small 2D sketch; move = {k: (dx, dy)}."""
    rng = np.random.default_rng(seed)
    centres = [(-0.55, 0.45), (0.5, 0.5), (0.0, -0.05), (-0.5, -0.5), (0.55, -0.45)]
    for k, (mx, my) in enumerate(centres):
        if only is not None and k not in only:
            continue
        dx, dy = (move or {}).get(k, (0, 0))
        px = cx + s * (mx + shift[0] + dx) + rng.normal(0, s * 0.10, n)
        py = cy + s * (my + shift[1] + dy) + rng.normal(0, s * 0.10, n)
        ax.scatter(px, py, s=DOT_S, color=colours[k], lw=0, zorder=4)


DOT_S = 2.6


def side_frame(ax, x, y, w, h, side):
    col = SRC if side == "source" else TGT
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.03", fc=tint(col, 0.06), ec=col,
                                lw=0.7, zorder=1))
    ax.text(x + w / 2, y + h + 0.02, "Source" if side == "source" else "Target", ha="center", va="bottom",
            fontsize=F_SMALL - 0.4, color=col)


def icon(ax, level, x0, y0, w, h):
    """The change a level adds, inside a w x h box (inches)."""
    cx, cy = x0 + w / 2, y0 + h / 2
    hw = w * 0.42
    if level in ("L0", "L3", "L4"):
        s = min(hw, h) * 0.34
        for side, xx in (("source", cx - hw * 0.55), ("target", cx + hw * 0.55)):
            side_frame(ax, xx - s * 1.25, cy - s * 1.25, 2.5 * s, 2.5 * s, side)
        if level == "L0":
            cloud(ax, cx - hw * 0.55, cy, s, POP, seed=1)
            cloud(ax, cx + hw * 0.55, cy, s, POP, seed=1)
            ax.text(cx, cy, "=", ha="center", va="center", fontsize=9, color=INK)
        elif level == "L3":
            cloud(ax, cx - hw * 0.55, cy, s, POP, seed=1, shift=(-0.18, 0.15))
            cloud(ax, cx + hw * 0.55, cy, s, POP, seed=2, shift=(0.18, -0.15))
            ax.text(cx, cy, "≠", ha="center", va="center", fontsize=9, color=INK)
        else:   # L4: target G1 moved, still present
            cloud(ax, cx - hw * 0.55, cy, s, POP, seed=1)
            cloud(ax, cx + hw * 0.55, cy, s, POP, seed=1, move={0: (0.42, 0.15)})
            tx = cx + hw * 0.55
            ax.annotate("", xy=(tx + s * (-0.55 + 0.42), cy + s * 0.60), xytext=(tx + s * -0.55, cy + s * 0.45),
                        arrowprops=dict(arrowstyle="-|>", color=POP[0], lw=0.8, mutation_scale=5), zorder=6)
    elif level == "L1":   # reads per cell: source full, target half
        bw = w * 0.16
        for side, xx, hh in (("source", cx - w * 0.17, 1.0), ("target", cx + w * 0.17, 0.5)):
            col = SRC if side == "source" else TGT
            ax.add_patch(Rectangle((xx - bw / 2, y0 + 0.08), bw, (h - 0.30) * hh, fc=tint(col, 0.75), ec=col, lw=0.6))
            ax.text(xx, y0 + 0.08 + (h - 0.30) * hh + 0.02, "Source" if side == "source" else "Target", ha="center",
                    va="bottom", fontsize=F_SMALL - 0.4, color=col)
        ax.plot([cx - w * 0.36, cx + w * 0.36], [y0 + 0.08, y0 + 0.08], color=INK, lw=0.6)
        ax.text(cx + w * 0.17, y0 + 0.08 + (h - 0.30) * 0.25, "×0.5", ha="center", va="center", fontsize=F_SMALL, color=INK)
    elif level == "L2":   # count matrices with zeros on both sides
        rng = np.random.default_rng(4)
        cs = min(w * 0.065, (h - 0.24) / 6)
        for side, xx in (("source", cx - w * 0.22), ("target", cx + w * 0.22)):
            col = SRC if side == "source" else TGT
            holes = rng.uniform(0, 1, (6, 5)) < 0.4
            for i in range(6):
                for j in range(5):
                    ax.add_patch(Rectangle((xx - 2.5 * cs + j * cs, y0 + 0.06 + i * cs), cs * 0.92, cs * 0.92,
                                           fc="white" if holes[i, j] else tint(col, 0.65), ec=tint(col, 0.9), lw=0.3))
            ax.text(xx, y0 + 0.06 + 6 * cs + 0.02, "Source" if side == "source" else "Target", ha="center", va="bottom",
                    fontsize=F_SMALL - 0.4, color=col)
    elif level in ("L5", "L6"):   # composition bars
        L, bh = w * 0.80, 0.075
        xl = cx - L / 2
        if level == "L5":
            rows = [("source", [0.2] * 5, 1.0), ("target", [0.40, 0.25, 0.15, 0.12, 0.08], 1.0)]
        else:   # one side keeps 75 / 50 / 25 % of its cells, composition unchanged
            rows = [("source", [0.2] * 5, 1.0), ("target", [0.40, 0.25, 0.15, 0.12, 0.08], 1.0),
                    ("75%", [0.40, 0.25, 0.15, 0.12, 0.08], 0.75), ("50%", [0.40, 0.25, 0.15, 0.12, 0.08], 0.5),
                    ("25%", [0.40, 0.25, 0.15, 0.12, 0.08], 0.25)]
        n = len(rows)
        gap = (h - 0.12) / n
        for i, (lab, props, f) in enumerate(rows):
            yy = y0 + h - 0.10 - (i + 0.5) * gap
            col = SRC if lab == "source" else TGT
            xx = xl
            for k, p in enumerate(props):
                ax.add_patch(Rectangle((xx, yy - bh / 2), L * f * p, bh, fc=POP[k], ec="white", lw=0.4, zorder=3))
                xx += L * f * p
            if lab in ("source", "target"):
                ax.add_patch(Rectangle((xl - 0.04, yy - bh / 2), 0.025, bh, fc=col, ec="none"))
            else:
                ax.text(xl + L * f + 0.03, yy, lab, va="center", ha="left", fontsize=F_SMALL - 0.4, color=INK)


LEVELS = [("L0", "No technical\ndifference"), ("L1", "Target depth\n× 0.5"), ("L2", "+ Dropout\n(both sides)"),
          ("L3", "+ Batch\neffect"), ("L4", "+ Target G1\nperturbed"), ("L5", "+ Target\ncomposition"),
          ("L6", "+ Fewer cells\non one side")]


def level_tile(ax, x0, y0, w, h, i, lab_below=True):
    lv, txt = LEVELS[i]
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0,rounding_size=0.04", fc="white", ec=fs.GUIDE,
                                lw=0.7, zorder=0))
    ax.text(x0 + 0.05, y0 + h - 0.04, lv, ha="left", va="top", fontsize=F_HEAD, color=INK, fontweight="bold")
    icon(ax, lv, x0 + 0.03, y0 + 0.36, w - 0.06, h - 0.58)
    ax.text(x0 + w / 2, y0 + 0.05, txt, ha="center", va="bottom", fontsize=F_SMALL, color=INK, linespacing=1.1)


def cumulative_arrow(ax, x0, x1, y):
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>", mutation_scale=8, color=INK, lw=0.9))
    ax.text((x0 + x1) / 2, y + 0.04, "cumulative: each level keeps every earlier factor and adds one", ha="center",
            va="bottom", fontsize=F_SMALL, color=INK)


# ------------------------------------------------------------------------------------------------ candidates
def new_ax(W, H):
    fig = plt.figure(figsize=(W, H)); fig.patch.set_facecolor("white")
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
    return fig, ax


def title(ax, H, text="Benchmark design (schematic; not a UMAP of the data)"):
    ax.text(0.02, H - 0.02, "a", ha="left", va="top", fontsize=fs.FS_PANEL, fontweight="bold", color="#1A1A1A")
    ax.text(0.22, H - 0.035, text, ha="left", va="top", fontsize=F_HEAD, color=INK)


def cand_A(W=7.2):
    """Row 1: four case cards (vertical columns). Row 2: seven level tiles under a cumulative arrow."""
    H = 3.55
    fig, ax = new_ax(W, H); title(ax, H)
    ax.text(0.04, H - 0.30, "Population correspondence", fontsize=F_HEAD, color=INK, va="top")
    cw = (W - 0.10) / 4
    for i, c in enumerate(CASES):
        case_vertical(ax, 0.05 + i * cw, 1.62, cw - 0.06, 1.55, c)
    case_key(ax, 0.10, 1.52)
    ax.plot([0.04, W - 0.04], [1.26, 1.26], color=fs.GUIDE, lw=0.8)
    ax.text(0.04, 1.22, "Difficulty settings", fontsize=F_HEAD, color=INK, va="top")
    tw = (W - 0.10) / 7
    cumulative_arrow(ax, 1.30, W - 0.10, 1.13)
    for i in range(7):
        level_tile(ax, 0.05 + i * tw, 0.02, tw - 0.06, 1.02, i)
    return fig


def cand_B(W=7.2):
    """Left: cases 2 x 2. Right: levels as a vertical ladder (icon + label per row)."""
    H = 3.70
    fig, ax = new_ax(W, H); title(ax, H)
    lw = 3.55
    ax.text(0.04, H - 0.30, "Population correspondence", fontsize=F_HEAD, color=INK, va="top")
    for i, c in enumerate(CASES):
        r_, k = divmod(i, 2)
        case_vertical(ax, 0.05 + k * lw / 2, 1.88 - r_ * 1.52, lw / 2 - 0.08, 1.42, c, r=0.06)
    case_key(ax, 0.10, 0.20)
    ax.plot([lw + 0.05, lw + 0.05], [0.05, H - 0.30], color=fs.GUIDE, lw=0.8)
    x0 = lw + 0.18
    ax.text(x0, H - 0.30, "Difficulty settings (cumulative, top to bottom)", fontsize=F_HEAD, color=INK, va="top")
    rh = (H - 0.55) / 7
    for i, (lv, txt) in enumerate(LEVELS):
        y = H - 0.52 - (i + 1) * rh
        ax.text(x0, y + rh / 2, lv, ha="left", va="center", fontsize=F_HEAD, fontweight="bold", color=INK)
        icon(ax, lv, x0 + 0.30, y + 0.03, 1.50, rh - 0.06)
        ax.text(x0 + 1.92, y + rh / 2, txt.replace("\n", " "), ha="left", va="center", fontsize=F_LAB, color=INK)
    ax.add_patch(FancyArrowPatch((W - 0.10, H - 0.55), (W - 0.10, 0.10), arrowstyle="-|>", mutation_scale=8, color=INK, lw=0.9))
    return fig


def cand_C(W=7.2):
    """Left: cases as rows (source row over target row, vertical links). Right: level tiles in a 4 + 3 grid."""
    H = 3.40
    fig, ax = new_ax(W, H); title(ax, H)
    lw = 3.45
    ax.text(0.04, H - 0.30, "Population correspondence", fontsize=F_HEAD, color=INK, va="top")
    ch = (H - 0.95) / 4
    ax.text(1.07, H - 0.50, "Source", fontsize=F_SMALL, color=SRC, va="center")
    ax.text(1.07, H - 0.62 - 3 * ch - ch + 0.02, "", fontsize=F_SMALL)
    for i, c in enumerate(CASES):
        y = H - 0.55 - (i + 1) * ch
        case_horizontal(ax, 0.05, y, lw - 0.10, ch - 0.05, c)
        ax.text(lw - 0.02, y + ch - 0.11, "S", fontsize=F_SMALL, color=SRC, ha="right", va="center")
        ax.text(lw - 0.02, y + 0.11, "T", fontsize=F_SMALL, color=TGT, ha="right", va="center")
    case_key(ax, 0.10, 0.25)
    ax.plot([lw + 0.05, lw + 0.05], [0.05, H - 0.30], color=fs.GUIDE, lw=0.8)
    x0 = lw + 0.15
    ax.text(x0, H - 0.30, "Difficulty settings (cumulative, L0 → L6)", fontsize=F_HEAD, color=INK, va="top")
    tw = (W - x0 - 0.05) / 4
    th = (H - 0.60) / 2
    for i in range(7):
        r_, k = divmod(i, 4)
        level_tile(ax, x0 + k * tw, H - 0.50 - (r_ + 1) * th, tw - 0.06, th - 0.08, i)
    return fig


# ------------------------------------------------------------------------------------------------ round 2
def pop2(ax, x, y, r, k, reject=False, fsz=6.4):
    """Population: solid tinted disc, coloured ring, label inside; reject = thick red ring + solid red cross badge."""
    c = POP[k]
    ax.add_patch(Circle((x, y), r, fc=tint(c, 0.55), ec=c, lw=1.1, zorder=3))
    ax.text(x, y, f"G{k + 1}", ha="center", va="center", fontsize=fsz, color=INK, zorder=6)
    if reject:
        ax.add_patch(Circle((x, y), r + 0.018, fc="none", ec=REJ, lw=2.0, zorder=5))
        bx, by, br = x + r * 1.05, y + r * 0.95, 0.050
        ax.add_patch(Circle((bx, by), br, fc=REJ, ec="white", lw=0.7, zorder=7))
        d = br * 0.48
        for sgn in (1, -1):
            ax.plot([bx - d, bx + d], [by - sgn * d, by + sgn * d], color="white", lw=1.3, zorder=8, solid_capstyle="round")


def cases_r2(ax, x0, y0, w, h, r=0.085):
    """Rows = cases; within a case the source row over the target row; columns = G1-G5; grey vertical links = the
    true shared populations."""
    ax.text(x0, y0 + h - 0.02, "Which populations should be matched, and which rejected", ha="left", va="top",
            fontsize=F_HEAD, color=INK)
    key_h = 0.20
    body_top = y0 + h - 0.26
    ch = (body_top - (y0 + key_h)) / 4
    xl, xside = x0, x0 + 0.98
    xa = x0 + 1.50
    step = (x0 + w - r - 0.12 - xa) / 4
    for i, (name, sub, s_, t_) in enumerate(CASES):
        yt = body_top - i * ch
        ys, ytg = yt - r - 0.04, yt - ch + r + 0.08
        ax.text(xl, (ys + ytg) / 2 + 0.07, name, ha="left", va="center", fontsize=F_HEAD, color=INK, fontweight="bold")
        ax.text(xl, (ys + ytg) / 2 - 0.08, sub, ha="left", va="center", fontsize=F_LAB, color=INK)
        ax.text(xside, ys, "Source", ha="left", va="center", fontsize=F_LAB - 0.2, color=SRC)
        ax.text(xside, ytg, "Target", ha="left", va="center", fontsize=F_LAB - 0.2, color=TGT)
        for k in range(5):
            x = xa + k * step
            if k in s_ and k in t_:
                link(ax, x, ys - r, x, ytg + r)
            if k in s_:
                pop2(ax, x, ys, r, k, reject=k not in t_)
            if k in t_:
                pop2(ax, x, ytg, r, k, reject=k not in s_)
        if i < 3:
            ax.plot([x0, x0 + w - 0.05], [yt - ch + 0.015, yt - ch + 0.015], color=fs.GUIDE, lw=0.6)
    yk = y0 + 0.08
    link(ax, x0, yk, x0 + 0.24, yk)
    ax.text(x0 + 0.30, yk, "true shared population", va="center", fontsize=F_SMALL, color=INK)
    ax.add_patch(Circle((x0 + 1.66, yk), 0.055, fc=tint(POP[4], 0.55), ec=REJ, lw=2.0, zorder=5))
    bx, by, br = x0 + 1.72, yk + 0.05, 0.038
    ax.add_patch(Circle((bx, by), br, fc=REJ, ec="white", lw=0.6, zorder=7))
    for sgn in (1, -1):
        ax.plot([bx - br * 0.48, bx + br * 0.48], [by - sgn * br * 0.48, by + sgn * br * 0.48], color="white", lw=1.0,
                zorder=8, solid_capstyle="round")
    ax.text(x0 + 1.80, yk, "no counterpart: reject", va="center", fontsize=F_SMALL, color=REJ)


def dots(ax, x0, y0, counts, cs, ncol):
    """A dot grid of cells coloured by population (counts per population, in order)."""
    cols = [POP[k] for k, n in enumerate(counts) for _ in range(n)]
    for i, c in enumerate(cols):
        rr, cc = divmod(i, ncol)
        ax.add_patch(Circle((x0 + cc * cs, y0 - rr * cs), cs * 0.40, fc=c, ec="none", zorder=3))


def icon2(ax, level, x0, y0, w, h):
    cx, cy = x0 + w / 2, y0 + h / 2
    global DOT_S
    DOT_S = 4.5
    if level in ("L0", "L3", "L4"):
        b = min(w * 0.45, h * 0.86)
        gap = w * 0.06
        xs_, xt_ = cx - gap / 2 - b, cx + gap / 2
        for side, xx in (("source", xs_), ("target", xt_)):
            side_frame(ax, xx, cy - b / 2, b, b, side)
        s = b * 0.30
        if level == "L0":
            cloud(ax, xs_ + b / 2, cy, s, POP, seed=1); cloud(ax, xt_ + b / 2, cy, s, POP, seed=1)
        elif level == "L3":   # every target population shifted by the same batch offset (grey: unshifted positions)
            cloud(ax, xs_ + b / 2, cy, s, POP, seed=1)
            cloud(ax, xt_ + b / 2, cy, s, [tint(INK, 0.22)] * 5, seed=1)
            cloud(ax, xt_ + b / 2, cy, s, POP, seed=1, shift=(0.30, -0.30))
            ax.annotate("", xy=(xt_ + b * 0.97, cy - b * 0.46), xytext=(xt_ + b * 0.80, cy - b * 0.30),
                        arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.0, mutation_scale=7), zorder=6)
        else:   # L4: target G1 moved, still there (ring)
            cloud(ax, xs_ + b / 2, cy, s, POP, seed=1)
            cloud(ax, xt_ + b / 2, cy, s, POP, seed=1, move={0: (0.55, 0.25)})   # into the empty top centre
            ox, oy = xt_ + b / 2 + s * -0.55, cy + s * 0.45             # where G1 sits on the source side
            gx, gy = ox + 0.55 * s, oy + 0.25 * s
            ax.add_patch(Circle((ox, oy), s * 0.30, fc="none", ec=POP[0], lw=0.7, ls=(0, (1.5, 1.2)), zorder=5))
            ax.add_patch(Circle((gx, gy), s * 0.36, fc="none", ec=POP[0], lw=1.0, zorder=5))
            ax.annotate("", xy=(gx - s * 0.34, gy - s * 0.08), xytext=(ox + s * 0.28, oy + s * 0.02),
                        arrowprops=dict(arrowstyle="-|>", color=POP[0], lw=0.9, mutation_scale=6), zorder=6)
    elif level == "L1":   # reads per cell
        bw, base, top = w * 0.24, y0 + 0.14, h * 0.62
        for side, xx, f in (("source", cx - w * 0.20, 1.0), ("target", cx + w * 0.20, 0.5)):
            col = SRC if side == "source" else TGT
            ax.add_patch(Rectangle((xx - bw / 2, base), bw, top * f, fc=tint(col, 0.75), ec=col, lw=0.7))
            ax.text(xx, base - 0.03, "Source" if side == "source" else "Target", ha="center", va="top",
                    fontsize=F_SMALL - 0.3, color=col)
        ax.text(cx + w * 0.20, base + top * 0.5 + 0.03, "× 0.5", ha="center", va="bottom", fontsize=F_SMALL + 0.4,
                color=INK, fontweight="bold")
        ax.plot([cx - w * 0.42, cx + w * 0.42], [base, base], color=INK, lw=0.7)
    elif level == "L2":
        rng = np.random.default_rng(4)
        cs = min(w * 0.075, (h - 0.12) / 6)
        for side, xx in (("source", cx - w * 0.22), ("target", cx + w * 0.22)):
            col = SRC if side == "source" else TGT
            holes = rng.uniform(0, 1, (6, 5)) < 0.4
            for i in range(6):
                for j in range(5):
                    ax.add_patch(Rectangle((xx - 2.5 * cs + j * cs, y0 + 0.02 + i * cs), cs * 0.92, cs * 0.92,
                                           fc="white" if holes[i, j] else tint(col, 0.7), ec=tint(col, 0.9), lw=0.3))
            ax.text(xx, y0 + 0.02 + 6 * cs + 0.02, "Source" if side == "source" else "Target", ha="center",
                    va="bottom", fontsize=F_SMALL - 0.3, color=col)
    elif level == "L5":
        L, bh = w * 0.96, 0.13
        xl = x0 + w * 0.02
        for i, (lab, props) in enumerate((("Source", [0.2] * 5), ("Target", [0.40, 0.25, 0.15, 0.12, 0.08]))):
            yy = cy + 0.16 - i * 0.36
            xx = xl
            for k, p in enumerate(props):
                ax.add_patch(Rectangle((xx, yy - bh / 2), L * p, bh, fc=POP[k], ec="white", lw=0.6, zorder=3))
                xx += L * p
            ax.text(xl, yy + bh / 2 + 0.02, lab, ha="left", va="bottom", fontsize=F_SMALL - 0.3, color=SRC if i == 0 else TGT)
    elif level == "L6":   # source or target keeps 100 / 75 / 50 / 25 % of its cells, composition unchanged
        cs = min(w * 0.052, h * 0.12)
        xs_ = [x0 + w * 0.02 + j * w * 0.25 for j in range(4)]
        ytop = cy + 0.24
        for j, (lab, n) in enumerate((("100%", 4), ("75%", 3), ("50%", 2), ("25%", 1))):
            dots(ax, xs_[j] + cs / 2, ytop, [n] * 5, cs, 4)
            ax.text(xs_[j] + 2 * cs, ytop - 5 * cs - 0.02, lab, ha="center", va="top", fontsize=F_SMALL - 0.3, color=INK)


LEVELS2 = [("L0", "No technical\ndifference"), ("L1", "+ Target depth\n× 0.5"), ("L2", "+ Dropout\n(both sides)"),
           ("L3", "+ Batch\neffect"), ("L4", "+ Target G1\nperturbed (kept)"), ("L5", "+ Target\ncomposition"),
           ("L6", "+ Fewer cells\n(source or target)")]


def levels_r2(ax, x0, y0, w, h):
    ax.text(x0, y0 + h - 0.02, "Difficulty settings", ha="left", va="top", fontsize=F_HEAD, color=INK)
    top = y0 + h - 0.24
    tw, th = w / 4, (top - y0) / 2
    for i, (lv, txt) in enumerate(LEVELS2):
        r_, k = divmod(i, 4)
        tx, ty = x0 + k * tw, top - (r_ + 1) * th
        ax.add_patch(FancyBboxPatch((tx + 0.02, ty + 0.03), tw - 0.05, th - 0.06, boxstyle="round,pad=0,rounding_size=0.04",
                                    fc="white", ec=fs.GUIDE, lw=0.8, zorder=0))
        ax.text(tx + 0.07, ty + th - 0.06, lv, ha="left", va="top", fontsize=F_HEAD + 0.4, color=INK, fontweight="bold")
        nl = txt.count("\n") + 1
        ax.text(tx + tw / 2, ty + 0.07, txt, ha="center", va="bottom", fontsize=F_SMALL, color=INK, linespacing=1.05)
        icon2(ax, lv, tx + 0.06, ty + 0.10 + 0.11 * nl, tw - 0.13, th - 0.32 - 0.11 * nl)
    # the eighth cell: the cumulative cue
    tx, ty = x0 + 3 * tw, top - 2 * th
    ax.add_patch(FancyArrowPatch((tx + 0.10, ty + th * 0.62), (tx + tw - 0.08, ty + th * 0.62), arrowstyle="simple,head_width=8,head_length=8,tail_width=3",
                                 color=tint(INK, 0.55), lw=0, zorder=2))
    ax.text(tx + tw / 2, ty + th * 0.62 + 0.10, "L0 → L6", ha="center", va="bottom", fontsize=F_HEAD, color=INK,
            fontweight="bold")
    ax.text(tx + tw / 2, ty + th * 0.62 - 0.10, "cumulative:\neach level keeps\nall earlier factors\nand adds one",
            ha="center", va="top", fontsize=F_SMALL, color=INK, linespacing=1.1)


def cand_R2(W=7.2, H=3.00):
    fig, ax = new_ax(W, H)
    draw_R2(ax, W, H)
    return fig


def draw_R2(ax, W=7.2, H=3.00):
    """Draw the panel into an axes whose data coordinates are inches (0..W, 0..H)."""
    title(ax, H)
    lw = 3.12
    cases_r2(ax, 0.04, 0.02, lw - 0.06, H - 0.30)
    ax.plot([lw + 0.02, lw + 0.02], [0.05, H - 0.32], color=fs.GUIDE, lw=0.8)
    levels_r2(ax, lw + 0.12, 0.02, W - lw - 0.14, H - 0.30)


def preview_in_figure2(out: Path, panel_h=3.00, page_h=9.72):
    """Round 3: the panel at its real size inside the full Figure 2 (method legend as its own strip, panels b-h as
    drawn by fig2_phase2.py, unchanged), plus the same page scaled to the journal page height if it is taller."""
    sys.argv = ["fig2_phase2.py"]
    sys.path.insert(0, str(HERE))
    import fig2_phase2 as F2
    t = F2.bar_table()
    n, PH, key_h = len(F2.PANELS), 1.02, 1.00
    H = panel_h + 0.06 + key_h + 0.05 + n * PH + 0.08
    sh = fs.Sheet(7.2, H, "Figure2_preview_new_a")
    ax = sh.ax(0, H - panel_h, 7.2, panel_h); ax.set_xlim(0, 7.2); ax.set_ylim(0, panel_h); ax.axis("off")
    draw_R2(ax, 7.2, panel_h)
    F2.method_key(sh, H - panel_h - 0.06 - key_h, key_h)
    F2.PH = PH
    y = H - panel_h - 0.06 - key_h - 0.05
    for letter, (_, ro, ttl, ylab) in zip("bcdefgh", F2.PANELS):
        y -= PH
        F2.bars_panel(sh, t, ro, letter, y, ttl, ylab, F2.LV9)
    out.mkdir(parents=True, exist_ok=True)
    sh.fig.savefig(out / "Figure2_preview_new_a_actual_size.png", dpi=300, facecolor="white")
    scale = min(1.0, page_h / H)
    sh.fig.savefig(out / "Figure2_preview_new_a_page_scaled.png", dpi=300 * scale, facecolor="white")
    plt.close(sh.fig)
    print(f"preview: figure {H:.2f} in tall; page {page_h} in; print scale {scale:.2f}; smallest panel-a text "
          f"{F_SMALL - 0.4:.1f} pt -> {(F_SMALL - 0.4) * scale:.2f} pt when printed")


def save(fig, out: Path, name: str):
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out / f"{name}.{ext}", dpi=450 if ext == "png" else None, facecolor="white")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--round", type=int, default=1)
    ap.add_argument("--out", default=str(HERE / "out_panel_a_20261221"))
    a = ap.parse_args()
    fs.apply()
    out = Path(a.out) / f"round{a.round}"
    cands = {1: (("A", cand_A), ("B", cand_B), ("C", cand_C)), 2: (("R2", cand_R2),), 3: (("R3", cand_R2),)}[a.round]
    for name, f in cands:
        save(f(), out, f"panel_a_{name}")
    if a.round >= 3:
        preview_in_figure2(out)
    print("wrote", out)


if __name__ == "__main__":
    main()

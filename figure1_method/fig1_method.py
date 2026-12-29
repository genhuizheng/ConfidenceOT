"""Figure 1 (user 2026-12-29): ConfidenceOT, why rejection is needed, how it differs from balanced / unbalanced OT, how it
works, and what it outputs on a real benchmark unit.

  python figure1_method/fig1_method.py --version V1 [--out figure1_method/out_V1]

Panels a-c are schematics (marked in each title); only panel d carries data.

Algorithm facts drawn in c, read from the code of the frozen benchmark configuration (not from the old figure):
  configuration   ranknm512-expected|none|scale|cos|pca50, W_full + symmetric min MNN gate, ConfidenceOT-UOT, M4-E
  encoding        realdata_benchmark/rb_common.rank_encode(K = 512, rule 'expected'): per cell, genes ranked by count, the
                  top 512 get slot value 1 - r / 512 (r = 0..511), tie groups get the mean of the slots they occupy x the
                  share that fits; DS 'none' = no depth equalisation
  W_full          gate_diagnosis_20261218/rep_balance.weighted_coordinates: row weights 1 / (2 n_S) and 1 / (2 n_T) for
                  the 2,000 top-variance genes, centring, gene scaling and PCA 50; unit rows (cosine)
  MNN gate        gate_diag.gate_copy in both orientations (wfull_min_rerun.run_task): obs = credible MNN coverage of the
                  pair, ref = coverage between two random halves of one side, dis = coverage between its two KMeans
                  halves; ref, dis = min over orientations; open iff ref > dis and obs > dis; open -> local kernel shift
                  of the target (global shift if < 5 anchors), closed -> coordinates unchanged
  cost            02_run_pair: squared Euclidean on the unit rows / median pair cost
  calibration     02_run_pair + confidenceot.calibration: up to 2,000 cells per side, each side split into random halves
                  (5 calibration + 5 validation nulls per side); M4-E at cost c on every null; raw acceptance rises with
                  c; c* = smallest c with source-half and target-half acceptance >= 0.99 (grid, then joint bisection);
                  M4-R on the held-out nulls is a validation check
  M4-E            confidenceot._cpu_uot: pi from KL-UOT (eps 0.1, lambda 1) on C~_ij = C_ij if delta_i eta_j = 1 else c;
                  source gate delta_i = 1 iff sum_j pi_ij eta_j (C_ij - c) < 0, then the target gate with the new
                  delta; repeated until the gates stop changing (block coordinate descent, at most 30 rounds)
  output          the retained x retained block of pi (rows / columns of rejected cells are not set to zero inside the
                  solver; the effective coupling is the block)

Panel d unit: the one Figure 2g uses, chosen by its rule fixed before plotting (p2_cell_level.py: the ConfidenceOT-UOT
replicate whose Case 2 F1 is the median of three): L5 replicate 101, Case 2a (population lost). Display coordinates:
the joint UMAP of cell_level_v2 (umap*_md2_sp4), display only. Labels: the effective M4-E gates. The script checks that
the per-cell labels reproduce the frozen EFF_per_fit F1 / FRR and that the group-mass table sums to the frozen M_eff.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, to_rgb  # noqa: E402
from matplotlib.patches import Ellipse, FancyArrowPatch, Polygon, Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "report_20261118"))
import figstyle as fs  # noqa: E402

R = ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220"
UNIT = "L5_batch_perturb_imbalance__rep101__population_lost"
CELLS = R / "cell_level_v2" / UNIT / "cells.tsv"
ROW = R / "out_v1/rows" / UNIT / "cot_uot"
EFF = R / "out_eff_v1/eval/EFF_per_fit.tsv"

RETAINED, REJECTED = "#3A7DC1", fs.REJECT              # status colours (Figure 2g)
# population identity: hues kept away from the status blue and red
POPC = {"P1": "#6FA36F", "P2": "#C9A54B", "P3": "#9A6FA8", "P4": "#4F9A9A"}
GROUPC = {"Group1": "#6FA36F", "Group2": "#C9A54B", "Group3": "#9A6FA8", "Group4": "#4F9A9A", "Group5": "#9C7A54"}
LINK = "#7D858C"
INK = fs.INK


def tint(c, a):
    r, g, b = to_rgb(c)
    return (1 - a + a * r, 1 - a + a * g, 1 - a + a * b)


def canvas(sh, x, y, w, h):
    ax = sh.ax(x, y, w, h); ax.set_xlim(0, w); ax.set_ylim(0, h); ax.set_axis_off()
    return ax


def cloud(ax, cx, cy, n, sx, sy, color, seed, s=2.2, rot=0.0, curve=0.0, z=4, alpha=0.95):
    rng = np.random.default_rng(seed)
    u = rng.normal(0, sx, n); v = rng.normal(0, sy, n) + curve * (u / max(sx, 1e-9)) ** 2 * sy
    ca, sa = np.cos(rot), np.sin(rot)
    x = cx + ca * u - sa * v; y = cy + sa * u + ca * v
    ax.scatter(x, y, s=s, color=color, lw=0, zorder=z, alpha=alpha)
    return x, y


def halo(ax, cx, cy, w, h, kind, z=2, angle=0):
    if kind == "reject":
        ax.add_patch(Ellipse((cx, cy), w, h, angle=angle, fc=tint(REJECTED, 0.16), ec=REJECTED, lw=0.8, zorder=z))
    elif kind == "retain":
        ax.add_patch(Ellipse((cx, cy), w, h, angle=angle, fc="none", ec=RETAINED, lw=0.8, zorder=z))
    elif kind == "absent":
        ax.add_patch(Ellipse((cx, cy), w, h, angle=angle, fc="none", ec=fs.NEUTRAL, lw=0.6, ls=(0, (2, 1.6)), zorder=z))


def band(ax, x0, y0, x1, y1, w0, color=LINK, alpha=0.35, z=1, ls="-", ec="none"):
    """A transport ribbon of half-width w0 / 2 from (x0, y0) to (x1, y1), drawn as a smooth S."""
    t = np.linspace(0, 1, 40); s = 3 * t ** 2 - 2 * t ** 3
    xc = x0 + (x1 - x0) * t; yc = y0 + (y1 - y0) * s
    top = np.c_[xc, yc + w0 / 2]; bot = np.c_[xc, yc - w0 / 2][::-1]
    ax.add_patch(Polygon(np.r_[top, bot], closed=True, fc=color, alpha=alpha, ec=ec, lw=0.6, ls=ls, zorder=z))


def arrow(ax, x0, y0, x1, y1, color=INK, lw=0.7, ms=5, z=3, rad=0.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=ms, color=color, lw=lw, zorder=z,
                                 shrinkA=0, shrinkB=0, connectionstyle=f"arc3,rad={rad}"))


def txt(ax, x, y, s, size=fs.FS_SMALL, color=INK, ha="center", va="center", **kw):
    return ax.text(x, y, s, fontsize=size, color=color, ha=ha, va=va, **kw)


# ------------------------------------------------------------------------------------------------------------- panel a
def panel_a(sh, y0, h):
    W = 7.2
    sh.panel("a", 0, y0, W, y0 + h, "Why rejection? Two samples share some cell states but not others (schematic; ground truth)")
    ax = canvas(sh, 0, y0, W, h - 0.22)
    H = h - 0.22
    bw, bh = 2.25, H - 0.30
    boxes = {"Source": 0.30, "Target": W - 0.30 - bw}
    pos = {"P1": (0.30, 0.72), "P2": (0.72, 0.70), "P3": (0.30, 0.24), "P4": (0.72, 0.26)}
    members = {"Source": ["P1", "P2", "P3"], "Target": ["P1", "P2", "P4"]}
    col = {"Source": fs.SRC, "Target": fs.TGT}
    for side, bx in boxes.items():
        by = 0.10
        ax.add_patch(Rectangle((bx, by), bw, bh, fc="white", ec=fs.NEUTRAL, lw=0.6, zorder=0))
        txt(ax, bx + 0.06, by + bh - 0.07, f"{side} sample: cell-state space", size=fs.FS_ANNOT, color=col[side], ha="left", va="top")
        for k, (px, py) in pos.items():
            cx, cy = bx + px * bw, by + py * bh
            if k in members[side]:
                if k in ("P3", "P4"):
                    halo(ax, cx, cy, 0.86, 0.50, "reject")
                cloud(ax, cx, cy, 70, 0.13, 0.055, POPC[k], seed=(0 if side == "Source" else 50) + int(k[1]), rot=0.35 if k != "P2" else -0.3,
                      curve=0.6 if k == "P1" else 0.0)
            else:
                halo(ax, cx, cy, 0.62, 0.32, "absent")
                txt(ax, cx, cy, "absent", size=fs.FS_SMALL, color=INK)
    # labels of the populations, next to the source / target boxes
    sx, tx = boxes["Source"], boxes["Target"]
    names = {"P1": "state 1 (shared)", "P2": "state 2 (shared)", "P3": "state 3 (source only)", "P4": "state 4 (target only)"}
    # links between the shared states
    for k in ("P1", "P2"):
        (px, py) = pos[k]
        a = (sx + px * bw + 0.22, 0.10 + py * bh); b = (tx + px * bw - 0.22, 0.10 + py * bh)
        ax.plot([sx + bw + 0.02, tx - 0.02], [a[1], b[1]], color=fs.RETAIN, lw=0.9, zorder=1)
    ym = 0.10 + 0.71 * bh
    txt(ax, W / 2, ym + 0.13, "shared states: a correspondence exists", size=fs.FS_ANNOT, color=fs.RETAIN)
    yr = 0.10 + 0.25 * bh
    txt(ax, W / 2, yr + 0.10, "unmatched states: no counterpart, should be rejected", size=fs.FS_ANNOT, color=REJECTED)
    txt(ax, W / 2, yr - 0.08, "state 3 (source only)            state 4 (target only)", size=fs.FS_SMALL, color=INK)
    for k in ("P1", "P2"):
        txt(ax, W / 2, 0.10 + pos[k][1] * bh - 0.09, names[k], size=fs.FS_SMALL, color=INK)


# ------------------------------------------------------------------------------------------------------------- panel b
def panel_b(sh, y0, h):
    W = 7.2
    sh.panel("b", 0, y0, W, y0 + h, "Same two samples, three transport models (schematic)")
    H = h - 0.22
    ax = canvas(sh, 0, y0, W, H)
    cw = W / 3
    heads = ["Balanced OT", "Unbalanced OT (UOT)", "ConfidenceOT"]
    rules = [r"fixed marginals: $\pi\mathbf{1}=a,\ \pi^{\top}\mathbf{1}=b$",
             r"relaxed marginals: $+\lambda\,\mathrm{KL}(\pi\mathbf{1}\Vert a)+\lambda\,\mathrm{KL}(\pi^{\top}\mathbf{1}\Vert b)$",
             r"UOT + binary cell gates $\delta_i,\ \eta_j\in\{0,1\}$"]
    notes = ["all mass is transported:\nunmatched states are forced together",
             "less mass on poor matches,\nbut no cell is declared unmatched",
             "output: retained x retained coupling\n+ rejected cells on both sides"]
    # mass sent by each state (schematic): rows = shared 1, shared 2, unmatched
    mass = [[1.0, 1.0, 1.0], [0.92, 0.92, 0.38], [1.0, 1.0, 0.0]]
    ys = [H - 0.55, H - 0.98, H - 1.41]
    for m in range(3):
        x0 = m * cw
        if m:
            ax.plot([x0, x0], [0.05, H - 0.02], color=fs.GUIDE, lw=0.6)
        txt(ax, x0 + cw / 2, H - 0.10, heads[m], size=fs.FS_TITLE, color=fs.METHOD["ConfidenceOT"] if m == 2 else INK)
        txt(ax, x0 + cw / 2, H - 0.27, rules[m], size=fs.FS_SMALL)
        xs, xt = x0 + 0.42, x0 + cw - 0.42
        for i, (ks, kt) in enumerate((("P1", "P1"), ("P2", "P2"), ("P3", "P4"))):
            y = ys[i]
            w = 0.20 * mass[m][i]
            if w > 0:
                band(ax, xs + 0.14, y, xt - 0.14, y, w, ls="--" if (i == 2 and m == 0) else "-",
                     ec=INK if (i == 2 and m == 0) else "none", alpha=0.35)
            if m == 2:
                halo(ax, xs, y, 0.36, 0.30, "reject" if i == 2 else "retain")
                halo(ax, xt, y, 0.36, 0.30, "reject" if i == 2 else "retain")
            cloud(ax, xs, y, 26, 0.06, 0.05, POPC[ks], seed=10 * m + i, s=2.0)
            cloud(ax, xt, y, 26, 0.06, 0.05, POPC[kt], seed=10 * m + i + 5, s=2.0)
        if m == 0:
            txt(ax, x0 + cw / 2, ys[2] + 0.17, "forced", size=fs.FS_SMALL, color=INK)
        if m == 1:
            txt(ax, x0 + cw / 2, ys[2] + 0.17, "reduced, still matched", size=fs.FS_SMALL, color=INK)
        if m == 2:
            txt(ax, x0 + cw / 2, ys[2], "rejected       rejected", size=fs.FS_SMALL, color=REJECTED)
        txt(ax, xs, ys[0] + 0.24, "source", size=fs.FS_SMALL, color=fs.SRC)
        txt(ax, xt, ys[0] + 0.24, "target", size=fs.FS_SMALL, color=fs.TGT)
        txt(ax, x0 + cw / 2, 0.22, notes[m], size=fs.FS_SMALL, color=REJECTED if m == 2 else INK, linespacing=1.3)


# ------------------------------------------------------------------------------------------------------------- panel c
def panel_c(sh, y0, h):
    W = 7.2
    sh.panel("c", 0, y0, W, y0 + h, "ConfidenceOT framework (schematic of the frozen benchmark configuration)")
    H = h - 0.22
    ax = canvas(sh, 0, y0, W, H)
    widths = [2.30, 2.20, 2.55]; gap = 0.075
    xs = [0.0, widths[0] + gap, widths[0] + widths[1] + 2 * gap]
    heads = ["I  Cell-state representation", "II  Rejection-cost calibration", "III  Joint transport and rejection"]
    for x, w, hd in zip(xs, widths, heads):
        ax.add_patch(Rectangle((x, 0.02), w, H - 0.04, fc=fs.PALE, ec="none", zorder=0))
        txt(ax, x + 0.08, H - 0.12, hd, size=fs.FS_TITLE, ha="left")
    # ---- I
    x = xs[0]; yy = H - 0.42; step = 0.36
    steps = ["counts (source, target)",
             "rank encoding: per cell, top 512 genes\nvalue 1 - r / 512 (ties: expected value)",
             "W_full: each side weighted 1/2;\n2,000 genes, scaled, PCA 50, unit rows",
             None,
             r"cost $C_{ij}=\Vert x_i-y_j\Vert^2$ / median"]
    for i, s in enumerate(steps):
        y = yy - i * step
        if s is None:
            # MNN correction gate with its two branches
            ax.add_patch(Polygon([(x + 0.26, y + 0.10), (x + 0.40, y), (x + 0.26, y - 0.10), (x + 0.12, y)], closed=True,
                                 fc="white", ec=INK, lw=0.6, zorder=3))
            txt(ax, x + 0.47, y + 0.07, "MNN correction gate (not a cell decision)", size=fs.FS_SMALL, ha="left")
            txt(ax, x + 0.47, y - 0.06, "open: shift target locally | closed: unchanged", size=fs.FS_SMALL, ha="left")
            continue
        ax.add_patch(Rectangle((x + 0.15, y - 0.07), 0.22, 0.14, fc="white", ec=fs.NEUTRAL, lw=0.5, zorder=3))
        txt(ax, x + 0.47, y, s, size=fs.FS_SMALL, ha="left", linespacing=1.25)
        if i < len(steps) - 1:
            arrow(ax, x + 0.26, y - 0.09, x + 0.26, y - step + 0.11, ms=4)
    # ---- II
    x = xs[1]
    cy = H - 0.55
    rng = np.random.default_rng(3)
    px, py = rng.normal(0, 0.16, 60), rng.normal(0, 0.10, 60)
    half = rng.permutation(60) < 30
    ax.scatter(x + 0.45 + px[half], cy + py[half], s=2.2, color="#555B61", lw=0, zorder=3)
    ax.scatter(x + 0.45 + px[~half], cy + py[~half], s=2.2, color=fs.NEUTRAL, lw=0, zorder=3)
    txt(ax, x + 0.45, cy - 0.24, "one side, random halves", size=fs.FS_SMALL)
    txt(ax, x + 1.40, cy + 0.06, "null pair with no unmatched\ncells by construction", size=fs.FS_SMALL, linespacing=1.25)
    txt(ax, x + 1.40, cy - 0.17, "(source, then target)", size=fs.FS_SMALL)
    arrow(ax, x + 1.10, cy - 0.36, x + 1.10, cy - 0.50, ms=4)
    txt(ax, x + 1.10, cy - 0.58, "M4-E on each null at cost c", size=fs.FS_SMALL)
    # acceptance curve (schematic)
    ax2 = sh.ax(xs[1] + 0.42, y0 + 0.24, 1.55, 0.95)
    c = np.linspace(0, 1, 200); acc = 1 / (1 + np.exp(-(c - 0.42) / 0.07))
    ax2.plot(c, acc, color=INK, lw=0.9)
    cstar = c[np.argmax(acc >= 0.99)]
    ax2.axhline(0.99, **fs.REF_KW); ax2.axvline(cstar, color=REJECTED, lw=0.8)
    ax2.set_xlim(0, 1); ax2.set_ylim(0, 1.05); ax2.set_xticks([]); ax2.set_yticks([0, 0.99]); ax2.set_yticklabels(["0", "0.99"])
    ax2.set_xlabel("rejection cost c", fontsize=fs.FS_SMALL, labelpad=1)
    ax2.set_ylabel("null cells accepted", fontsize=fs.FS_SMALL, labelpad=1)
    ax2.tick_params(labelsize=fs.FS_SMALL)
    fs.tidy(ax2)
    ax2.text(cstar + 0.03, 0.30, "c* = smallest c\nwith both halves\n>= 0.99 accepted", fontsize=fs.FS_SMALL, color=REJECTED,
             va="center", linespacing=1.25)
    # ---- III
    x = xs[2]
    txt(ax, x + 0.10, H - 0.36, r"$\tilde C_{ij}=C_{ij}$ if $\delta_i\eta_j=1$, else $c$", size=fs.FS_SMALL, ha="left")
    lines = [(r"$\pi \leftarrow \arg\min\ \langle\tilde C,\pi\rangle+\varepsilon\mathrm{KL}(\pi\Vert ab^{\top})"
              r"+\lambda\mathrm{KL}(\pi\mathbf{1}\Vert a)+\lambda\mathrm{KL}(\pi^{\top}\mathbf{1}\Vert b)$", "transport"),
             (r"$\delta_i=1 \Leftrightarrow \sum_j \pi_{ij}\eta_j(C_{ij}-c)<0$", "source gate"),
             (r"$\eta_j=1 \Leftrightarrow \sum_i \pi_{ij}\delta_i(C_{ij}-c)<0$", "target gate")]
    for i, (s, lab) in enumerate(lines):
        y = H - 0.62 - i * 0.30
        txt(ax, x + 0.10, y, lab, size=fs.FS_SMALL, ha="left", color=fs.SRC if i == 1 else (fs.TGT if i == 2 else INK))
        txt(ax, x + 0.10, y - 0.12, s, size=fs.FS_SMALL - 0.3, ha="left")
    arrow(ax, x + 2.45, H - 1.30, x + 2.45, H - 0.62, rad=0.0, ms=4)
    txt(ax, x + 2.40, H - 0.96, "repeat until\ngates fixed", size=fs.FS_SMALL, ha="right", linespacing=1.2)
    txt(ax, x + 0.10, H - 1.50, r"$\varepsilon=0.1,\ \lambda=1$; c from II", size=fs.FS_SMALL, ha="left")
    # output matrix
    ox, oy, s = x + 0.20, 0.18, 0.62
    nr, nc = 0.72, 0.68
    ax.add_patch(Rectangle((ox, oy + s * (1 - nr)), s * nc, s * nr, fc=tint(RETAINED, 0.35), ec=RETAINED, lw=0.9, zorder=3))
    ax.add_patch(Rectangle((ox, oy), s, s * (1 - nr), fc=tint(REJECTED, 0.25), ec="none", zorder=2))
    ax.add_patch(Rectangle((ox + s * nc, oy), s * (1 - nc), s, fc=tint(REJECTED, 0.25), ec="none", zorder=2))
    ax.add_patch(Rectangle((ox, oy), s, s, fc="none", ec=INK, lw=0.5, zorder=4))
    txt(ax, ox - 0.05, oy + s / 2, "source", size=fs.FS_SMALL, ha="right", rotation=90)
    txt(ax, ox + s / 2, oy + s + 0.06, "target", size=fs.FS_SMALL)
    txt(ax, ox + s + 0.10, oy + s * 0.70, "retained x retained:\nthe output coupling", size=fs.FS_SMALL, color=RETAINED, ha="left",
        linespacing=1.2)
    txt(ax, ox + s + 0.10, oy + s * 0.20, "rows / columns of\nrejected cells", size=fs.FS_SMALL, color=REJECTED, ha="left",
        linespacing=1.2)


# ------------------------------------------------------------------------------------------------------------- panel d
def unit_data():
    c = pd.read_csv(CELLS, sep="\t")
    E = pd.read_csv(EFF, sep="\t")
    e = E[(E.level == "L5_batch_perturb_imbalance") & (E.replicate == 101) & (E.case == "population_lost")
          & (E.method == "ConfidenceOT-UOT")]
    assert len(e) == 1; e = e.iloc[0]
    sc = {}
    for s in ("source", "target"):
        d = c[c.side == s]; rej = d.rejected.to_numpy(bool); pos = d.should_reject.to_numpy(bool)
        tp, fp, fn, tn = (rej & pos).sum(), (rej & ~pos).sum(), (~rej & pos).sum(), (~rej & ~pos).sum()
        if pos.any():
            v = 2 * tp / (2 * tp + fp + fn); assert abs(v - e[f"rejection_f1_{s}"]) < 1e-12; sc[s] = ("Rejection F1", v)
        else:
            v = fp / (fp + tn); assert abs(v - e[f"frr_{s}"]) < 1e-12; sc[s] = ("FRR", v)
    M = pd.read_csv(ROW / "group_mass_m4e_block.tsv", sep="\t", index_col=0)
    assert abs(M.values.sum() - e.M_eff) < 1e-12
    pm = pd.read_csv(ROW / "pair_metrics.csv"); pm = pm[pm.method == "M4-E"].iloc[0]
    return c, sc, M, float(e.M_eff), float(pm.transported_mass)


def panel_d(sh, y0, h, src: Path):
    c, sc, M, m_eff, m_full = unit_data()
    c.to_csv(src / "Figure1d_cells.tsv", sep="\t", index=False)
    W = 7.2
    sh.panel("d", 0, y0, W, y0 + h, "Real output: Splatter L5, replicate 101, Case 2a (one population lost from the target)")
    X, Y = c.umap1_md2_sp4.to_numpy(), c.umap2_md2_sp4.to_numpy()
    xl = (X.min(), X.max()); yl = (Y.min(), Y.max()); pad = 0.04 * (xl[1] - xl[0]), 0.04 * (yl[1] - yl[0])
    s = 0.74; lab_w = 0.95; gap = 0.06
    top = y0 + h - 0.42
    rows = [("States", "group"), ("Ground truth", "should_reject"), ("ConfidenceOT-UOT", "rejected")]
    for j, side in enumerate(("source", "target")):
        sh.text(lab_w + j * (s + gap) + s / 2, top + 0.04, side.capitalize(), fontsize=fs.FS_AXLAB, ha="center", va="bottom",
                color=fs.SRC if side == "source" else fs.TGT)
    for i, (name, col) in enumerate(rows):
        yb = top - (i + 1) * s - i * 0.13
        sh.text(lab_w - 0.06, yb + s / 2, name, fontsize=fs.FS_ANNOT, ha="right", va="center", color=INK)
        for j, side in enumerate(("source", "target")):
            ax = sh.ax(lab_w + j * (s + gap), yb, s, s)
            ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_color(fs.GUIDE); sp.set_linewidth(0.5)
            ax.set_xlim(xl[0] - pad[0], xl[1] + pad[0]); ax.set_ylim(yl[0] - pad[1], yl[1] + pad[1])
            d = c[c.side == side]
            if col == "group":
                ax.scatter(d.umap1_md2_sp4, d.umap2_md2_sp4, s=0.25, c=d.group.map(GROUPC), lw=0, rasterized=True)
            else:
                rej = d[col].to_numpy(bool)
                for m, cc, z in ((~rej, RETAINED, 1), (rej, REJECTED, 2)):
                    ax.scatter(d.umap1_md2_sp4[m], d.umap2_md2_sp4[m], s=0.25, c=cc, lw=0, alpha=0.85, rasterized=True, zorder=z)
            if col == "rejected":
                k, v = sc[side]
                ax.text(0.5, -0.04, f"{k} {v:.2f}", transform=ax.transAxes, fontsize=fs.FS_SMALL, ha="center", va="top", color=INK)
    sh.text(lab_w, top - 3 * s - 2 * 0.13 - 0.20, "UMAP of the OT coordinates, display only", fontsize=fs.FS_SMALL, ha="left",
            va="top", color=INK)
    # keys (one for the three rows)
    kx = lab_w + 2 * (s + gap) + 0.10
    ky = top - 0.10
    for g_i, (g, col) in enumerate(GROUPC.items()):
        yk = ky - g_i * 0.12
        sh.ax(kx, yk - 0.03, 0.06, 0.06).scatter([0], [0], s=7, c=col, lw=0); sh.fig.axes[-1].set_axis_off()
        sh.text(kx + 0.09, yk, g.replace("Group", "group ") + (" (lost)" if g == "Group5" else ""), fontsize=fs.FS_SMALL,
                va="center", color=INK)
    for k_i, (col, t1) in enumerate(((RETAINED, "retained (truth: should be retained)"),
                                     (REJECTED, "rejected (truth: should be rejected)"))):
        yk = top - s - 0.13 - 0.18 - k_i * 0.14
        sh.ax(kx, yk - 0.03, 0.06, 0.06).scatter([0], [0], s=7, c=col, lw=0); sh.fig.axes[-1].set_axis_off()
        sh.text(kx + 0.09, yk, t1, fontsize=fs.FS_SMALL, va="center", color=INK)
    # coupling heatmap
    rows_g = list(M.index); cols_g = list(M.columns)
    share = M.div(M.sum(axis=1).replace(0, np.nan), axis=0)
    hx, hy, hw, hh = 4.95, y0 + 0.35, 1.25, 1.40
    ax = sh.ax(hx, hy, hw, hh)
    cmap = LinearSegmentedColormap.from_list("ret", ["#FFFFFF", RETAINED])
    ax.imshow(share.fillna(0).to_numpy(), cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(len(rows_g)):
        if M.iloc[i].sum() == 0:
            ax.add_patch(Rectangle((-0.5, i - 0.5), len(cols_g), 1, fc=fs.PALE, ec="none"))
            ax.text((len(cols_g) - 1) / 2, i, "no retained cells", fontsize=fs.FS_SMALL, ha="center", va="center", color=INK)
            continue
        for j in range(len(cols_g)):
            v = share.iloc[i, j]
            ax.text(j, i, f"{v:.2f}", fontsize=fs.FS_SMALL, ha="center", va="center", color="white" if v > 0.6 else INK)
    ax.set_xticks(range(len(cols_g))); ax.set_xticklabels([g.replace("Group", "") for g in cols_g], fontsize=fs.FS_SMALL)
    ax.set_yticks(range(len(rows_g))); ax.set_yticklabels([g.replace("Group", "") for g in rows_g], fontsize=fs.FS_SMALL)
    ax.set_xlabel("target group", fontsize=fs.FS_SMALL, labelpad=1); ax.set_ylabel("source group", fontsize=fs.FS_SMALL, labelpad=1)
    ax.xaxis.set_label_position("top"); ax.xaxis.tick_top()
    ax.set_title("retained x retained coupling, row share", fontsize=fs.FS_ANNOT, pad=14)
    # row mass bars
    bx = sh.ax(hx + hw + 0.08, hy, 0.55, hh)
    rm = M.sum(axis=1).to_numpy()
    bx.barh(range(len(rows_g)), rm, color=RETAINED, height=0.55)
    bx.set_ylim(len(rows_g) - 0.5, -0.5); bx.set_yticks([]); bx.set_xlim(0, max(rm) * 1.15)
    bx.set_xticks([0, 0.1]); bx.tick_params(labelsize=fs.FS_SMALL)
    fs.tidy(bx, left=False)
    bx.set_xlabel("row mass", fontsize=fs.FS_SMALL, labelpad=1)
    sh.text(hx, hy - 0.22, f"effective mass {m_eff:.2f} (full internal coupling {m_full:.2f}; input mass 1 per side)",
            fontsize=fs.FS_SMALL, ha="left", va="top", color=INK)
    out = M.copy(); out["row_mass"] = rm; out.to_csv(src / "Figure1d_group_mass.tsv", sep="\t")
    json.dump({"unit": UNIT, "scores": {k: list(v) for k, v in sc.items()}, "M_eff": m_eff, "full_coupling_mass": m_full},
              open(src / "Figure1d_meta.json", "w"), indent=1, default=float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = Path(a.out or HERE / f"out_{a.version}")
    src = out / "source_data"; src.mkdir(parents=True, exist_ok=False)
    fs.apply()
    ha, hb, hc, hd = 1.75, 2.05, 2.30, 2.65
    H = ha + hb + hc + hd + 0.30
    sh = fs.Sheet(7.2, H, f"Figure1_{a.version}")
    y = H - ha
    panel_a(sh, y, ha); y -= hb + 0.10
    panel_b(sh, y, hb); y -= hc + 0.10
    panel_c(sh, y, hc); y -= hd + 0.05
    panel_d(sh, y, hd, src)
    sh.save(out)


if __name__ == "__main__":
    main()

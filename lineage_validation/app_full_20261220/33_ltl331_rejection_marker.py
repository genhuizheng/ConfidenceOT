"""Three ways to put the rejection decision and a marker's expression in one UMAP, rendered and compared.

Nothing here recomputes anything. The joint UMAP coordinates, the per-cell retained / rejected flags and the
expression values are read from `analysis/ltl331/cells.tsv.gz` exactly as the figure reads them; the only new
object is the *display* field in option B, which is the local rejected fraction of the cells themselves.

The rejection shown is the source side of 12 -> 16 weeks for the 12 wk AR-low PRAD population - the gate that
says these cells have no later correspondence. The 8 -> 12 gate is a separate decision and is never merged
with it.

    python 33_ltl331_rejection_marker.py --version D1 [--markers NKX3-1 AR FOLH1]
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RES = ROOT / "results" / "app_full_20261220"
sys.path.insert(0, str(ROOT / "lineage_validation" / "app_bio_20261201"))
import nbt_style as st  # noqa: E402


def _load(stem):
    spec = importlib.util.spec_from_file_location(stem[:2], HERE / stem)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


F = _load("23_ltl331_figure.py")
G = _load("29_ltl331_figure_v2.py")
V = _load("31_ltl331_figure_v3.py")      # for the one focal window every panel shares

RET, REJ, BG = F.RET, F.REJ, F.BG
blank = F.blank

# display settings for the contour in option B, fixed before anything was rendered
GRID, SIGMA, MIN_CELLS, LEVELS = 56, 1.6, 10.0, (0.5, 0.75, 0.9)


def rejected_fraction_field(g, zb, grid=GRID, sigma=SIGMA, min_cells=MIN_CELLS):
    """The local rejected fraction of the focal cells on a grid: smoothed rejected count divided by smoothed
    total count, masked where fewer than `min_cells` cells contribute. It is normalised by the total, so it
    does not inherit the 8,466 : 2,596 imbalance; it is a picture of where the cells are rejected, not an
    estimated decision boundary."""
    xe = np.linspace(zb[0], zb[1], grid + 1)
    ye = np.linspace(zb[2], zb[3], grid + 1)
    tot, _, _ = np.histogram2d(g.umap1, g.umap2, bins=[xe, ye])
    rej, _, _ = np.histogram2d(g.umap1[~g.fwd_retained], g.umap2[~g.fwd_retained], bins=[xe, ye])
    tot_s = gaussian_filter(tot, sigma, mode="nearest")
    rej_s = gaussian_filter(rej, sigma, mode="nearest")
    # the smoothing spreads a cell over ~2 pi sigma^2 bins, so put the support test on the same scale
    support = tot_s * (2 * np.pi * sigma ** 2)
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(support >= min_cells, rej_s / np.maximum(tot_s, 1e-12), np.nan)
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    return xc, yc, frac.T, float(np.nanmin(frac)), float(np.nanmax(frac))


def local_fraction_per_cell(g, zb, **kw):
    """The same field, read back at each cell's own position, so it can be drawn on the cells themselves
    instead of as a painted grid. Cells outside the supported region get NaN."""
    xc, yc, frac, lo, hi = rejected_fraction_field(g, zb, **kw)
    ix = np.clip(np.searchsorted(xc, g.umap1.to_numpy()), 0, len(xc) - 1)
    iy = np.clip(np.searchsorted(yc, g.umap2.to_numpy()), 0, len(yc) - 1)
    return frac[iy, ix], (xc, yc, frac)


def _expr(g, gene):
    v = g["expr__" + gene].to_numpy()
    lo, hi = np.percentile(v, [1, 99])
    return v, lo, hi


def _frame(ax, zb):
    ax.set_xlim(zb[0], zb[1])
    ax.set_ylim(zb[2], zb[3])


def design_a(sh, inzoom, g, zb, gene, x, y, w, h, title=True):
    """Fill is expression, a dark ring is rejected by the 12->16 source gate."""
    ax = sh.ax(x, y, w, h); blank(ax); _frame(ax, zb)
    ax.scatter(inzoom.umap1, inzoom.umap2, s=0.5, c=BG, linewidths=0, rasterized=True)
    v, lo, hi = _expr(g, gene)
    o = np.argsort(v)
    gg, vv = g.iloc[o], np.clip(v[o], lo, hi)
    rej = ~gg.fwd_retained.to_numpy()
    ax.scatter(gg.umap1[~rej], gg.umap2[~rej], s=1.1, c=vv[~rej], cmap="magma_r", vmin=lo, vmax=hi,
               linewidths=0, rasterized=True)
    im = ax.scatter(gg.umap1[rej], gg.umap2[rej], s=1.1, c=vv[rej], cmap="magma_r", vmin=lo, vmax=hi,
                    linewidths=0.12, edgecolors="#1B3A4B", rasterized=True)
    if title:
        ax.set_title(f"{gene}  ·  A: ring = rejected", fontsize=st.FS_SUB, color=st.INK, pad=1.6)
    return im, lo, hi


def design_b(sh, inzoom, g, zb, gene, x, y, w, h, title=True):
    """Expression as colour, with contours of the cells' own local rejected fraction over it."""
    ax = sh.ax(x, y, w, h); blank(ax); _frame(ax, zb)
    ax.scatter(inzoom.umap1, inzoom.umap2, s=0.5, c=BG, linewidths=0, rasterized=True)
    v, lo, hi = _expr(g, gene)
    o = np.argsort(v)
    im = ax.scatter(g.umap1.to_numpy()[o], g.umap2.to_numpy()[o], s=1.1, c=np.clip(v[o], lo, hi),
                    cmap="magma_r", linewidths=0, rasterized=True)
    xc, yc, frac, _, _ = rejected_fraction_field(g, zb)
    cs = ax.contour(xc, yc, frac, levels=list(LEVELS), colors="#1B3A4B",
                    linewidths=(0.4, 0.55, 0.7), zorder=5)
    ax.clabel(cs, fmt=lambda t: f"{t:.2f}", fontsize=4.0, inline=True, inline_spacing=2)
    if title:
        ax.set_title(f"{gene}  ·  B: contours = local rejected fraction", fontsize=st.FS_SUB,
                     color=st.INK, pad=1.6)
    return im, lo, hi


def design_c(sh, inzoom, g, zb, gene, x, y, w, h, gap=0.06, title=True):
    """The same marker twice on the same coordinates and the same colour scale: retained, then rejected."""
    v, lo, hi = _expr(g, gene)
    im = None
    ww = (w - gap) / 2
    for i, (lab, m) in enumerate((("retained", g.fwd_retained.to_numpy()),
                                  ("rejected", ~g.fwd_retained.to_numpy()))):
        ax = sh.ax(x + i * (ww + gap), y, ww, h); blank(ax); _frame(ax, zb)
        ax.scatter(inzoom.umap1, inzoom.umap2, s=0.5, c=BG, linewidths=0, rasterized=True)
        o = np.argsort(v[m])
        im = ax.scatter(g.umap1.to_numpy()[m][o], g.umap2.to_numpy()[m][o], s=1.1,
                        c=np.clip(v[m][o], lo, hi), cmap="magma_r", vmin=lo, vmax=hi,
                        linewidths=0, rasterized=True)
        ax.set_title(f"{lab}  {m.sum():,}" + (f"  ·  {gene}" if i == 0 else ""),
                     fontsize=st.FS_SUB, color=st.INK, pad=1.6)
    return im, lo, hi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    ap.add_argument("--markers", nargs="+", default=["NKX3-1", "AR", "FOLH1"])
    a = ap.parse_args()
    out = RES / "figures" / "ltl331" / a.version
    out.mkdir(parents=True, exist_ok=True)

    C, flows, fits, links, gsea, deg_i, cj = F.load()
    C = G.add_columns(C)
    st.apply()
    g = G.focal(C)
    zb = V.zoom_box(g)
    inzoom = C[(C.umap1.between(zb[0], zb[1])) & (C.umap2.between(zb[2], zb[3]))]
    print(f"focal {len(g):,} cells · {int((~g.fwd_retained).sum()):,} rejected by the 12->16 source gate")

    xc, yc, frac, fmin, fmax = rejected_fraction_field(g, zb)
    print(f"local rejected fraction over the window: {fmin:.3f} to {fmax:.3f} "
          f"(global {float((~g.fwd_retained).mean()):.3f})")
    pd.DataFrame(frac, index=np.round(yc, 4), columns=np.round(xc, 4)).to_csv(
        out / "rejected_fraction_field.tsv", sep="\t")

    ZASP = (zb[1] - zb[0]) / (zb[3] - zb[2])
    pw = 1.62
    ph = pw / ZASP
    rows = len(a.markers)
    sh = st.Sheet(7.09, 0.42 + rows * (ph + 0.34))
    for r, gene in enumerate(a.markers):
        yy = 0.30 + (rows - 1 - r) * (ph + 0.34)
        im, lo, hi = design_a(sh, inzoom, g, zb, gene, 0.36, yy, pw, ph)
        design_b(sh, inzoom, g, zb, gene, 0.36 + pw + 0.22, yy, pw, ph)
        design_c(sh, inzoom, g, zb, gene, 0.36 + 2 * (pw + 0.22), yy, 2 * pw + 0.22 - 0.30, ph)
        ca = sh.ax(0.12, yy + 0.10, 0.045, ph - 0.20)
        cb = plt.colorbar(im, cax=ca); cb.outline.set_visible(False)
        cb.ax.yaxis.set_ticks_position("left"); cb.ax.yaxis.set_label_position("left")
        cb.set_ticks([lo, hi]); cb.set_ticklabels([f"{lo:.1f}", f"{hi:.1f}"])
        cb.ax.tick_params(labelsize=st.FS_MIN, length=1.4, color=st.RULE, labelcolor=st.INK)
        cb.set_label(gene, fontsize=st.FS_MIN, labelpad=1, color=st.INK)
    sh.text(0.36, sh.H - 0.18, "Three ways to show the 12\u219216 source rejection with marker expression, "
                               "same cells, same window, same colour scale",
            fontsize=st.FS_SUB, color=st.INK, va="center")
    sh.save(out, "designs_A_B_C", dpi=300)
    print("wrote", out)


if __name__ == "__main__":
    main()

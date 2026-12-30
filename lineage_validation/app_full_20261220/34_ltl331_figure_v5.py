"""LTL331, one integrated figure: the global landscape, the state-level result, the focal population, and
the rejection decision shown together with marker expression.

Against 31_ (two sheets, a-l) this version:
  * is ONE sheet. Its height is computed from the rows, not assumed, and printed.
  * restores the global Feature UMAPs (AR, KLK3, NCAM1, ASCL1, FOXA2, VIM, AD / NE / EMT panels) and the
    global multi-comparison GSEA heatmap, both from 23_, which the focused version had replaced.
  * adds the integrated rejection x expression panel: the same marker drawn twice on the same coordinates,
    the same window and the same colour scale, once for the cells the 12->16 source gate retains and once
    for those it rejects, beside the cells' own local rejected fraction (33_).
  * drops the volcano. The differential expression is kept in the source data and the supplement.

Nothing is recomputed: coordinates, gates, couplings, expression, DE and GSEA are read as they were fitted.

    python 34_ltl331_figure_v5.py --version E1 [--what main|assets]
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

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
V = _load("31_ltl331_figure_v3.py")
M = _load("33_ltl331_rejection_marker.py")

STATES, SCOL, SHORT = F.STATES, F.SCOL, V.SHORT
PAIRS, PSHORT, TIMES, TLAB = F.PAIRS, F.PSHORT, F.TIMES, F.TLAB
RET, REJ, BG = F.RET, F.REJ, F.BG
blank, umap, tint = F.blank, F.umap, V.tint
FOCAL_TIME, FOCAL_STATE, BACK, FWD = G.FOCAL_TIME, G.FOCAL_STATE, G.BACK, G.FWD
FOCAL_CLUSTER, CATS, CATCOL = G.FOCAL_CLUSTER, G.CATS, G.CATCOL

# the integrated panel's markers: the three the brief prioritises, then the two programmes that carry the
# adjusted effect. CHGA / SYP are not detected in this population and stay in the supplement.
INT_GENES = ["NKX3-1", "AR", "FOLH1"]
INT_GENES2 = ["KLK3"]
INT_PROGS = [("score__AUTHORS_Fig2D_program_panel_PRAD", "PRAD programme"),
             ("score__AUTHORS_canonical_annotation_AD", "AD programme")]


# ---------------------------------------------------------------- k: rejection and expression together
def aligned_pair(sh, inzoom, g, zb, col, lab, x, y, w, h, gap, cmap="magma_r"):
    """One marker, twice: retained then rejected by the 12->16 source gate. Same coordinates, same window,
    same colour scale, same background. Option C of the three designs rendered in 33_; A buried the signal
    under 9,026 outlines and B's contours repeated on every marker became the panel's loudest feature."""
    v = g[col].to_numpy().astype(float)
    lo, hi = np.nanpercentile(v, [1, 99])
    hi = max(hi, lo + 1e-9)
    im = None
    for i, (sub, m) in enumerate((("retained", g.fwd_retained.to_numpy()),
                                  ("rejected", ~g.fwd_retained.to_numpy()))):
        ax = sh.ax(x + i * (w + gap), y, w, h); blank(ax)
        ax.scatter(inzoom.umap1, inzoom.umap2, s=0.45, c=BG, linewidths=0, rasterized=True)
        o = np.argsort(v[m])
        im = ax.scatter(g.umap1.to_numpy()[m][o], g.umap2.to_numpy()[m][o], s=1.0,
                        c=np.clip(v[m][o], lo, hi), cmap=cmap, vmin=lo, vmax=hi, linewidths=0,
                        rasterized=True)
        ax.set_xlim(zb[0], zb[1]); ax.set_ylim(zb[2], zb[3])
        ax.set_title(f"{lab}\n{sub}  {int(m.sum()):,}" if i == 0 else f"\n{sub}  {int(m.sum()):,}",
                     fontsize=st.FS_SUB, color=st.INK, pad=1.4, linespacing=1.2)
        ax.text(0.98, 0.02, f"{lo:.1f}\u2013{hi:.1f}", transform=ax.transAxes, ha="right", va="bottom",
                fontsize=st.FS_MIN, color=st.INK)
    return im, lo, hi


def paired_grid(sh, inzoom, g, zb, items, x, y, cw, ch, gap, rowgap=0.30, labels=True):
    """Columns are markers or programmes, the upper row is the cells the 12->16 source gate retains and the
    lower row those it rejects. Within a column both rows share one colour scale, one window, one point
    size and one plotting order, so the only thing that differs between them is which cells are drawn.
    The two rows hold 2,036 and 9,026 cells, so the lower row is denser everywhere: density is the group
    size, not expression."""
    ret = g.fwd_retained.to_numpy()
    for j, (col, lab) in enumerate(items):
        v = g[col].to_numpy().astype(float)
        lo, hi = np.nanpercentile(v, [1, 99])
        hi = max(hi, lo + 1e-9)
        cx = x + j * (cw + gap)
        for i, m in enumerate((ret, ~ret)):
            ax = sh.ax(cx, y + (1 - i) * (ch + rowgap), cw, ch); blank(ax)
            ax.scatter(inzoom.umap1, inzoom.umap2, s=0.45, c=BG, linewidths=0, rasterized=True)
            o = np.argsort(v[m])
            ax.scatter(g.umap1.to_numpy()[m][o], g.umap2.to_numpy()[m][o], s=1.0,
                       c=np.clip(v[m][o], lo, hi), cmap="magma_r", vmin=lo, vmax=hi, linewidths=0,
                       rasterized=True)
            ax.set_xlim(zb[0], zb[1]); ax.set_ylim(zb[2], zb[3])
            if i == 0:
                ax.set_title(lab, fontsize=st.FS_SUB, color=st.INK, pad=1.6)
        sh.text(cx + cw / 2, y - 0.09, f"{lo:.1f}\u2013{hi:.1f}", ha="center", va="center",
                fontsize=st.FS_MIN, color=st.INK)
    if labels:
        for i, (t_, n_) in enumerate((("retained", int(ret.sum())), ("rejected", int((~ret).sum())))):
            sh.text(x - 0.07, y + (1 - i) * (ch + rowgap) + ch / 2, f"{t_}\n{n_:,}", ha="right",
                    va="center", fontsize=st.FS_SUB, color=st.INK, linespacing=1.25)


def section(sh, y, label):
    """A rule and three words, so the three parts of the argument are visible without reading the caption."""
    ax = sh.ax(0.02, y, 7.05, 0.02); blank(ax); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.plot([0, 1], [0.5, 0.5], color=st.RULE, lw=0.6, solid_capstyle="butt")
    sh.text(0.02, y + 0.12, label, fontsize=st.FS_TITLE, color=st.INK, va="center")


def field_panel(sh, inzoom, g, zb, x, y, w, h):
    """Where the focal cells are rejected, as the cells' own local rejected fraction: smoothed rejected
    count over smoothed total count on a 56 x 56 grid (sigma 1.6 bins), blank where fewer than 10 cells
    contribute. Normalised by the total, so the 9,026 : 2,036 imbalance is divided out. It describes the
    observed cells, and it is not an estimated decision boundary."""
    ax = sh.ax(x, y, w, h); blank(ax)
    ax.scatter(inzoom.umap1, inzoom.umap2, s=0.45, c=BG, linewidths=0, rasterized=True)
    fc, (xc, yc, frac) = M.local_fraction_per_cell(g, zb)
    ok = np.isfinite(fc)
    o = np.argsort(fc[ok])
    im = ax.scatter(g.umap1.to_numpy()[ok][o], g.umap2.to_numpy()[ok][o], s=1.0, c=fc[ok][o],
                    cmap="RdYlBu_r", vmin=0, vmax=1, linewidths=0, rasterized=True)
    ax.set_xlim(zb[0], zb[1]); ax.set_ylim(zb[2], zb[3])
    ax.set_title("local rejected fraction\nof the same cells", fontsize=st.FS_SUB, color=st.INK, pad=1.4,
                 linespacing=1.2)
    return im, frac



# ---------------------------------------------------------------- the slide assets
# Each plot is drawn again at the size it will occupy on its slide and written to its own file, so the deck
# is built from separately movable pictures and never from a crop of the page. Six slides, because the
# figure now carries the global molecular context and the integrated panel as well.
ASSETS = [
    ("a_design",      1, (0.40, 0.88, 12.40, 2.20), "a"),
    ("b_umap",        1, (0.40, 3.40, 5.90, 3.45), "b"),
    ("b_collections", 1, (6.50, 3.40, 6.30, 3.45), ""),
    ("c_gates",       2, (0.40, 0.88, 12.40, 3.10), "c"),
    ("d_alluvial",    2, (0.40, 4.15, 12.40, 2.75), "d"),
    ("e_rejection",   3, (0.40, 0.88, 5.60, 3.05), "e"),
    ("f_mass",        3, (6.20, 0.88, 6.60, 3.05), "f"),
    ("g_matrices",    3, (0.40, 4.25, 12.40, 2.45), "g"),
    ("h_features",    4, (0.40, 0.88, 12.40, 2.55), "h"),
    ("m_gsea",        4, (0.40, 3.70, 12.40, 3.20), "m"),
    ("i_focal",       5, (0.40, 0.88, 7.40, 2.75), "i"),
    ("i_crossed",     5, (8.00, 0.88, 4.80, 2.75), ""),
    ("j_transport",   5, (0.40, 3.90, 7.00, 2.95), "j"),
    ("l_violins",     5, (7.70, 3.90, 5.10, 2.95), "l"),
    ("k_field",       6, (0.40, 1.95, 3.05, 3.85), "k"),
    ("k_paired",      6, (3.75, 1.75, 9.05, 4.35), ""),
]


def assets(out, C, flows, fits, gsea, box, S, g, zb, inzoom):
    adir = out / "assets"; adir.mkdir(parents=True, exist_ok=True)
    ASPECT = (box[1] - box[0]) / (box[3] - box[2])
    ZASP = (zb[1] - zb[0]) / (zb[3] - zb[2])
    man = []

    def paired_block(sh, items, w, h, left=1.10, gp=0.12, rowgap=0.44):
        """The slide version of the page's paired grid: columns are markers, the upper row is retained and
        the lower row rejected, one colour scale per column."""
        n = len(items)
        cw = (w - left - 0.18 - (n - 1) * gp) / n
        chh = min(cw / ZASP, (h - 0.80 - rowgap) / 2)
        cw = chh * ZASP
        x0 = left + (w - left - 0.18 - (n * cw + (n - 1) * gp)) / 2
        y0 = 0.34 + (h - 0.80 - rowgap - 2 * chh) / 2
        paired_grid(sh, inzoom, g, zb, items, x0, y0, cw, chh, gp, rowgap=rowgap)

    def draw(name, w, h):
        sh = st.Sheet(w, h)
        if name == "a_design":
            F.panel_a(sh, C, 0.10, 0.10, w - 0.20, h - 0.20)
        elif name == "b_umap":
            uh = min(h - 0.20, (w - 2.15) / ASPECT)
            uw = uh * ASPECT
            F.panel_b1(sh, C, box, 0.10, (h - uh) / 2, uw, uh)
            kb = sh.ax(uw + 0.26, 0.18, w - uw - 0.34, h - 0.36); blank(kb)
            kb.set_xlim(0, 1); kb.set_ylim(0, 1)
            for i, s_ in enumerate(STATES):
                kb.scatter([0.03], [0.95 - i * 0.090], s=16, c=SCOL[s_], linewidths=0)
                kb.text(0.09, 0.95 - i * 0.090, F.SLAB[s_], va="center", fontsize=st.FS_LEGEND,
                        color=st.INK)
            for i, (c_, t_) in enumerate(((RET, "retained"), (REJ, "rejected"),
                                          (BG, "no cell / no mass"))):
                kb.scatter([0.03], [0.18 - i * 0.075], s=16, c=c_, linewidths=0)
                kb.text(0.09, 0.18 - i * 0.075, t_, va="center", fontsize=st.FS_LEGEND, color=st.INK)
        elif name == "b_collections":
            cwv = (w - 0.30 - 3 * 0.16) / 4
            chv = cwv / ASPECT
            for i, t_ in enumerate(TIMES):
                r_, c_ = divmod(i, 4)
                ax = sh.ax(0.15 + c_ * (cwv + 0.16), h - 0.34 - (r_ + 1) * chv - r_ * 0.40, cwv, chv)
                m_ = (C.time == t_).to_numpy()
                umap(ax, C, box, C.state.map(SCOL).to_numpy(), s=0.25, bg=~m_)
                ax.set_title(f"{F.TLAB[t_]}  n={m_.sum():,}", fontsize=st.FS_SUB, color=st.INK, pad=1.4)
        elif name == "c_gates":
            cs_ = (h - 0.70) / 2
            _p, _t = F.PLAB, F.TLAB
            F.PLAB = {kk: PSHORT[kk] for kk in PSHORT}
            F.TLAB = {"w00": "pre", "w02": "2", "w04": "4", "w08": "8", "w12": "12", "w16": "16",
                      "w20R": "20R", "w22R": "22R"}
            F.panel_c(sh, C, box, 0.34, 0.26 + cs_ + 0.30, cs_, (w - 0.60 - 7 * cs_) / 6)
            F.PLAB, F.TLAB = _p, _t
        elif name == "d_alluvial":
            F.panel_bars(sh, C, flows, S, 0.55, 0.98, w - 0.75, h - 1.22)
            V.key_d(sh, 0.55, 0.08, w - 0.75, 0.58)
        elif name == "e_rejection":
            eh_ = (h - 1.00) / len(STATES)
            im = V.panel_e(sh, C, 1.80, 0.90, (w - 2.40) / 14, eh_)[0]
            ca = sh.ax(w - 0.44, 1.10, 0.07, h - 1.50)
            cb = plt.colorbar(im, cax=ca); cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=st.FS_MIN, length=1.6, color=st.RULE, labelcolor=st.INK)
            cb.set_label("rejected", fontsize=st.FS_MIN, labelpad=10, color=st.INK)
        elif name == "f_mass":
            fh_ = (h - 1.30) / len(STATES)
            axn = sh.ax(0.10, 1.00, 1.50, fh_ * len(STATES)); blank(axn)
            axn.set_xlim(0, 1); axn.set_ylim(len(STATES), 0)
            for i, s_ in enumerate(STATES):
                axn.add_patch(Rectangle((0.88, i + 0.24), 0.10, 0.52, facecolor=SCOL[s_], lw=0))
                axn.text(0.84, i + 0.5, SHORT[s_], ha="right", va="center", fontsize=st.FS_LEGEND,
                         color=st.INK)
            V.panel_f(sh, C, flows, 1.66, 1.00, (w - 1.80) / len(PAIRS), fh_)
            kf = sh.ax(0.10, 0.06, w - 0.20, 0.56); blank(kf)
            kf.set_xlim(0, 1); kf.set_ylim(0, 1)
            for i, (c_, t_) in enumerate(((SCOL["AR-low PRAD"], "retained \u2192 retained, same state"),
                                          ("#B9C7CF", "retained \u2192 retained, other states"),
                                          (tint(REJ, 0.45), "partner rejected"),
                                          (BG, "never transported"))):
                cx_, cy_ = (0.0 if i < 2 else 0.52), (0.80 - (i % 2) * 0.30)
                kf.add_patch(Rectangle((cx_, cy_ - 0.11), 0.022, 0.22, facecolor=c_, lw=0))
                kf.text(cx_ + 0.035, cy_, t_, va="center", fontsize=st.FS_LEGEND, color=st.INK)
            kf.text(0.0, 0.08, "each bar is that state's own nominal mass", fontsize=st.FS_MIN,
                    color=st.INK)
        elif name == "g_matrices":
            gc_ = min((h - 0.80) / len(STATES), (w - 1.25 - 6 * 0.16) / (7 * len(STATES)))
            im = V.panel_g(sh, fits, flows, 0.40, 0.30, gc_,
                           (w - 1.25 - 7 * len(STATES) * gc_) / 6)
            ca = sh.ax(w - 0.72, 0.45, 0.07, h - 1.15)
            cb = plt.colorbar(im, cax=ca); cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=st.FS_MIN, length=1.6, color=st.RULE, labelcolor=st.INK)
            cb.set_label("share of row", fontsize=st.FS_MIN, labelpad=10, color=st.INK)
        elif name == "h_features":
            hs_ = min((w - 0.30 - 8 * 0.10) / 9, h - 0.62)
            F.panel_e(sh, C, box, 0.15, 0.22 + (h - 0.62 - hs_) / 2, hs_,
                      (w - 0.30 - 9 * hs_) / 8, ncol=9)
        elif name == "m_gsea":
            M_, F_, G_ = F.gsea_matrix(gsea, nsets=12)
            rh_ = (h - 1.42) / M_.shape[0]
            cw_ = (w - 2.70) / M_.shape[1]
            im = F.panel_f(sh, gsea, 2.10, 1.12, cw_, rh_, nsets=12)[0]
            ca = sh.ax(2.10 + M_.shape[1] * cw_ + 0.22, 1.22, 0.07, h - 1.60)
            cb = plt.colorbar(im, cax=ca); cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=st.FS_MIN, length=1.6, color=st.RULE, labelcolor=st.INK)
            cb.set_label("NES", fontsize=st.FS_MIN, labelpad=10, color=st.INK)
            sh.text(2.10, 0.10, "dot: FDR < 0.05   \u00b7   grey: that cluster has no cells on that side, "
                                "so the comparison does not exist   \u00b7   dark / light strip: "
                                "source / target", fontsize=st.FS_MIN, color=st.INK, va="center")
        elif name == "i_focal":
            fs_ = min((w - 0.50) / 3 - 0.16, (h - 0.60) )
            fw_ = min(fs_ * ZASP, (w - 0.50) / 3 - 0.16)
            fh_ = fw_ / ZASP
            V.panel_h(sh, C, g, zb, 0.18, (h - fh_) / 2, fw_, fh_, 0.16)
        elif name == "i_crossed":
            G.panel_cross(sh, g, 0.12, 0.12, w - 0.24, h - 0.24, cols=2)
        elif name == "j_transport":
            jw_ = (w - 1.70 - 0.20) / 2
            V.panel_i(sh, 1.70, 0.62, jw_, h - 1.00)
            for ax_ in sh.fig.axes[-2:]:
                ax_.set_xlabel("")
            sh.text(1.70 + jw_ + 0.10, 0.22, "retained \u2192 retained mass", ha="center",
                    fontsize=st.FS_MIN, color=st.INK)
        elif name == "l_violins":
            V.panel_l(sh, g, 0.80, 0.46, w - 0.98, h - 0.70)
        elif name == "k_field":
            fhh = min(h - 0.90, (w - 0.24) / ZASP)
            fww = fhh * ZASP
            im, _ = field_panel(sh, inzoom, g, zb, (w - fww) / 2, 0.60 + (h - 0.90 - fhh) / 2,
                                fww, fhh)
            ca = sh.ax(0.30, 0.30, w - 0.60, 0.08)
            cb = plt.colorbar(im, cax=ca, orientation="horizontal"); cb.outline.set_visible(False)
            cb.set_ticks([0, 0.5, 1.0])
            cb.ax.tick_params(labelsize=st.FS_MIN, length=1.6, color=st.RULE, labelcolor=st.INK, pad=1)
            cb.set_label("local rejected fraction of the same cells", fontsize=st.FS_MIN, labelpad=1,
                         color=st.INK)
        elif name == "k_paired":
            paired_block(sh, [("expr__" + gn, gn) for gn in INT_GENES + INT_GENES2] + INT_PROGS, w, h)
        else:
            raise KeyError(name)
        return sh

    for name, slide, pos, letter in ASSETS:
        sh = draw(name, pos[2], pos[3])
        V.enlarge(sh, scale=1.55, floor=9.0)
        sh.save(adir, name, dpi=300)
        man.append({"name": name, "slide": slide, "left": pos[0], "top": pos[1],
                    "width": pos[2], "height": pos[3], "letter": letter,
                    "png": f"{name}.png", "pdf": f"{name}.pdf"})
    json.dump({"slide_size": [13.3333, 7.5], "assets": man}, open(adir / "manifest.json", "w"), indent=1)
    print(f"wrote {len(man)} plot assets to {adir}")


# ---------------------------------------------------------------- the page

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    ap.add_argument("--scale", type=float, default=1.0, help="shrink every panel by this factor")
    ap.add_argument("--what", default="main", choices=["main", "assets"])
    a = ap.parse_args()
    out = RES / "figures" / "ltl331" / a.version
    out.mkdir(parents=True, exist_ok=True)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)

    C, flows, fits, links, gsea, deg_i, cj = F.load()
    C = G.add_columns(C)
    assert len(C) == 51726
    box = F.umap_bounds(C)
    st.apply()
    g = G.focal(C)
    zb = V.zoom_box(g)
    inzoom = C[(C.umap1.between(zb[0], zb[1])) & (C.umap2.between(zb[2], zb[3]))]
    S = F.side_table(C)
    if a.what == "assets":
        assets(out, C, flows, fits, gsea, box, S, g, zb, inzoom)
        return

    L, Rr = 0.42, 7.00
    SPAN = Rr - L
    ASP = (box[1] - box[0]) / (box[3] - box[2])
    ZASP = (zb[1] - zb[0]) / (zb[3] - zb[2])
    k = a.scale

    def spread(n, size, span=SPAN):
        return (span - n * size) / (n - 1) if n > 1 else 0.0

    # ---- every row's height is declared first, so the sheet is exactly as tall as the figure needs
    bw = 0.72 * k                                   # one collection UMAP
    cs = 0.64 * k                                   # one gate UMAP
    ch = cs / ASP
    eh, ecw = 0.102 * k, 0.118 * k                  # panel e cell
    gc = 0.094 * k                                  # panel g cell
    hs = (SPAN - 8 * 0.055) / 9                     # one global feature UMAP (9 across, always full width)
    fw = 1.18 * k; fh = fw / ZASP                   # one focal UMAP
    ffw = 1.45 * k; ffh = ffw / ZASP                # the rejected-fraction panel, beside the grid
    gx0 = L + ffw + 0.52                            # where the paired grid starts
    cwp = (Rr - gx0 - 5 * 0.07) / 6                 # one cell of the paired grid
    chp = cwp / ZASP
    jh = 0.80 * k                                   # one focal-transport chart
    SEC = 0.40                                      # a section rule and its label
    nset = 12
    grh = 0.098 * k                                 # one GSEA row
    gcw = (SPAN - 1.62) / 42                        # one GSEA column

    ROWS = [
        ("a/b", 0.16, 1.52 * k),
        ("coll", 0.11, bw / ASP + 0.22),
        ("c", 0.16, 2 * ch + 0.38),
        ("d", 0.16, 0.78 * k + 0.30 + 0.34),
        ("e/f", 0.16, len(STATES) * eh + 0.50),
        ("g", 0.16, len(STATES) * gc + 0.38),
        ("h", 0.14, hs + 0.30),
        ("i", 0.14, fh + 0.30),
        ("j", 0.14, jh + 0.44),
        ("k", 0.14, max(2 * chp + 0.26 + 0.26, ffh + 0.32)),
        ("l", 0.14, 0.98 * k + 0.30),
        ("m", 0.14, nset * grh + 0.76),
    ]
    GAP = 0.09
    H = 0.12 + sum(t + c for _, t, c in ROWS) + GAP * (len(ROWS) - 1) + 3 * SEC + 0.15
    print(f"  rows need {H:.2f} in = {H * 25.4:.0f} mm at 180 mm wide "
          f"({'fits' if H <= 9.72 else f'{H - 9.72:.2f} in over a 247 mm page'})")

    sh = st.Sheet(7.09, H)
    cur = [H - 0.12]

    def row(title_h, content_h):
        t = cur[0] - title_h
        y = t - content_h
        cur[0] = y - GAP
        return t, y

    def ttl(*_a, **_k):
        return None

    # ================================================================ I. the global landscape
    cur[0] -= SEC - 0.12
    section(sh, cur[0] + 0.06, "I   the global cellular landscape")
    cur[0] -= 0.06

    # ---------------------------------------------------------------- a, b
    t, y = row(*ROWS[0][1:])
    F.panel_a(sh, C, 0.10, y + 0.34, 3.14, ROWS[0][2] - 0.34)
    sh.panel("a", 0.02, t)
    ks = sh.ax(0.16, y + 0.02, 3.00, 0.30); blank(ks); ks.set_xlim(0, 1); ks.set_ylim(0, 1)
    for i, s_ in enumerate(STATES):
        ks.scatter([0.01 + (i % 4) * 0.252], [0.76 - (i // 4) * 0.46], s=11, c=SCOL[s_], linewidths=0)
        ks.text(0.035 + (i % 4) * 0.252, 0.76 - (i // 4) * 0.46, SHORT[s_], va="center", fontsize=4.6,
                color=st.INK)
    bu = (ROWS[0][2] - 0.12) * ASP
    F.panel_b1(sh, C, box, 3.36, y + 0.08, bu, ROWS[0][2] - 0.12)
    sh.panel("b", 3.24, t)
    kb = sh.ax(3.40 + bu, y + 0.18, Rr - 3.46 - bu, ROWS[0][2] - 0.30); blank(kb)
    kb.set_xlim(0, 1); kb.set_ylim(0, 1)
    for i, (c_, t_) in enumerate(((RET, "retained"), (REJ, "rejected"), (BG, "no cell / no mass"))):
        kb.scatter([0.04], [0.90 - i * 0.14], s=11, c=c_, linewidths=0)
        kb.text(0.12, 0.90 - i * 0.14, t_, va="center", fontsize=st.FS_MIN, color=st.INK)

    # ---------------------------------------------------------------- the eight collections
    t, y = row(*ROWS[1][1:])
    bg_ = spread(8, bw)
    for i, tt in enumerate(TIMES):
        ax = sh.ax(L + i * (bw + bg_), y, bw, bw / ASP)
        m = (C.time == tt).to_numpy()
        umap(ax, C, box, C.state.map(SCOL).to_numpy(), s=0.20, bg=~m)
        ax.set_title(f"{TLAB[tt]}  {m.sum():,}", fontsize=st.FS_MIN, color=st.INK, pad=1.4)

    # ---------------------------------------------------------------- c
    t, y = row(*ROWS[2][1:])
    _p, _t = F.PLAB, F.TLAB
    F.PLAB = {kk: PSHORT[kk] for kk in PSHORT}
    F.TLAB = {"w00": "pre", "w02": "2", "w04": "4", "w08": "8", "w12": "12", "w16": "16",
              "w20R": "20R", "w22R": "22R"}
    Rt = V.panel_c_rect(sh, C, box, L + 0.18, y + ch + 0.22, cs, ch, spread(7, cs, SPAN - 0.18))
    F.PLAB, F.TLAB = _p, _t
    Rt.to_csv(sd / "c_rejected_per_pair_side.tsv", sep="\t", index=False)
    sh.panel("c", 0.02, t)

    # ---------------------------------------------------------------- d
    t, y = row(*ROWS[3][1:])
    F.panel_bars(sh, C, flows, S, L + 0.18, y + 0.64, SPAN - 0.18, 0.78 * k)
    V.key_d(sh, L + 0.18, y + 0.02, SPAN - 0.18, 0.40)
    S.to_csv(sd / "d_side_composition.tsv", sep="\t", index=False)
    sh.panel("d", 0.02, t)

    # ================================================================ II. state-specific correspondence
    cur[0] -= SEC - 0.10
    section(sh, cur[0] + 0.06, "II   state-specific correspondence")
    cur[0] -= 0.06

    # ---------------------------------------------------------------- e, f
    t, y = row(*ROWS[4][1:])
    ey = y + 0.50
    im_e, Te, Tn = V.panel_e(sh, C, 1.42, ey, ecw, eh)
    Te.to_csv(sd / "e_rejection_state_by_side.tsv", sep="\t")
    Tn.to_csv(sd / "e_cells_state_by_side.tsv", sep="\t")
    sh.panel("e", 0.02, t)
    cax = sh.ax(1.42 + 14 * ecw + 0.09, ey + 0.08, 0.040, len(STATES) * eh - 0.16)
    cb = plt.colorbar(im_e, cax=cax); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=st.FS_MIN, length=1.5, color=st.RULE, labelcolor=st.INK)
    cb.set_label("rejected", fontsize=st.FS_MIN, labelpad=12, color=st.INK)
    fx = 1.42 + 14 * ecw + 0.58
    Tf = V.panel_f(sh, C, flows, fx, ey, (Rr - fx - 1.26) / len(PAIRS), eh)
    Tf.to_csv(sd / "f_mass_four_components.tsv", sep="\t", index=False)
    sh.panel("f", fx - 0.14, t)
    kf = sh.ax(Rr - 1.22, ey + 0.04, 1.22, len(STATES) * eh); blank(kf)
    kf.set_xlim(0, 1); kf.set_ylim(0, 1)
    for i, (c_, t_) in enumerate(((SCOL["AR-low PRAD"], "ret \u2192 ret, same state"),
                                  ("#B9C7CF", "ret \u2192 ret, other states"),
                                  (tint(REJ, 0.45), "partner rejected"), (BG, "never transported"))):
        kf.add_patch(Rectangle((0.0, 0.74 - i * 0.18), 0.09, 0.11, facecolor=c_, lw=0))
        kf.text(0.13, 0.795 - i * 0.18, t_, va="center", fontsize=st.FS_MIN, color=st.INK)
    kf.text(0.0, 0.03, "each bar is that state's own nominal mass", fontsize=4.6, color=st.INK)

    # ---------------------------------------------------------------- g
    t, y = row(*ROWS[5][1:])
    gw = len(STATES) * gc
    im_g = V.panel_g(sh, fits, flows, L + 0.14, y, gc, spread(7, gw, SPAN - 0.14 - 0.60))
    sh.panel("g", 0.02, t)
    ca = sh.ax(Rr - 0.48, y + 0.05, 0.036, gw - 0.10)
    cbg = plt.colorbar(im_g, cax=ca); cbg.outline.set_visible(False)
    cbg.ax.tick_params(labelsize=st.FS_MIN, length=1.5, color=st.RULE, labelcolor=st.INK)
    cbg.set_label("share of row", fontsize=st.FS_MIN, labelpad=10, color=st.INK)

    # ---------------------------------------------------------------- h: the global Feature UMAPs
    t, y = row(*ROWS[6][1:])
    Sc, nit = F.panel_e(sh, C, box, L, y, hs, 0.055, ncol=9)
    Sc.to_csv(sd / "h_global_marker_scales.tsv", sep="\t", index=False)
    sh.panel("h", 0.02, t)

    # ---------------------------------------------------------------- i, j
    # ================================================================ III. the focal population
    cur[0] -= SEC - 0.10
    section(sh, cur[0] + 0.06, "III   the 12 wk AR-low PRAD population")
    cur[0] -= 0.06

    t, y = row(*ROWS[7][1:])
    V.panel_h(sh, C, g, zb, L, y, fw, fh, 0.12)
    sh.panel("i", 0.02, t)
    cx0 = L + 3 * fw + 2 * 0.12 + 0.30
    cnt = G.panel_cross(sh, g, cx0, y + 0.04, Rr - cx0, fh - 0.08, cols=2)
    pd.DataFrame({"cells": cnt}).to_csv(sd / "i_two_gates_crossed.tsv", sep="\t")

    # ---------------------------------------------------------------- j: where the focal mass comes and goes
    t, y = row(*ROWS[8][1:])
    jx = L + 1.18
    jw = (Rr - jx - 0.22) / 2
    Ti = V.panel_i(sh, jx, y + 0.28, jw, jh)
    for ax_ in sh.fig.axes[-2:]:
        ax_.set_xlabel("")
    sh.text(jx + jw + 0.11, y + 0.08, "retained \u2192 retained mass", ha="center",
            fontsize=st.FS_MIN, color=st.INK)
    Ti.to_csv(sd / "j_focal_transport.tsv", sep="\t")
    sh.panel("j", 0.02, t)

    # ---------------------------------------------------------------- k: rejection x expression
    t, y = row(*ROWS[9][1:])
    gy = y + 0.26
    im_fd, frac = field_panel(sh, inzoom, g, zb, L + 0.02, gy + (2 * chp + 0.26 - ffh), ffw, ffh)
    sh.panel("k", 0.02, t)
    ckf = sh.ax(L + 0.10, gy + 0.06, ffw - 0.18, 0.045)
    cbf = plt.colorbar(im_fd, cax=ckf, orientation="horizontal"); cbf.outline.set_visible(False)
    cbf.set_ticks([0, 0.5, 1.0])
    cbf.ax.tick_params(labelsize=st.FS_MIN, length=1.5, color=st.RULE, labelcolor=st.INK, pad=1)
    cbf.set_label("local rejected fraction of the same cells", fontsize=st.FS_MIN, labelpad=1,
                  color=st.INK)
    pd.DataFrame(frac).to_csv(sd / "k_local_rejected_fraction.tsv", sep="\t")

    items = [("expr__" + gn, gn) for gn in INT_GENES + INT_GENES2] + INT_PROGS
    paired_grid(sh, inzoom, g, zb, items, gx0, gy, cwp, chp, 0.07, rowgap=0.26)

    # ---------------------------------------------------------------- l: the programme scores
    t, y = row(*ROWS[10][1:])
    Tl = V.panel_l(sh, g, L + 0.46, y + 0.22, Rr - L - 0.46, ROWS[10][2] - 0.30)
    Tl.to_csv(sd / "l_programmes.tsv", sep="\t")
    sh.panel("l", 0.02, t)

    # ---------------------------------------------------------------- m: the global GSEA heatmap
    t, y = row(*ROWS[11][1:])
    im_m, Mm, Fm, Gm = F.panel_f(sh, gsea, 1.28, y + 0.70, gcw, grh, nsets=nset)
    Mm.to_csv(sd / "m_gsea_nes.tsv", sep="\t"); Fm.to_csv(sd / "m_gsea_fdr.tsv", sep="\t")
    sh.panel("m", 0.02, t)
    cm = sh.ax(1.28 + 42 * gcw + 0.14, y + 0.76, 0.040, nset * grh - 0.18)
    cbm = plt.colorbar(im_m, cax=cm); cbm.outline.set_visible(False)
    cbm.ax.tick_params(labelsize=st.FS_MIN, length=1.5, color=st.RULE, labelcolor=st.INK)
    cbm.set_label("NES", fontsize=st.FS_MIN, labelpad=11, color=st.INK)
    sh.text(1.28, y + 0.06, "dot: FDR < 0.05   \u00b7   grey: that cluster has no cells on that side, so "
                            "the comparison does not exist   \u00b7   dark / light strip: source / target",
            fontsize=4.6, color=st.INK, va="center")

    assert cur[0] > -0.01, f"sheet overflows: {cur[0]:.3f} in"
    print(f"  {cur[0]:.3f} in left at the foot")
    sh.save(out, "Figure_ltl331_v5_integrated", dpi=400)
    json.dump({"version": a.version, "cells": int(len(C)), "scale": a.scale,
               "page_in": [7.09, round(H, 3)], "page_mm": [180, round(H * 25.4)],
               "zoom_box": [float(v) for v in zb],
               "integrated_design": "C (aligned retained / rejected), chosen in D1 over A (outline) and "
                                    "B (contour); B is kept once, as the local rejected fraction field",
               "focal": {"time": FOCAL_TIME, "state": FOCAL_STATE, "cells": int(len(g)),
                         "fwd_rejected": int((~g.fwd_retained).sum()),
                         "categories": {kk: int(v) for kk, v in cnt.items()}},
               "gsea_matrix": list(Mm.index), "gsea_columns": list(Mm.columns),
               "volcano": "dropped from the figure at the user's instruction; DE stays in source data"},
              open(out / "figure_provenance.json", "w"), indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()

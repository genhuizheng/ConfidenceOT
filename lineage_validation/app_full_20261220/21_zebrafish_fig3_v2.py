"""Figure 3, second design (user 2026-12-28): ConfidenceOT on zebrafish heart regeneration, untreated arm, with
fibroblast remodelling as the story. Same inputs as 20_zebrafish_figure.py (section 6 rerun outputs only; no OT refit,
no gate / preprocessing / cell change; one fixed joint UMAP).

Main figure
  a   design: time points, cells, hearts (rejection, mass and calibration go to the supplementary table)
  b1  joint UMAP, author cell types (large)
  b2  retained / rejected per pair (rows) and side (columns)
  b3  alluvial over fibroblast cells: per time point two stacked bars (as target of the previous pair, as source of
      the next), solid retained / hatched rejected; bands = retained->retained coupling mass between fibroblast states
  c   fibroblast rows of the transition matrix, with both denominators shown: % of the state's cells retained and the
      state's share of the pair's retained->retained mass; cells = share of the state's own retained->retained mass
  d1  rejected fraction per fibroblast state x pair x side (the asymmetry)
  d2  col12a1a fibroblasts at 7 dpi on the fixed UMAP: as target of 3->7 and as source of 7->30
  d3  marker expression on the same zoom (rule: exported markers with heart-level FDR < 0.05, two per direction)
  d4  heart-level pseudobulk volcano, 7 dpi col12a1a as source of 7->30 (5 hearts)
  d5  heart-level hallmark GSEA, the 7 dpi col12a1a contrasts (both sides)
  d6  program scores per heart (the 5 hearts of d4), retained vs rejected
Supplementary (S3, --supp): rejection / mass / calibration table, full transition matrices (row share and raw mass),
full GSEA with the evidence levels separated, Myelin cells.

Usage: python 21_zebrafish_fig3_v2.py --version V1 [--supp]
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
from matplotlib.patches import Rectangle, FancyArrowPatch  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("zf20", HERE / "20_zebrafish_figure.py")
Z = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Z)
st = Z.st
RES, AN, OT = Z.RES, Z.AN, Z.OT
PAIRS, TIMES, TLAB, PLAB = Z.PAIRS, Z.TIMES, Z.TLAB, Z.PLAB
RET, REJC, BG, COL, SHORT, GROUPS = Z.RET, Z.REJC, Z.BG, Z.COL, Z.SHORT, Z.GROUPS
FIB7 = Z.FIB_GROUPS[:7]                     # the seven named fibroblast states
FIB8 = Z.FIB_GROUPS                         # + other fibroblasts
FOCUS = "Fibroblasts (col12a1a)"
CON_SRC = ("7-30", "source", FOCUS)         # the replicate-supported focal contrast
CON_TGT = ("3-7", "target", FOCUS)
REJ_CMAP = LinearSegmentedColormap.from_list("rej", ["#FFFFFF", "#F6C1DC", REJC, "#8E1450"])
SIDES = [(k, side) for k, _, _, _ in PAIRS for side in ("source", "target")]


def tint(c, f=0.35):
    r, g, b = (int(c[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return (1 - f + f * r, 1 - f + f * g, 1 - f + f * b)


def tside(k, side):
    p = [x for x in PAIRS if x[0] == k][0]
    return p[2] if side == "source" else p[3]


# ---------------------------------------------------------------------------------------------------------- loading
def load():
    hdr = pd.read_csv(AN / "cells.tsv.gz", sep="\t", nrows=0).columns
    keep = [c for c in hdr if not c.startswith(("expr__", "score__HALLMARK"))]
    keep += [c for c in hdr if c.startswith("expr__")]
    keep += [c for c in hdr if c.startswith("score__HALLMARK")]
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", usecols=keep, low_memory=False)
    C["group"] = C.Cell_type.map(Z.group_of)
    flows = {k: pd.read_csv(OT / u / "flows_Cell_type.tsv", sep="\t") for k, u, _, _ in PAIRS}
    summ = pd.read_csv(RES / "summary_all_units.tsv", sep="\t").set_index("unit")
    fits = {k: json.load(open(OT / u / "fit.json")) for k, u, _, _ in PAIRS}
    gsea = pd.read_csv(AN / "gsea_hallmark.tsv.gz", sep="\t")
    pb = pd.read_csv(AN / "deg_pseudobulk.tsv.gz", sep="\t")
    deg_i = pd.read_csv(AN / "deg_index.tsv", sep="\t")
    return C, flows, summ, fits, gsea, pb, deg_i


def ttl(ax, s, **kw):
    ax.set_title(s, fontsize=st.FS_TITLE, color=st.INK, pad=2.5, loc="left", **kw)


# ------------------------------------------------------------------------------------------------------------ a
def panel_a(sh, C, x, y, w, h):
    ax = sh.ax(x, y, w, h); ax.set_xlim(0, w); ax.set_ylim(0, h); ax.axis("off")
    n = C.groupby("time").size(); hearts = C.groupby("time").replicate.nunique()
    ax.text(0.10, h - 0.06, "zebrafish ventricle,\ncryoinjury (untreated)", va="top", fontsize=st.FS_SUB,
            color=st.INK, linespacing=1.25)
    bw, bh, gap = w - 0.08, 0.38, 0.16
    y0 = h - 0.40
    for i, t in enumerate(TIMES):
        yt = y0 - i * (bh + gap)
        ax.add_patch(Rectangle((0.02, yt - bh), bw, bh, fc="white", ec=st.INK, lw=0.6))
        lab = "Ctrl, uninjured" if t == "Ctrl" else f"{TLAB[t]}"
        ax.text(0.02 + bw / 2, yt - 0.12, lab, ha="center", va="center", fontsize=st.FS_TITLE, color=st.INK)
        ax.text(0.02 + bw / 2, yt - 0.29, f"{n[t]:,} cells, {hearts[t]} hearts", ha="center", va="center",
                fontsize=st.FS_SUB, color=st.INK)
        if i < 3:
            ax.add_patch(FancyArrowPatch((0.02 + bw / 2, yt - bh - 0.01), (0.02 + bw / 2, yt - bh - gap + 0.01),
                                         arrowstyle="-|>", mutation_scale=5, lw=0.6, color=st.INK))
            ax.text(0.02 + bw / 2 + 0.06, yt - bh - gap / 2, PLAB[PAIRS[i][0]], va="center", fontsize=st.FS_MIN,
                    color=st.INK)


# ----------------------------------------------------------------------------------------------------------- b2
def panel_b2(sh, C, x, y, s, gx, gy):
    """rows = pairs, columns = source / target."""
    for r, (k, u, src, tgt) in enumerate(PAIRS):
        for j, side in enumerate(("source", "target")):
            t = src if side == "source" else tgt
            ax = sh.ax(x + j * (s + gx), y + (2 - r) * (s + gy), s, s); Z.umap_ax(ax)
            Z.bg(ax, C, s=0.06)
            D = C[C.time == t]
            ret = D[f"retained__{k}__{side}"].astype(bool).values
            Z.scatter(ax, D.umap1.values[ret], D.umap2.values[ret], RET, s=0.10, z=1)
            Z.scatter(ax, D.umap1.values[~ret], D.umap2.values[~ret], REJC, s=0.10, z=2)
            ax.text(0.0, 0.0, f"{TLAB[t]}: {(~ret).mean():.0%} rej.", transform=ax.transAxes, fontsize=st.FS_MIN,
                    color=st.INK, va="bottom")
            if r == 0:
                ax.set_title(side, fontsize=st.FS_SUB, color=st.INK, pad=1.5)
            if j == 0:
                ax.text(-0.05, 0.5, PLAB[k], transform=ax.transAxes, rotation=90, ha="right", va="center",
                        fontsize=st.FS_SUB, color=st.INK)


# ----------------------------------------------------------------------------------------------------------- b3
def agg_flow(F):
    """Retained->retained coupling mass aggregated by (source author type, target display group)."""
    A = F[F.support == "active"].copy()
    A["tg"] = A.target_group.map(Z.group_of)
    return A


def panel_b3(sh, C, flows, Rtab, x, y, w, h):
    """Alluvial over fibroblast cells (pattern of realdata_benchmark/v3_grid/figures/pdx_figures.py flow()).
    Each time point: left bar = its fibroblasts as target of the previous pair, right bar = the same cells as source of
    the next pair. Segment = the state's share of the time point's fibroblast cells, solid retained, hatched rejected.
    Bands = retained->retained coupling mass between fibroblast states. Source end: the source state's retained share
    x (mass to that fibroblast state / ALL retained->retained mass leaving the source state, every target group
    counted); target end: likewise with ALL mass received by the target state. The unbanded part of a retained segment
    is mass exchanged with non-fibroblast groups (c)."""
    from matplotlib.patches import Polygon
    ax = sh.ax(x, y, w, h)
    bw, gap = 0.075, 0.045
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45

    def bar(x0, k, side):
        g = Rtab[(Rtab.pair == k) & (Rtab.side == side)].set_index("state").reindex(FIB8).fillna(0)
        n = g.cells.sum()
        share, ret = (g.cells / n).to_numpy(), ((g.cells - g.rejected) / n).to_numpy()
        y0 = np.concatenate([[0], np.cumsum(share)])[:-1]
        for i, st_ in enumerate(FIB8):
            if share[i] <= 0:
                continue
            ax.add_patch(Rectangle((x0, y0[i]), bw, ret[i], facecolor=COL[st_], lw=0))
            ax.add_patch(Rectangle((x0, y0[i] + ret[i]), bw, share[i] - ret[i], facecolor=tint(COL[st_]),
                                   edgecolor=COL[st_], hatch="//////", lw=0))
        ax.text(x0 + (bw if side == "target" else 0), -0.015, f"{100 * (1 - ret.sum()):.0f}%",
                ha="right" if side == "target" else "left", va="bottom", fontsize=st.FS_MIN, color=st.INK)
        return y0, ret

    for k_i, (k, u, src, tgt) in enumerate(PAIRS):
        xs_, xt_ = k_i + gap / 2, k_i + 1 - gap / 2 - bw
        ys, rs = bar(xs_, k, "source")
        yt, rt = bar(xt_, k, "target")
        A = agg_flow(flows[k]); A["sg"] = A.source_group.map(Z.group_of)
        Mall = A.pivot_table(index="sg", columns="tg", values="mass", aggfunc="sum").reindex(
            index=GROUPS, columns=GROUPS).fillna(0)
        rowtot, coltot = Mall.sum(1).reindex(FIB8).to_numpy(), Mall.sum(0).reindex(FIB8).to_numpy()
        M = Mall.reindex(index=FIB8, columns=FIB8).to_numpy()
        with np.errstate(invalid="ignore", divide="ignore"):
            Rn = np.nan_to_num(M / rowtot[:, None]); Cn = np.nan_to_num(M / coltot[None, :])
        o_s, o_t = ys.copy(), yt.copy()
        xl, xr = xs_ + bw, xt_
        xx = np.linspace(xl, xr, 40); ww = (1 - np.cos(np.pi * (xx - xl) / (xr - xl))) / 2
        for i, st_ in enumerate(FIB8):
            for j in range(len(FIB8)):
                ha, hb = rs[i] * Rn[i, j], rt[j] * Cn[i, j]
                if ha <= 0 and hb <= 0:
                    continue
                top = o_s[i] + (o_t[j] - o_s[i]) * ww
                bot = o_s[i] + ha + (o_t[j] + hb - o_s[i] - ha) * ww
                o_s[i] += ha; o_t[j] += hb
                ax.add_patch(Polygon(np.c_[np.r_[xx, xx[::-1]], np.r_[top, bot[::-1]]], closed=True,
                                     facecolor=COL[st_], alpha=0.40, lw=0))
    plt.rcParams["hatch.linewidth"] = hl
    ax.set_xlim(-0.05, len(PAIRS) + 0.05); ax.set_ylim(1.0, -0.08)
    ax.set_xticks(range(len(TIMES))); ax.set_xticklabels([TLAB[t] for t in TIMES], fontsize=st.FS_TICK)
    ax.set_yticks([0, 0.5, 1]); ax.set_ylabel("share of the time point's\nfibroblasts", fontsize=st.FS_AXLAB)
    ax.spines["left"].set_bounds(0, 1)
    st.tidy(ax)


# ------------------------------------------------------------------------------------------------------------ c
def panel_c(sh, C, flows, x, y, cw, rh, g):
    cols = GROUPS
    out = []
    xx = x
    for i, (k, u, src, tgt) in enumerate(PAIRS):
        A = agg_flow(flows[k]); tot = A.mass.sum()
        A["sg"] = A.source_group.map(Z.group_of)
        M = A.pivot_table(index="sg", columns="tg", values="mass", aggfunc="sum").reindex(index=FIB7,
                                                                                         columns=cols).fillna(0)
        rowm = M.sum(1)
        S = M.div(rowm.replace(0, np.nan), axis=0)
        Cs = C[C.time == src]
        retf = Cs.groupby("group")[f"retained__{k}__source"].mean().reindex(FIB7)
        ncell = Cs.groupby("group").size().reindex(FIB7).fillna(0).astype(int)
        # two denominator columns as text, then the heatmap
        tx = sh.ax(xx, y, 0.50, rh * len(FIB7)); tx.axis("off"); tx.set_xlim(0, 0.5); tx.set_ylim(len(FIB7) - 0.5, -0.5)
        tx.text(0.12, -0.9, "cells\nret.", ha="center", va="bottom", fontsize=st.FS_MIN, color=st.INK, linespacing=1.1)
        tx.text(0.38, -0.9, "% pair\nmass", ha="center", va="bottom", fontsize=st.FS_MIN, color=st.INK, linespacing=1.1)
        for j, gname in enumerate(FIB7):
            tx.text(0.12, j, "\u2013" if ncell[gname] == 0 else f"{retf[gname]:.0%}", ha="center", va="center",
                    fontsize=st.FS_MIN, color=st.INK)
            tx.text(0.38, j, f"{100 * rowm[gname] / tot:.1f}", ha="center", va="center", fontsize=st.FS_MIN, color=st.INK)
        ax = sh.ax(xx + 0.52, y, cw * len(cols), rh * len(FIB7))
        im = ax.imshow(S.values, cmap=Z.CMAP, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
        ax.set_xticks(range(len(cols))); ax.set_xticklabels([SHORT[c] for c in cols], rotation=90, fontsize=st.FS_MIN)
        ax.set_yticks(range(len(FIB7))); ax.set_yticklabels([])
        ax.tick_params(length=0, pad=1)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(PLAB[k], fontsize=st.FS_SUB, color=st.INK, pad=2)
        if i == 0:
            for j, gname in enumerate(FIB7):
                tx.text(-0.04, j, SHORT[gname], ha="right", va="center", fontsize=st.FS_MIN, color=st.INK,
                        **Z.ital(gname))
        out.append(S.assign(pair=k, cells_retained=retf.values, mass_share_of_pair=(rowm / tot).values))
        xx += 0.52 + cw * len(cols) + g
    return im, pd.concat(out)


# ----------------------------------------------------------------------------------------------------------- d1
def rejected_table(C):
    rows = []
    for k, side in SIDES:
        t = tside(k, side)
        D = C[(C.time == t) & C.group.isin(FIB8)]
        for gname, d in D.groupby("group"):
            ret = d[f"retained__{k}__{side}"].astype(bool)
            rows.append(dict(pair=k, side=side, time=t, state=gname, cells=len(d), rejected=int((~ret).sum())))
    R = pd.DataFrame(rows); R["frac"] = R.rejected / R.cells
    return R


def panel_d1(sh, R, x, y, cw, rh):
    ax = sh.ax(x, y, cw * 6, rh * len(FIB8))
    M = R.pivot_table(index="state", columns=["pair", "side"], values="frac").reindex(index=FIB8, columns=SIDES)
    N = R.pivot_table(index="state", columns=["pair", "side"], values="cells").reindex(index=FIB8, columns=SIDES)
    ax.imshow(M.values, cmap=REJ_CMAP, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    for i in range(len(FIB8)):
        for j in range(6):
            v, n = M.values[i, j], N.values[i, j]
            if np.isnan(v):
                continue
            if n < 10:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, hatch="////", ec=st.NEUTRAL, lw=0))
            ax.text(j, i, f"{v * 100:.0f}", ha="center", va="center", fontsize=st.FS_MIN,
                    color="white" if v > 0.55 else st.INK)
    ax.set_yticks(range(len(FIB8))); ax.set_yticklabels([SHORT[g] for g in FIB8], fontsize=st.FS_MIN)
    for tl, gname in zip(ax.get_yticklabels(), FIB8):
        if "(" in gname and gname.split("(")[1].rstrip(")") in ("col11a1a", "col12a1a", "nppc", "cxcl12a", "cfd"):
            tl.set_fontstyle("italic")
    ax.set_xticks(range(6)); ax.set_xticklabels([f"{'src' if s == 'source' else 'tgt'}\n{TLAB[tside(k, s)]}"
                                                 for k, s in SIDES], fontsize=st.FS_MIN)
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=1)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for j in (1.5, 3.5):
        ax.axvline(j, color="white", lw=1.5)
    for j, (k, _, _, _) in enumerate(PAIRS):
        ax.text(2 * j + 0.5, -1.55, PLAB[k], ha="center", va="bottom", fontsize=st.FS_MIN, color=st.INK)
    return ax


# ----------------------------------------------------------------------------------------------------------- d2/d3
def panel_d2(sh, C, box, x, y, s, g):
    D = C[(C.time == "7dpi") & (C.Cell_type == FOCUS)]
    for j, (k, side) in enumerate((("3-7", "target"), ("7-30", "source"))):
        ax = sh.ax(x + j * (s + g), y, s, s); Z.umap_ax(ax)
        Z.bg(ax, C, s=0.6)
        ret = D[f"retained__{k}__{side}"].astype(bool).values
        Z.scatter(ax, D.umap1.values[ret], D.umap2.values[ret], RET, s=1.0, z=2)
        Z.scatter(ax, D.umap1.values[~ret], D.umap2.values[~ret], REJC, s=1.0, z=3)
        Z.crop(ax, box)
        for sp in ax.spines.values():
            sp.set_visible(True); sp.set_linewidth(0.3); sp.set_color(st.NEUTRAL)
        ax.set_title(f"{'target of' if side == 'target' else 'source of'} {PLAB[k]}\n"
                     f"{int(ret.sum()):,} retained, {int((~ret).sum()):,} rejected", fontsize=st.FS_SUB,
                     color=st.INK, pad=1.5, linespacing=1.2)


def marker_genes(pb, C):
    p = pb[(pb.pair == CON_SRC[0]) & (pb.side == CON_SRC[1]) & (pb.value == FOCUS) & (pb.label == "Cell_type")]
    have = {c[6:] for c in C.columns if c.startswith("expr__")}
    p = p[p.gene.isin(have) & (p.gene != "col12a1a") & (p.p_bh < 0.05)].sort_values("p_bh")
    up = list(p[p.log2fc > 0].gene[:2]); dn = list(p[p.log2fc < 0].gene[:2])
    return up, dn, p


def panel_d3(sh, C, box, genes, x, y, s, g):
    for i, gname in enumerate(genes):
        ax = sh.ax(x + (i % 2) * (s + g), y + (1 - i // 2) * (s + 0.13), s, s); Z.umap_ax(ax)
        v = C[f"expr__{gname}"].values
        inside = ((C.umap1 >= box[0]) & (C.umap1 <= box[1]) & (C.umap2 >= box[2]) & (C.umap2 <= box[3])).values
        o = np.argsort(v)
        vmax = np.quantile(v[inside & (v > 0)], 0.99)
        ax.scatter(C.umap1.values[o], C.umap2.values[o], c=v[o], s=0.6, lw=0, cmap=Z.CMAP, rasterized=True,
                   vmin=0, vmax=vmax)
        Z.crop(ax, box)
        for sp in ax.spines.values():
            sp.set_visible(True); sp.set_linewidth(0.3); sp.set_color(st.NEUTRAL)
        ax.set_title(gname, fontsize=st.FS_SUB, color=st.INK, pad=1.5, fontstyle="italic")


# ----------------------------------------------------------------------------------------------------------- d4
def panel_d4(sh, pb, mk, x, y, w, h):
    pair, side, val = CON_SRC
    d = pb[(pb.pair == pair) & (pb.side == side) & (pb.value == val) & (pb.label == "Cell_type")]
    d = d.dropna(subset=["p_bh", "log2fc"])
    ax = sh.ax(x, y, w, h); st.tidy(ax)
    yv = -np.log10(d.p_bh.clip(lower=1e-300))
    sig = d.p_bh < 0.05
    up = sig & (d.log2fc > 0); dn = sig & (d.log2fc < 0)
    ax.scatter(d.log2fc[~sig], yv[~sig], s=1.2, c=st.NEUTRAL, lw=0, rasterized=True, label="FDR \u2265 0.05")
    ax.scatter(d.log2fc[up], yv[up], s=1.8, c=REJC, lw=0, rasterized=True, label=f"higher in rejected ({int(up.sum())})")
    ax.scatter(d.log2fc[dn], yv[dn], s=1.8, c=RET, lw=0, rasterized=True, label=f"higher in retained ({int(dn.sum())})")
    ax.axhline(-np.log10(0.05), **st.REF_KW)
    lab = list(d[up].nsmallest(3, "p_bh").gene) + list(d[dn].nsmallest(3, "p_bh").gene) + list(mk)
    ymax = float(yv.max())
    placed = {}
    for gname in dict.fromkeys(lab):
        r = d[d.gene == gname].iloc[0]
        yy = -np.log10(max(r.p_bh, 1e-300)); sgn = 1 if r.log2fc > 0 else -1
        ty = yy
        for py in placed.get(sgn, []):
            if abs(ty - py) < 0.07 * ymax:
                ty = py - 0.07 * ymax
        placed.setdefault(sgn, []).append(ty)
        ax.annotate(gname, (r.log2fc, yy), xytext=(r.log2fc + sgn * 0.45, ty), fontsize=st.FS_MIN, color=st.INK,
                    fontstyle="italic", va="center", ha="left" if sgn > 0 else "right",
                    arrowprops=dict(arrowstyle="-", lw=0.3, color=st.INK, shrinkA=0.5, shrinkB=0.5,
                                    relpos=(0, 0.5) if sgn > 0 else (1, 0.5)))
    lo, hi = ax.get_xlim(); ax.set_xlim(lo - 0.3 * (hi - lo), hi + 0.1 * (hi - lo))
    ax.set_xlabel("log2 fold change, rejected / retained", fontsize=st.FS_AXLAB, labelpad=1)
    ax.set_ylabel("\u2212log10 FDR", fontsize=st.FS_AXLAB, labelpad=1)
    ax.legend(loc="upper right", fontsize=st.FS_MIN, frameon=False, handletextpad=0.1, markerscale=2.5,
              borderaxespad=0.1, labelspacing=0.3)
    n = int(d.replicates_used.iloc[0])
    return n, int(up.sum()), int(dn.sum()), len(d)


# ----------------------------------------------------------------------------------------------------------- d5
def panel_d5(sh, gsea, x, y, cw, rh):
    def get(con):
        p, s, v = con
        return gsea[(gsea.pair == p) & (gsea.side == s) & (gsea.value == v) & (gsea.label == "Cell_type")
                    & (gsea.level == "replicates")].set_index("Term")
    a, b = get(CON_SRC), get(CON_TGT)
    terms = list(a[a.fdr < 0.05].sort_values("NES", ascending=False).index)
    ax = sh.ax(x, y, cw * 2, rh * len(terms))
    for j, g in enumerate((a, b)):
        for i, t in enumerate(terms):
            if t not in g.index:
                continue
            n, f = g.loc[t, "NES"], g.loc[t, "fdr"]
            c = REJC if n > 0 else RET
            ax.scatter(j, i, s=(abs(n) * 2.4) ** 1.7, c=c if f < 0.05 else "white", edgecolors=c, lw=0.5)
    ax.set_xlim(-0.6, 1.6); ax.set_ylim(len(terms) - 0.5, -0.5)
    ax.set_yticks(range(len(terms))); ax.set_yticklabels([Z.TERM_LAB(t) for t in terms], fontsize=st.FS_MIN)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["src\n7\u219230", "tgt\n3\u21927"],
                                              fontsize=st.FS_MIN)
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=1)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for j in (0, 1):
        ax.axvline(j, color=st.GUIDE, lw=0.3, zorder=0)
    reps = (int(a.replicates_used.iloc[0]) if "replicates_used" in a else None)
    return terms


# ----------------------------------------------------------------------------------------------------------- d6
def panel_d6(sh, C, pb, progs, x, y, w, h):
    pair, side, val = CON_SRC
    d = pb[(pb.pair == pair) & (pb.side == side) & (pb.value == val) & (pb.label == "Cell_type")]
    D = C[(C.time == tside(pair, side)) & (C.Cell_type == val)].copy()
    D["ret"] = D[f"retained__{pair}__{side}"].astype(bool)
    cnt = D.groupby(["replicate", "ret"]).size().unstack(fill_value=0)
    hearts = list(cnt[(cnt[True] >= 10) & (cnt[False] >= 10)].index)       # the hearts used by the pseudobulk
    ax = sh.ax(x, y, w, h); st.tidy(ax)
    rows = []
    for i, p in enumerate(progs):
        m = D[D.replicate.isin(hearts)].groupby(["replicate", "ret"])[f"score__{p}"].mean().unstack()
        z = (m - m.values.mean()) / m.values.std()                       # display only: centre per program
        for hrt in m.index:
            ax.plot([i * 2.2, i * 2.2 + 1], [z.loc[hrt, True], z.loc[hrt, False]], color=st.NEUTRAL, lw=0.5, zorder=1)
        ax.scatter([i * 2.2] * len(m), z[True], s=9, c=RET, lw=0, zorder=2)
        ax.scatter([i * 2.2 + 1] * len(m), z[False], s=9, c=REJC, lw=0, zorder=2)
        up = int((m[False] > m[True]).sum())
        ax.text(i * 2.2 + 0.5, 1.02, f"{up}/{len(m)}", transform=ax.get_xaxis_transform(), ha="center",
                va="bottom", fontsize=st.FS_MIN, color=st.INK)
        rows.append(m.assign(program=p).reset_index())
    ax.set_xticks([i * 2.2 + 0.5 for i in range(len(progs))])
    ax.set_xticklabels([Z.TERM_LAB(p).replace(" via NF-\u03baB", "") for p in progs], fontsize=st.FS_MIN)
    ax.set_ylabel("per-heart mean score\n(centred, scaled per program)", fontsize=st.FS_MIN, labelpad=1)
    ax.tick_params(axis="x", length=0, pad=2)
    return hearts, pd.concat(rows)


# ---------------------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    ap.add_argument("--supp", action="store_true")
    a = ap.parse_args()
    out = RES / "figures" / "zebrafish_v2" / a.version
    out.mkdir(parents=True, exist_ok=True)
    C, flows, summ, fits, gsea, pb, deg_i = load()
    assert len(C) == 140379
    st.apply()
    if a.supp:
        supp(C, flows, summ, fits, gsea, pb, deg_i, out)
        return
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)
    # ---- row 1: a, b1 (+legend), b2
    y1 = H - 2.75
    panel_a(sh, C, 0.05, y1 + 0.12, 1.20, 2.45)
    sh.panel("a", 0.02, H - 0.15)
    Z.panel_b1(sh, C, 1.42, y1 + 0.05, 2.62, 2.50, 4.06, y1 + 0.12)
    sh.panel("b", 1.32, H - 0.15)
    panel_b2(sh, C, 5.32, y1 + 0.05, 0.78, 0.05, 0.10)
    sh.text(5.10, H - 0.12, "b2", fontsize=st.FS_TITLE, color=st.INK)
    kb = sh.ax(5.36, y1 - 0.13, 1.75, 0.10); kb.axis("off"); kb.set_xlim(0, 1.75); kb.set_ylim(0, 1)
    for xx, c, t in ((0.0, RET, "retained"), (0.58, REJC, "rejected"), (1.16, BG, "other")):
        Z._dot(kb, xx + 0.03, 0.5, c, s=10); Z._txt(kb, xx + 0.08, 0.5, t)
    # ---- row 2: b3 + its key
    y2 = y1 - 1.60
    Rtab = rejected_table(C)
    panel_b3(sh, C, flows, Rtab, 0.62, y2 + 0.24, 3.85, 1.08)
    sh.text(0.20, y2 + 1.50, "b3  fibroblast states and their ConfidenceOT calls over time",
            fontsize=st.FS_TITLE, color=st.INK)
    kx = 4.55
    k3 = sh.ax(kx, y2 + 0.05, 2.6, 1.30); k3.axis("off"); k3.set_xlim(0, 2.6); k3.set_ylim(0, 1.30)
    k3.text(0, 1.26, "Each time point: left bar = its fibroblasts as\ntarget of the previous pair, right bar = the same\n"
            "cells as source of the next pair; number: % of\nthe bar's cells rejected. Segment: the state's\n"
            "share of the time point's fibroblasts. Band: retained\n\u2192retained coupling mass between two fibroblast\n"
            "states; each end is that mass as a share of all\nmass leaving / entering the state, times its\n"
            "retained share. Unbanded retained part: mass to\nor from other cell types (c). Colours as b1.",
            va="top", fontsize=st.FS_MIN, color=st.INK, linespacing=1.28)
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    for i, (lab, solid) in enumerate((("retained", True), ("rejected", False))):
        k3.add_patch(Rectangle((0.0 + i * 0.85, 0.02), 0.12, 0.10, facecolor="#6B7177" if solid else tint("#6B7177"),
                               edgecolor="#6B7177", hatch=None if solid else "//////", lw=0))
        k3.text(0.17 + i * 0.85, 0.07, lab, va="center", fontsize=st.FS_MIN, color=st.INK)
    plt.rcParams["hatch.linewidth"] = hl
    # ---- row 3: c
    y3 = y2 - 1.50
    im, S = panel_c(sh, C, flows, 0.75, y3 + 0.58, 0.068, 0.095, 0.10)
    S.to_csv(sd / "c_fibroblast_rows.tsv", sep="\t")
    cax = sh.ax(6.95, y3 + 0.58, 0.05, 0.66)
    cb = plt.colorbar(im, cax=cax); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=st.FS_MIN, length=1.5)
    cb.set_label("share of row", fontsize=st.FS_MIN, labelpad=1)
    sh.panel("c", 0.02, y3 + 1.55)
    sh.text(0.20, y3 + 1.50, "c  share of each fibroblast state's retained\u2192retained mass, by target group "
            "(rows sum to 1; denominators at left)", fontsize=st.FS_TITLE, color=st.INK)
    # ---- row 4: d1, d2, d3
    y4 = y3 - 1.72
    sh.panel("d", 0.02, y4 + 1.60)
    R = Rtab; R.to_csv(sd / "d1_rejected_fibroblast_states.tsv", sep="\t", index=False)
    panel_d1(sh, R, 0.75, y4 + 0.15, 0.27, 0.14)
    sh.text(0.20, y4 + 1.57, "d1  % rejected per fibroblast state", fontsize=st.FS_TITLE, color=st.INK)
    hk = sh.ax(0.75, y4 - 0.08, 1.7, 0.10); hk.axis("off"); hk.set_xlim(0, 1.7); hk.set_ylim(0, 1)
    hk.add_patch(Rectangle((0.0, 0.1), 0.12, 0.8, fill=False, hatch="////", ec=st.NEUTRAL, lw=0))
    Z._txt(hk, 0.17, 0.5, "fewer than 10 cells")
    box = Z.bbox_of(C, (C.time == "7dpi") & (C.Cell_type == FOCUS), pad=0.5, q=(0.02, 0.98))
    panel_d2(sh, C, box, 2.62, y4 + 0.08, 1.15, 0.08)
    sh.text(2.55, y4 + 1.57, "d2  col12a1a fibroblasts, 7 dpi", fontsize=st.FS_TITLE, color=st.INK)
    up, dn, mkt = marker_genes(pb, C)
    genes = up + dn
    panel_d3(sh, C, box, genes, 5.25, y4 + 0.10, 0.62, 0.05)
    sh.text(5.18, y4 + 1.57, "d3  markers (same zoom)", fontsize=st.FS_TITLE, color=st.INK)
    # ---- row 5: d4, d5, d6
    y5 = 0.30
    n, nu, nd, ng = panel_d4(sh, pb, genes, 0.42, y5 + 0.12, 1.95, 1.25)
    sh.text(0.20, y5 + 1.56, f"d4  rejected vs retained, source of 7\u219230 dpi ({n} hearts)",
            fontsize=st.FS_TITLE, color=st.INK)
    terms = panel_d5(sh, gsea, 3.95, y5 + 0.0, 0.30, 0.085)
    sh.text(2.80, y5 + 1.56, "d5  hallmark GSEA (hearts)", fontsize=st.FS_TITLE, color=st.INK)
    a_ = gsea[(gsea.pair == CON_SRC[0]) & (gsea.side == CON_SRC[1]) & (gsea.value == FOCUS) &
              (gsea.level == "replicates")].set_index("Term")
    pos = list(a_[a_.fdr < 0.05].sort_values("NES", ascending=False).index[:2])
    neg = list(a_[a_.fdr < 0.05].sort_values("NES").index[:2])
    hearts, PS = panel_d6(sh, C, pb, pos + neg, 5.00, y5 + 0.12, 2.10, 1.15)
    PS.to_csv(sd / "d6_per_heart_scores.tsv", sep="\t", index=False)
    sh.text(4.85, y5 + 1.56, f"d6  program scores, {len(hearts)} hearts (n/5: rejected > retained)",
            fontsize=st.FS_TITLE, color=st.INK)
    # keys of d5 / d6 (each encoding used once)
    kk = sh.ax(2.80, 0.02, 4.35, 0.14); kk.axis("off"); kk.set_xlim(0, 4.35); kk.set_ylim(0, 1)
    Z._txt(kk, 0.0, 0.5, "d5:")
    for i, v in enumerate((1.5, 2.0)):
        kk.scatter([0.30 + i * 0.25], [0.5], s=(v * 2.4) ** 1.7, c="white", edgecolors=st.INK, lw=0.5)
        Z._txt(kk, 0.37 + i * 0.25, 0.5, f"{v}")
    Z._txt(kk, 0.80, 0.5, "|NES|;")
    Z._dot(kk, 1.13, 0.5, REJC, s=12); Z._txt(kk, 1.18, 0.5, "higher in rejected")
    Z._dot(kk, 1.95, 0.5, RET, s=12); Z._txt(kk, 2.00, 0.5, "higher in retained;")
    Z._dot(kk, 2.80, 0.5, st.INK, s=12, open_=True); Z._txt(kk, 2.85, 0.5, "FDR \u2265 0.05")
    Z._txt(kk, 3.45, 0.5, "d6: one line per heart")
    pd.DataFrame({"gene": genes, "direction": ["higher in rejected"] * len(up) + ["higher in retained"] * len(dn)}).to_csv(
        sd / "d3_marker_genes.tsv", sep="\t", index=False)
    json.dump({"d4": {"hearts": n, "up": nu, "down": nd, "genes_with_fdr": ng}, "d5_terms": terms,
               "d6_programs": pos + neg, "d6_hearts": hearts, "d3_genes": genes}, open(sd / "numbers.json", "w"),
              indent=1)
    print(json.load(open(sd / "numbers.json")))
    sh.save(out, "Figure3_zebrafish", dpi=400)


def supp_table(summ, fits):
    rows = []
    for k, u, src, tgt in PAIRS:
        r, f = summ.loc[u], fits[k]; c = f["calibration"]
        rows.append({"pair": PLAB[k], "source cells": int(r.source_cells), "target cells": int(r.target_cells),
                     "source rejected": f"{r.source_rejected:.1%}", "target rejected": f"{r.target_rejected:.1%}",
                     "coupling mass, retained\u2192retained": f"{r.active_mass:.3f}",
                     "coupling mass, all": f"{f['total_mass']:.3f}",
                     "MNN gate open": str(bool(r.gate_open)), "anchors": f"{int(r.anchors):,}",
                     "rejection cost": f"{r.rejection_cost:.3f}",
                     "held-out acceptance, source": f"{c['validation_source_raw_acceptance']:.4f}",
                     "held-out acceptance, target": f"{c['validation_target_raw_acceptance']:.4f}",
                     "M4-E calibration clean": str(c["m4e_calibration_clean"]),
                     "M4-R validation clean": str(c["m4r_validation_clean"]),
                     "M4-E inference valid (held-out \u2265 0.99)": str(c["m4e_inference_valid"]),
                     "calibration valid (strict)": str(c["calibration_valid"]),
                     "converged (outer / inner)": f"{r.outer_converged} / {r.inner_converged}",
                     "solver": f["coordinates"]["algorithm"].split(" (")[0] + "; " + (
                         "blockwise" if "blockwise" in str(r.gates_from) else "dense")})
    return pd.DataFrame(rows).set_index("pair").T


def supp(C, flows, summ, fits, gsea, pb, deg_i, out):
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)
    # a: rejection, mass, calibration
    Tb = supp_table(summ, fits); Tb.to_csv(sd / "S3a_pair_rejection_mass_calibration.tsv", sep="\t")
    ax = sh.ax(0.10, H - 1.72, 7.0, 1.55); ax.axis("off"); ax.set_xlim(0, 7.0); ax.set_ylim(len(Tb) - 0.4, -1.6)
    for j, col in enumerate(Tb.columns):
        ax.text(3.2 + j * 1.25, -1.2, col, ha="center", va="center", fontsize=st.FS_SUB, color=st.INK)
    for i, (lab, row) in enumerate(Tb.iterrows()):
        ax.text(0.0, i, lab, ha="left", va="center", fontsize=st.FS_MIN, color=st.INK)
        for j, v in enumerate(row):
            flag = (("inference valid" in lab or "calibration valid" in lab or "validation clean" in lab) and v == "False")
            ax.text(3.2 + j * 1.25, i, v, ha="center", va="center", fontsize=st.FS_MIN, color=st.INK,
                    fontstyle="italic" if flag else "normal")
    sh.panel("a", 0.02, H - 0.12)
    sh.text(0.20, H - 0.15, "a  per pair: rejection, coupling mass and calibration (italic: check not passed)",
            fontsize=st.FS_TITLE, color=st.INK)
    # b: full transition matrices, row share and raw mass share of the pair
    yb = H - 4.55
    sh.panel("b", 0.02, yb + 2.70)
    sh.text(0.20, yb + 2.67, "b  retained\u2192retained coupling mass between display groups: top, share of the source "
            "row; bottom, share of the pair's total", fontsize=st.FS_TITLE, color=st.INK)
    raw_all = []
    for i, (k, u, src, tgt) in enumerate(PAIRS):
        A = agg_flow(flows[k]); A["sg"] = A.source_group.map(Z.group_of)
        M = A.pivot_table(index="sg", columns="tg", values="mass", aggfunc="sum").reindex(index=GROUPS,
                                                                                         columns=GROUPS).fillna(0)
        P = M / M.values.sum()
        Rw = M.div(M.sum(1).replace(0, np.nan), axis=0)
        raw_all.append(P.assign(pair=k))
        for r_, (Mat, vmax) in enumerate(((Rw, 1.0), (P, float(np.nanmax(P.values))))):
            ax = sh.ax(1.05 + i * 1.55, yb + 1.43 - r_ * 1.30, 1.15, 1.15)
            im = ax.imshow(Mat.values, cmap=Z.CMAP, vmin=0, vmax=vmax, aspect="auto", interpolation="nearest")
            ax.set_xticks(range(len(GROUPS))); ax.set_yticks(range(len(GROUPS)))
            ax.set_xticklabels([SHORT[g] for g in GROUPS] if r_ == 1 else [], rotation=90, fontsize=st.FS_MIN)
            ax.set_yticklabels([SHORT[g] for g in GROUPS] if i == 0 else [], fontsize=st.FS_MIN)
            ax.tick_params(length=0, pad=1)
            for sp in ax.spines.values():
                sp.set_visible(False)
            if r_ == 0:
                ax.set_title(PLAB[k], fontsize=st.FS_SUB, color=st.INK, pad=2)
            cax = sh.ax(1.05 + i * 1.55 + 1.18, yb + 1.43 - r_ * 1.30 + 0.25, 0.04, 0.65)
            cb = plt.colorbar(im, cax=cax); cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=st.FS_MIN, length=1.2)
    pd.concat(raw_all).to_csv(sd / "S3b_mass_share_of_pair.tsv", sep="\t")
    sh.text(5.85, yb + 2.0, "rows: source group\ncolumns: target group\n\ntop: rows sum to 1\n(white rows: no\n"
            "retained cells)\n\nbottom: all cells of\none matrix sum to 1", fontsize=st.FS_MIN, color=st.INK,
            va="top", linespacing=1.3)
    # c: full GSEA, the two evidence levels apart
    yc = 1.95
    con = Z.FIB_CONTRASTS + Z.MYE_CONTRASTS
    def rows_at(level):
        out_ = []
        for (p, s_, v) in con:
            g = gsea[(gsea.pair == p) & (gsea.side == s_) & (gsea.value == v) & (gsea.label == "Cell_type")
                     & (gsea.level == level)]
            if len(g):
                out_.append(((p, s_, v, level), g.set_index("Term")))
        return out_
    rh, rc = rows_at("replicates"), rows_at("cells")
    allterms = sorted(set(gsea.Term), key=lambda t: -np.nanmean([g.NES.get(t, np.nan) for _, g in rh]))
    sh.panel("c", 0.02, yc + 2.60)
    sh.text(0.20, yc + 2.57, "c  hallmark GSEA, all 50 sets: heart-level pseudobulk (top) and cell-level, exploratory "
            "(bottom); blank: < 15 genes ranked", fontsize=st.FS_TITLE, color=st.INK)
    Z.gsea_matrix(sh, rh, allterms, 1.95, yc + 1.10 - len(rh) * 0.075 + 0.55, 0.098, 0.075, "c")
    Z.gsea_matrix(sh, rc, allterms, 1.95, yc + 0.05 - 0.10, 0.098, 0.075, "c", show_terms=False)
    # d: Myelin cells, exploratory (pathway level only; one gene at FDR < 0.05 in the heart-level test)
    yd = 0.14
    sh.panel("d", 0.02, yd + 1.42)
    sh.text(0.20, yd + 1.39, "d  Myelin cells, exploratory (same layout as Fig. 3d; heart-level DEG: 1 gene at FDR < 0.05)",
            fontsize=st.FS_TITLE, color=st.INK)
    mye = C.Cell_type.eq("Myelin cells")
    box = Z.story_top(sh, C, mye, "Myelin cells", None, 0.12, yd + 0.16, "d", q=(0.10, 0.90))
    Z.markers_row(sh, C, box, Z.MYE_MARKERS, 3.70, yd + 0.36, 0.50, "d")
    vax = Z.volcano(sh, pb, Z.MYE_VOLCANO, 5.80, yd + 0.40, 1.30, 0.66, "d", info_y=0.62)
    vax.set_title("d5  7 dpi, target of 3\u21927 dpi", fontsize=st.FS_TITLE, color=st.INK, pad=2, loc="left")
    kb = sh.ax(0.12, 0.0, 7.0, 0.12); kb.axis("off"); kb.set_xlim(0, 7.0); kb.set_ylim(0, 1)
    for xx, c, t in ((0.0, RET, "retained"), (0.55, REJC, "rejected"), (1.10, BG, "other cells")):
        Z._dot(kb, xx + 0.03, 0.5, c, s=10); Z._txt(kb, xx + 0.08, 0.5, t)
    for i, f in enumerate(np.linspace(0, 1, 12)):
        kb.add_patch(Rectangle((2.05 + i * 0.03, 0.2), 0.03, 0.6, fc=Z.CMAP(f), lw=0))
    Z._txt(kb, 2.0, 0.5, "0", ha="right"); Z._txt(kb, 2.43, 0.5, "99th pct. (d4)")
    Z._txt(kb, 3.35, 0.5, "d5:"); Z._dot(kb, 3.58, 0.5, st.NEUTRAL, s=5); Z._txt(kb, 3.63, 0.5, "FDR \u2265 0.05")
    Z._dot(kb, 4.25, 0.5, RET, s=5); Z._txt(kb, 4.30, 0.5, "higher in retained")
    kb.plot([5.10, 5.28], [0.5, 0.5], **st.REF_KW); Z._txt(kb, 5.32, 0.5, "FDR 0.05")
    kc = sh.ax(1.95, yc - 0.21, 5.2, 0.12); kc.axis("off"); kc.set_xlim(0, 5.2); kc.set_ylim(0, 1)
    Z._txt(kc, 0.0, 0.5, "c:")
    for i, v in enumerate((1.5, 2.0, 2.5)):
        kc.scatter([0.22 + i * 0.24], [0.5], s=(v * 2.2) ** 1.6, c="white", edgecolors=st.INK, lw=0.45)
        Z._txt(kc, 0.28 + i * 0.24, 0.5, f"{v}")
    Z._txt(kc, 0.95, 0.5, "|NES|;")
    Z._dot(kc, 1.27, 0.5, REJC, s=12); Z._txt(kc, 1.32, 0.5, "NES > 0, higher in rejected;")
    Z._dot(kc, 2.45, 0.5, RET, s=12); Z._txt(kc, 2.50, 0.5, "NES < 0;")
    Z._dot(kc, 2.90, 0.5, st.INK, s=12, open_=True); Z._txt(kc, 2.95, 0.5, "open: FDR \u2265 0.05")
    sh.save(out, "FigureS3_zebrafish", dpi=400)


if __name__ == "__main__":
    main()

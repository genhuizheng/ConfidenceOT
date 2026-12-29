"""Figure 4, redesigned: whole tumour -> stages -> states -> one state -> one gate -> molecules.

Built on 23_ltl331_figure.py, which is imported for the panels that were already verified (the design
schematic, the joint UMAP, the per-pair gates, the mass-true alluvial, the state matrices and the links).
Nothing is refitted, recalibrated or re-preprocessed; every number is read from the frozen rerun.

The focus was chosen by 28_ltl331_candidates.py on criteria fixed before the numbers were read, not picked
afterwards: 12 wk AR-low PRAD, 11,062 cells, the only large population fitted on both sides of one time
point that also separates molecularly. Its two gates are independent fits and are never merged.

  a  design, biological only
  b  joint UMAP of all 51,726 cells, and one panel per collection
  c  retained / rejected on that UMAP, every pair x side
  d  composition of every fitted side, with mass-true retained -> retained ribbons
  e  rejection of every state on every fitted side, with the cell count behind each entry
  f  where each side's nominal mass goes: retained -> retained (by state), to a rejected partner, nowhere
  g  state -> state mass, absolute above and row-normalised below, which must be read together
  h  the focal population on the UMAP, and its two independent gates
  i  the two gates crossed, per cell and per author cluster
  j  the AR axis and the NE markers across the focal population
  k  rejected vs retained inside one cluster, one time point, one pair, one side
  l  programme separation, overall and within depth quartiles, because depth is the obvious confounder

Usage: python 29_ltl331_figure_v2.py --version N1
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
from matplotlib.patches import Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def _mod(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


F = _mod("ltl331_fig", HERE / "23_ltl331_figure.py")
st = F.st
RES, AN = F.RES, F.AN
STATES, SCOL, SLAB = F.STATES, F.SCOL, F.SLAB
PAIRS, PLAB, PSHORT, TIMES, TLAB = F.PAIRS, F.PLAB, F.PSHORT, F.TIMES, F.TLAB
RET, REJ, BG = F.RET, F.REJ, F.BG
blank, umap, ttl, tint = F.blank, F.umap, F.ttl, F.tint

# ---- the focus, from 28_ltl331_candidates.py. Stated here so the figure cannot drift from the assessment.
FOCAL_TIME, FOCAL_STATE = "w12", "AR-low PRAD"
BACK, FWD = ("w8-12", "target"), ("w12-16", "source")
FOCAL_CLUSTER = 0                      # the cluster that carries the population, 9,782 of its 11,062 cells
CATS = ["both", "backward only", "neither", "forward only"]
CATCOL = {"both": "#1F6F8B", "backward only": "#9CC3E0", "neither": "#C0392B", "forward only": "#E8A33D"}
AR_AXIS = ["AR", "NKX3-1", "FOLH1", "KLK3", "TMPRSS2"]
MARKERS = ["AR", "NKX3-1", "FOLH1", "KLK3", "CHGA", "SYP"]   # the AR axis, then NE for contrast
NE_AXIS = ["CHGA", "SYP", "ASCL1", "INSM1", "NCAM1"]
PROG = {"AD": "score__AUTHORS_canonical_annotation_AD",
        "NE": "score__AUTHORS_canonical_annotation_NE",
        "EMT": "score__AUTHORS_canonical_annotation_EMT",
        "Epithelial": "score__AUTHORS_canonical_annotation_Epithelial",
        "Proliferation": "score__AUTHORS_canonical_annotation_Proliferation",
        "PRAD": "score__AUTHORS_Fig2D_program_panel_PRAD",
        "Neuroendocrine": "score__AUTHORS_Fig2D_program_panel_Neuroendocrine",
        "Luminal": "score__AUTHORS_Fig2D_program_panel_Luminal"}
SIDES = [(k, s, (ts if s == "source" else tt)) for k, _, ts, tt in PAIRS for s in ("source", "target")]


def add_columns(C):
    """23_'s loader keeps only the markers and programmes its own panels draw. The focal panels need a
    different set, so those columns are read from the same file and joined on cell_id."""
    want = [f"expr__{g}" for g in AR_AXIS + NE_AXIS] + list(PROG.values())
    hdr = pd.read_csv(AN / "cells.tsv.gz", sep="\t", nrows=0).columns
    miss = [c for c in want if c not in hdr]
    assert not miss, miss
    need = [c for c in want if c not in C.columns]
    if need:
        X = pd.read_csv(AN / "cells.tsv.gz", sep="\t", usecols=["cell_id"] + need, low_memory=False)
        C = C.merge(X, on="cell_id", how="left", validate="one_to_one")
        assert C[need].notna().all().all()
    return C


def auroc(x, pos):
    """P(a rejected cell scores above a retained one), ties half. nan when either arm is under 5 cells."""
    pos = np.asarray(pos, bool)
    if pos.sum() < 5 or (~pos).sum() < 5:
        return np.nan
    r = pd.Series(np.asarray(x)).rank().to_numpy()
    n1, n0 = pos.sum(), (~pos).sum()
    return (r[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


# ---------------------------------------------------------------- e: rejection of every state, every side
def panel_rej(sh, C, x, y, cw, rh):
    M = np.full((len(STATES), len(SIDES)), np.nan)
    N = np.zeros_like(M)
    for j, (k, side, t) in enumerate(SIDES):
        col = f"retained__{k}__{side}"
        d = C[C[col].notna()]
        for i, s in enumerate(STATES):
            g = d[d.state == s]
            N[i, j] = len(g)
            if len(g):
                M[i, j] = 1 - g[col].astype(bool).mean()
    ax = sh.ax(x, y, len(SIDES) * cw, len(STATES) * rh)
    cmap = plt.get_cmap("Reds").copy(); cmap.set_bad(BG)
    im = ax.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks([]); ax.set_yticks([])
    for i in range(len(STATES)):
        ax.add_patch(Rectangle((-0.5 - 0.46, i - 0.5), 0.40, 1, facecolor=SCOL[STATES[i]], lw=0, clip_on=False))
        ax.text(-0.5 - 0.62, i, f"{i + 1}", ha="right", va="center", fontsize=st.FS_MIN, color=st.INK,
                clip_on=False)
        for j in range(len(SIDES)):
            if N[i, j] == 0:
                pass            # grey, from cmap.set_bad: a state with no cell on that side. 48 of the 112
                                # entries are empty, so this is a fill keyed once, not "n/a" written 48 times
            elif N[i, j] < 30:                       # declared small: the rate is there but barely estimated
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="none", edgecolor=st.RULE,
                                       lw=0.35, linestyle=(0, (1.2, 1.0))))
    for j, (k, side, t) in enumerate(SIDES):
        ax.text(j, len(STATES) - 0.5 + 0.30, "s" if side == "source" else "t", ha="center", va="top",
                fontsize=st.FS_MIN, color=st.INK, clip_on=False)
        if side == "source":
            ax.text(j + 0.5, len(STATES) - 0.5 + 1.25, PSHORT[k], ha="center", va="top",
                    fontsize=st.FS_MIN, color=st.INK, clip_on=False)
            ax.plot([j - 0.5, j + 1.5], [len(STATES) - 0.5 + 0.92] * 2, color=st.RULE, lw=0.4,
                    clip_on=False)
    for s_ in ax.spines.values():
        s_.set_linewidth(st.LW_AXIS); s_.set_color(st.RULE)
    T = pd.DataFrame(M, index=STATES, columns=[f"{k}|{s}" for k, s, _ in SIDES])
    Tn = pd.DataFrame(N, index=STATES, columns=T.columns)
    return im, T, Tn


# ---------------------------------------------------------------- f: where each side's nominal mass goes
def panel_mass(sh, C, x, y, w, h):
    ax = sh.ax(x, y, w, h); blank(ax)
    ax.set_xlim(-0.6, len(SIDES) - 0.4); ax.set_ylim(0, 1.0)
    rows = []
    for j, (k, side, t) in enumerate(SIDES):
        col = f"retained__{k}__{side}"
        d = C[C[col].notna()]
        n = len(d)
        base = 0.0
        for s in STATES:                              # the active part, split by the state that moves it
            g = d[d.state == s]
            if not len(g):
                continue
            v = g[f"mass_active__{k}__{side}"].sum()
            if v > 0:
                ax.add_patch(Rectangle((j - 0.38, base), 0.76, v, facecolor=SCOL[s], lw=0))
            rows.append({"pair": k, "side": side, "time": t, "state": s, "cells": len(g),
                         "active": v, "to_rejected": (g[f"mass_all__{k}__{side}"].sum() - v),
                         "untransported": len(g) / n - g[f"mass_all__{k}__{side}"].sum()})
            base += v
        tor = sum(r["to_rejected"] for r in rows if r["pair"] == k and r["side"] == side)
        unt = sum(r["untransported"] for r in rows if r["pair"] == k and r["side"] == side)
        ax.add_patch(Rectangle((j - 0.38, base), 0.76, tor, facecolor=tint(REJ, 0.45), lw=0))
        ax.add_patch(Rectangle((j - 0.38, base + tor), 0.76, unt, facecolor=BG, lw=0))
        ax.text(j, -0.03, "s" if side == "source" else "t", ha="center", va="top", fontsize=st.FS_MIN,
                color=st.INK)
        if side == "source":
            ax.text(j + 0.5, -0.17, PSHORT[k], ha="center", va="top", fontsize=st.FS_MIN, color=st.INK)
    ax.plot([-0.6, len(SIDES) - 0.4], [1, 1], color=st.RULE, lw=st.LW_AXIS)
    for yy in (0, 0.5):
        ax.plot([-0.6, len(SIDES) - 0.4], [yy, yy], color=st.GUIDE, lw=st.LW_GUIDE, zorder=0)
    for v, lab in ((0.0, "0"), (0.5, "0.5"), (1.0, "1")):
        ax.text(-0.68, v, lab, ha="right", va="center", fontsize=st.FS_MIN, color=st.INK)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- g: absolute mass beside the row shares
def panel_mat(sh, fits, flows, x, y, cw, g, kind):
    ims = []
    for i, (k, _, _, _) in enumerate(PAIRS):
        M = F.state_flow(flows, k)
        V = M.to_numpy() if kind == "abs" else M.div(M.sum(1).replace(0, np.nan), axis=0).to_numpy()
        ax = sh.ax(x + i * (len(STATES) * cw + g), y, len(STATES) * cw, len(STATES) * cw)
        cmap = plt.get_cmap("Blues" if kind == "row" else "PuBuGn").copy(); cmap.set_bad(BG)
        vmax = 1.0 if kind == "row" else float(np.nanmax([F.state_flow(flows, kk).to_numpy().max()
                                                          for kk, _, _, _ in PAIRS]))
        # one scale for all seven, so the absolute panels stay comparable; square-root, because a linear
        # scale on a shared maximum leaves every pair but 2->4 blank
        norm = (matplotlib.colors.Normalize(0, 1) if kind == "row"
                else matplotlib.colors.PowerNorm(0.5, vmin=0, vmax=vmax))
        im = ax.imshow(np.ma.masked_invalid(V), cmap=cmap, norm=norm, aspect="auto")
        ims.append(im)
        ax.set_xticks([]); ax.set_yticks([])
        n = len(STATES)
        for j, s in enumerate(STATES):
            ax.add_patch(Rectangle((-0.5 - 0.42, j - 0.5), 0.38, 1, facecolor=SCOL[s], lw=0, clip_on=False))
            ax.add_patch(Rectangle((j - 0.5, n - 0.5 + 0.04), 1, 0.38, facecolor=SCOL[s], lw=0,
                                   clip_on=False))
            if i == 0:
                ax.text(-0.5 - 0.58, j, str(j + 1), ha="right", va="center", fontsize=4.4, color=st.INK,
                        clip_on=False)
        for s_ in ax.spines.values():
            s_.set_linewidth(st.LW_AXIS); s_.set_color(st.RULE)
        if kind == "abs":
            ax.set_title(f"{PSHORT[k]}\nactive {fits[k]['active_mass']:.3f}", fontsize=4.6, color=st.INK,
                         pad=2.4, linespacing=1.2)
    return ims[-1]


# ---------------------------------------------------------------- h: the focal population, two gates
def focal(C):
    g = C[(C.time == FOCAL_TIME) & (C.state == FOCAL_STATE)].copy()
    b = g[f"retained__{BACK[0]}__{BACK[1]}"].astype(bool).to_numpy()
    f_ = g[f"retained__{FWD[0]}__{FWD[1]}"].astype(bool).to_numpy()
    g["cat"] = np.where(b & f_, "both", np.where(b & ~f_, "backward only",
                                                 np.where(~b & f_, "forward only", "neither")))
    g["back_retained"], g["fwd_retained"] = b, f_
    return g


def panel_focal_umap(sh, C, g, box, x, y, s, gap):
    axs = []
    for i, (lab, col) in enumerate((
            ("the focal population", None),
            (f"target of {PSHORT[BACK[0]]}", f"retained__{BACK[0]}__{BACK[1]}"),
            (f"source of {PSHORT[FWD[0]]}", f"retained__{FWD[0]}__{FWD[1]}"))):
        ax = sh.ax(x + i * (s + gap), y, s, s)
        m = C.index.isin(g.index)
        if col is None:
            cols = np.where(m, SCOL[FOCAL_STATE], BG)
            umap(ax, C, box, cols, s=0.22, bg=~m)
            sub = f"{len(g):,} cells"
        else:
            v = g[col].astype(bool).to_numpy()
            cols = np.where(v, RET, REJ)
            umap(ax, C.loc[g.index], box, cols, s=0.22)
            sub = f"{100 * (~v).mean():.0f}% rejected"
        ax.set_title(f"{lab}\n{sub}", fontsize=st.FS_SUB, color=st.INK, pad=1.6, linespacing=1.25)
        axs.append(ax)
    return axs


# ---------------------------------------------------------------- i: the two gates crossed
def panel_cross(sh, g, x, y, w, h):
    ax = sh.ax(x, y, w, h); blank(ax)
    n = len(g)
    cnt = g.cat.value_counts()
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    left = 0.0
    for c in CATS:
        v = cnt.get(c, 0) / n
        if v <= 0:
            continue
        ax.add_patch(Rectangle((left, 0.56), v, 0.30, facecolor=CATCOL[c], lw=0))
        if v > 0.06:
            ax.text(left + v / 2, 0.71, f"{100 * v:.0f}%", ha="center", va="center", fontsize=st.FS_MIN,
                    color="white")
        left += v
    ax.text(0, 0.90, f"{n:,} cells of {FOCAL_STATE} at {TLAB[FOCAL_TIME]}, by the two gates",
            fontsize=st.FS_SUB, color=st.INK, va="bottom")
    for i, c in enumerate(CATS):
        xx = 0.02 + (i % 2) * 0.50
        yy = 0.38 - (i // 2) * 0.17
        ax.add_patch(Rectangle((xx, yy), 0.035, 0.10, facecolor=CATCOL[c], lw=0))
        ax.text(xx + 0.05, yy + 0.05, f"{c}  {cnt.get(c, 0):,}", va="center", fontsize=st.FS_MIN,
                color=st.INK)
    return cnt


def panel_cross_clusters(sh, g, x, y, w, h):
    ax = sh.ax(x, y, w, h); blank(ax)
    T = pd.crosstab(g.seurat_clusters, g.cat).reindex(columns=CATS).fillna(0)
    T = T.loc[T.sum(1).sort_values(ascending=False).index]
    ax.set_xlim(0, 1.17); ax.set_ylim(-0.5, len(T) - 0.5)
    for i, (cl, row) in enumerate(T.iterrows()):
        tot = row.sum(); left = 0.0
        for c in CATS:
            v = row[c] / tot
            if v > 0:
                ax.add_patch(Rectangle((left, i - 0.34), v, 0.68, facecolor=CATCOL[c], lw=0))
            left += v
        ax.text(-0.015, i, f"c{int(cl)}", ha="right", va="center", fontsize=st.FS_MIN, color=st.INK)
        ax.text(1.03, i, f"{int(tot):,}", ha="left", va="center", fontsize=st.FS_MIN, color=st.INK)
    ax.invert_yaxis()
    ax.text(0.58, len(T) - 0.1, "author cluster, cells at right", ha="center", va="top",
            fontsize=st.FS_MIN, color=st.INK)
    return T


# ---------------------------------------------------------------- j: markers across the focal population
def panel_focal_markers(sh, C, g, box, x, y, s, gap, genes):
    rows = []
    for i, gn in enumerate(genes):
        ax = sh.ax(x + i * (s + gap), y, s, s)
        v = g["expr__" + gn].to_numpy()
        lo, hi = np.percentile(v, [1, 99])
        blank(ax)
        ax.scatter(C.umap1, C.umap2, s=0.12, c=BG, linewidths=0, rasterized=True)
        o = np.argsort(v)
        ax.scatter(g.umap1.to_numpy()[o], g.umap2.to_numpy()[o], s=0.3,
                   c=np.clip(v[o], lo, hi), cmap="magma_r", linewidths=0, rasterized=True)
        ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
        ax.set_title(gn, fontsize=st.FS_SUB, color=st.INK, pad=1.4)
        ax.text(0.5, -0.06, f"{lo:.1f}\u2013{hi:.1f}", transform=ax.transAxes, ha="center", va="top",
                fontsize=4.4, color=st.INK)
        rows.append({"gene": gn, "p1": lo, "p99": hi})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- k: rejected vs retained, one contrast
def panel_de(sh, x, y, w, h, ntop=10):
    D = pd.read_csv(AN / "deg_cells.tsv.gz", sep="\t")
    d = D[(D.pair == FWD[0]) & (D.side == FWD[1]) & (D.time == FOCAL_TIME)
          & (D.label == "seurat_clusters") & (D.value.astype(str) == str(FOCAL_CLUSTER))].copy()
    idx = pd.read_csv(AN / "deg_index.tsv", sep="\t")
    im = idx[(idx.pair == FWD[0]) & (idx.side == FWD[1]) & (idx.time == FOCAL_TIME)
             & (idx.label == "seurat_clusters") & (idx.value.astype(str) == str(FOCAL_CLUSTER))].iloc[0]
    d = d[d.p_bh < 0.05]
    up = d.nlargest(ntop, "log2fc"); dn = d.nsmallest(ntop, "log2fc")
    T = pd.concat([up.assign(dir="higher in rejected"), dn.assign(dir="higher in retained")])
    ax = sh.ax(x, y, w, h)
    T = T.sort_values("log2fc")
    yy = np.arange(len(T))
    rib = T.gene.str.match(r"^(RPL|RPS|MT-)").to_numpy()
    base = [REJ if v > 0 else RET for v in T.log2fc]
    cols = [tint(c, 0.40) if r_ else c for c, r_ in zip(base, rib)]   # faded = ribosomal / mitochondrial
    ax.barh(yy, T.log2fc, color=cols, height=0.72, lw=0)
    ax.set_yticks(yy); ax.set_yticklabels(T.gene, fontsize=5.0)
    for i_, r_ in enumerate(rib):
        if r_:
            ax.get_yticklabels()[i_].set_color(st.RULE)
    ax.tick_params(axis="y", length=0, pad=1)
    ax.axvline(0, color=st.RULE, lw=st.LW_AXIS)
    ax.set_xlabel("log2 fold change, rejected vs retained", fontsize=st.FS_AXLAB, labelpad=1)
    ax.tick_params(axis="x", labelsize=st.FS_MIN, length=1.6, color=st.RULE, labelcolor=st.INK)
    for s_ in ("top", "right", "left"):
        ax.spines[s_].set_visible(False)
    ax.spines["bottom"].set_linewidth(st.LW_AXIS); ax.spines["bottom"].set_color(st.RULE)
    ax.set_title(f"cluster {FOCAL_CLUSTER} at {TLAB[FOCAL_TIME]}, source of {PSHORT[FWD[0]]}\n"
                 f"{int(im.rejected_cells):,} rejected vs {int(im.retained_cells):,} retained \u00b7 "
                 f"Wilcoxon, BH < 0.05", fontsize=st.FS_SUB, color=st.INK, pad=2.0, linespacing=1.3)
    return T, im


# ---------------------------------------------------------------- l: programmes, and the depth control
def panel_prog(sh, g, x, y, w, h):
    rej = (~g.fwd_retained).to_numpy()
    q = pd.qcut(g.total_counts, 4, labels=False, duplicates="drop").to_numpy()
    rows = []
    for name, col in PROG.items():
        v = g[col].to_numpy()
        rows.append({"programme": name, "overall": auroc(v, rej),
                     **{f"q{i + 1}": auroc(v[q == i], rej[q == i]) for i in range(4)}})
    rows.append({"programme": "total counts", "overall": auroc(g.total_counts.to_numpy(), rej),
                 **{f"q{i + 1}": np.nan for i in range(4)}})
    T = pd.DataFrame(rows)
    ax = sh.ax(x, y, w, h)
    yy = np.arange(len(T))[::-1]
    ax.axvline(0.5, color=st.RULE, lw=st.LW_REF)
    for i, r in T.iterrows():
        qs = [r[f"q{j + 1}"] for j in range(4)]
        if not all(pd.isna(qs)):
            ax.plot([np.nanmin(qs), np.nanmax(qs)], [yy[i]] * 2, color=st.NEUTRAL, lw=1.4,
                    solid_capstyle="round", zorder=1)
        ax.scatter([r.overall], [yy[i]], s=11, color=st.INK if r.programme != "total counts" else REJ,
                   zorder=3, linewidths=0)
    ax.set_yticks(yy); ax.set_yticklabels(T.programme, fontsize=4.6)
    ax.tick_params(axis="y", length=0, pad=1)
    ax.set_xlim(0.22, 0.78)
    ax.set_xlabel("AUROC, rejected vs retained", fontsize=st.FS_AXLAB, labelpad=1)
    ax.tick_params(axis="x", labelsize=st.FS_MIN, length=1.6, color=st.RULE, labelcolor=st.INK)
    for s_ in ("top", "right", "left"):
        ax.spines[s_].set_visible(False)
    ax.spines["bottom"].set_linewidth(st.LW_AXIS); ax.spines["bottom"].set_color(st.RULE)
    ax.set_title("dot: all cells \u00b7 bar: range over the four depth quartiles",
                 fontsize=st.FS_SUB, color=st.INK, pad=2.0)
    return T


# ---------------------------------------------------------------- the supplementary
def supplement(out, sd, C, flows, fits, box, S, g):
    """What the main figure gave up when it narrowed: the fourteen gate UMAPs and the fourteen state
    matrices, both at full size, and the assessment that chose the focus - every candidate, not only the
    one taken."""
    W, H = 7.09, 7.46
    sh = st.Sheet(W, H)
    cur = H - 0.10
    GAP = 0.13

    def row(title_h, content_h):          # same discipline as the main page: content_h holds the clearance
        nonlocal cur
        t = cur - title_h
        y = t - content_h
        cur = y - GAP
        return t, y

    # a: the gates, every pair x side. 0.22 of clearance for the facet titles each row draws above itself.
    cs = 0.70
    t, y = row(0.17, 2 * cs + 0.20 + 0.22)
    F.panel_c(sh, C, box, 0.42, y + cs + 0.20, cs, 0.20)
    sh.panel("a", 0.02, t)
    ttl(sh, 0.16, t, "retained and rejected on the joint UMAP, every pair \u00d7 side \u00b7 a middle "
                     "collection carries two independent gates, never merged")

    # b: the state matrices, absolute above the row shares
    gc = 0.068
    gh = len(STATES) * gc
    t, y = row(0.17, 2 * gh + 0.34 + 0.22)
    im_abs = panel_mat(sh, fits, flows, 0.50, y + gh + 0.34, gc, 0.20, "abs")
    im_row = panel_mat(sh, fits, flows, 0.50, y, gc, 0.20, "row")
    sh.panel("b", 0.02, t)
    ttl(sh, 0.16, t, "state \u2192 state retained \u2192 retained mass: absolute above (square-root scale, "
                     "one scale for all seven), row-normalised below")
    for im_, yy, lab in ((im_abs, y + gh + 0.34, "mass"), (im_row, y, "share of row")):
        ca = sh.ax(6.08, yy + 0.04, 0.032, gh - 0.08)
        cbb = plt.colorbar(im_, cax=ca); cbb.outline.set_visible(False)
        cbb.ax.tick_params(labelsize=4.6, length=1.4, color=st.RULE, labelcolor=st.INK)
        cbb.set_label(lab, fontsize=4.6, labelpad=1, color=st.INK)

    # c: every candidate the focus was chosen from
    A = pd.read_csv(RES / "figures" / "ltl331" / "assessment" / "state_candidates_scored.tsv", sep="\t")
    A = A[A.cells > 0].copy()
    t, y = row(0.17, 2.34)
    ax = sh.ax(0.62, y + 0.28, 5.30, 2.00)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    for s_ in ("left", "bottom"):
        ax.spines[s_].set_linewidth(st.LW_AXIS); ax.spines[s_].set_color(st.RULE)
    ax.set_xscale("log")
    ax.axhspan(0.10, 0.90, color=BG, zorder=0)
    ax.axvline(300, color=st.RULE, lw=st.LW_REF, linestyle=(0, (2, 1.6)), zorder=1)
    ax.scatter(A.cells, A.rejected_fraction, s=6 + 150 * A.active, zorder=3,
               c=[SCOL[x] for x in A.state], linewidths=0.25, edgecolors="white",
               alpha=[1.0 if p_ else 0.42 for p_ in A.passes])
    for _, r in A[A.passes].iterrows():
        ax.annotate(f"{TLAB[r.time]} {r.state.split(' ')[0]} {r.side[0]}", (r.cells, r.rejected_fraction),
                    textcoords="offset points", xytext=(4, 3), fontsize=4.2, color=st.INK, zorder=4)
    ax.set_xlabel("cells of that state on that fitted side (log)", fontsize=st.FS_AXLAB, labelpad=1)
    ax.set_ylabel("rejected fraction", fontsize=st.FS_AXLAB, labelpad=1)
    ax.tick_params(labelsize=st.FS_TICK, length=1.8, color=st.RULE, labelcolor=st.INK)
    sh.panel("c", 0.02, t)
    ttl(sh, 0.16, t, "every candidate the focus was chosen from \u00b7 band and dashed line: criteria fixed "
                     "before the numbers \u00b7 dot area: active mass \u00b7 faded: fails one")
    kk = sh.ax(6.22, y + 1.10, 0.60, 1.10); blank(kk); kk.set_xlim(0, 1); kk.set_ylim(0, 1)
    for i, s_ in enumerate(STATES):
        kk.scatter([0.10], [0.94 - i * 0.118], s=9, c=SCOL[s_], linewidths=0)
        kk.text(0.26, 0.94 - i * 0.118, str(i + 1), va="center", fontsize=st.FS_MIN, color=st.INK)
    A.to_csv(sd / "s_candidates.tsv", sep="\t", index=False)
    assert cur > 0.02, f"the supplement overflows: {cur:.3f} in"
    print(f"  supplement: {cur:.3f} in left at the foot")
    sh.save(out, "FigureS6_ltl331_v2_supplement", dpi=400)


# ---------------------------------------------------------------- the page
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    ap.add_argument("--what", default="main", choices=["main", "supp"])
    a = ap.parse_args()
    out = RES / "figures" / "ltl331" / a.version
    out.mkdir(parents=True, exist_ok=True)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)

    C, flows, fits, links, gsea, deg_i, cj = F.load()
    assert len(C) == 51726, len(C)
    C = add_columns(C)
    box = F.umap_bounds(C)
    st.apply()
    g = focal(C)
    assert len(g) == 11062, len(g)

    S = F.side_table(C)
    if a.what == "supp":
        supplement(out, sd, C, flows, fits, box, S, g)
        return

    W, H = 7.09, 9.72
    sh = st.Sheet(W, H)

    # Laid out by a cursor that walks down from the top and cannot be moved back, so the page cannot
    # overflow by accident. Each row declares a title strip and a content height; the content height
    # includes anything a panel draws outside its own axes (facet titles above, tick labels below).
    #
    # N4 fitted all twelve panels but gave the biological payload the thinnest rows on the page. The two
    # most space-hungry panels are the ones a compact panel already supersedes: the fourteen gate UMAPs say
    # spatially what panel d says per state and per side with numbers, and the fourteen state matrices are
    # detail behind the alluvial. Both moved to the supplementary, and the focal chain took the space.
    cur = H - 0.10
    GAP = 0.11

    def row(title_h, content_h):
        nonlocal cur
        t = cur - title_h
        y = t - content_h
        cur = y - GAP
        return t, y

    # ---- a design, b joint UMAP
    t, y = row(0.15, 1.52)
    F.panel_a(sh, C, 0.10, y - 0.06, 3.52, 1.58)
    sh.panel("a", 0.02, t); ttl(sh, 0.16, t, "study design (schematic)")
    F.panel_b1(sh, C, box, 3.86, y, 1.52, 1.52)
    sh.panel("b", 3.74, t); ttl(sh, 3.88, t, "joint UMAP, all 51,726 cells")
    kb = sh.ax(5.44, y + 0.06, 1.60, 1.42); blank(kb); kb.set_xlim(0, 1); kb.set_ylim(0, 1)
    for i, s_ in enumerate(STATES):
        kb.scatter([0.03], [0.96 - i * 0.090], s=9, c=SCOL[s_], linewidths=0)
        kb.text(0.08, 0.96 - i * 0.090, f"{i + 1} {SLAB[s_]}", va="center", fontsize=st.FS_MIN, color=st.INK)
    for i, (c_, t_) in enumerate(((RET, "retained"), (REJ, "rejected"), (BG, "no cell / no mass"))):
        kb.scatter([0.03], [0.20 - i * 0.070], s=9, c=c_, linewidths=0)
        kb.text(0.08, 0.20 - i * 0.070, t_, va="center", fontsize=st.FS_MIN, color=st.INK)

    # ---- b2 the collections (content includes the facet titles drawn above each axes)
    t, y = row(0.14, 0.52 + 0.12)
    F.panel_b2(sh, C, box, 0.26, y, 0.52, 0.12)
    ttl(sh, 0.10, t, "one collection at a time; cells of other times in light grey")

    # ---- c the alluvial (content includes the tick labels that hang below)
    t, y = row(0.19, 0.78 + 0.17)
    F.panel_bars(sh, C, flows, S, 0.52, y + 0.17, 6.30, 0.78)
    S.to_csv(sd / "c_side_composition.tsv", sep="\t", index=False)
    sh.panel("c", 0.02, t)
    ttl(sh, 0.52, t, "composition of every fitted side \u00b7 solid retained, hatched rejected \u00b7 ribbon "
                     "thickness is the transported mass itself, never rescaled")

    # ---- d rejection per state and side, e where the mass goes
    eh = 0.068
    t, y = row(0.15, len(STATES) * eh + 0.28)
    ey = y + 0.28
    im_e, Te, Tn = panel_rej(sh, C, 0.46, ey, 0.150, eh)
    Te.to_csv(sd / "d_rejection_state_by_side.tsv", sep="\t")
    Tn.to_csv(sd / "d_cells_state_by_side.tsv", sep="\t")
    sh.panel("d", 0.02, t)
    ttl(sh, 0.16, t, "rejected fraction per state and side \u00b7 dotted: under 30 cells", fs=st.FS_SUB)
    cax = sh.ax(2.66, ey + 0.04, 0.030, len(STATES) * eh - 0.08)
    cb = plt.colorbar(im_e, cax=cax); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=4.4, length=1.4, color=st.RULE, labelcolor=st.INK)
    cb.set_label("rejected", fontsize=4.4, labelpad=1, color=st.INK)
    Tm = panel_mass(sh, C, 3.54, ey, 2.46, len(STATES) * eh)
    Tm.to_csv(sd / "e_mass_decomposition.tsv", sep="\t", index=False)
    sh.panel("e", 3.10, t)
    ttl(sh, 3.24, t, "where each side's nominal mass goes, as a share of it", fs=st.FS_SUB)
    kf = sh.ax(6.18, ey + 0.06, 0.62, 0.34); blank(kf); kf.set_xlim(0, 1); kf.set_ylim(0, 1)
    for i, (c_, t_) in enumerate(((tint(REJ, 0.45), "to a rejected partner"), (BG, "never transported"),
                                  (BG, "d: no cell of that state"))):
        kf.add_patch(Rectangle((0.0, 0.74 - i * 0.32), 0.14, 0.16, facecolor=c_, lw=0))
        kf.text(0.19, 0.82 - i * 0.32, t_, va="center", fontsize=4.6, color=st.INK)

    # ---- f the focal population, g the two gates crossed
    fs = 0.76
    t, y = row(0.17, fs + 0.20)
    panel_focal_umap(sh, C, g, box, 0.34, y, fs, 0.11)
    sh.panel("f", 0.02, t)
    ttl(sh, 0.16, t, f"{SLAB[FOCAL_STATE]} at {TLAB[FOCAL_TIME]}, {len(g):,} cells, in its two independent "
                     f"fits \u00b7 the gates are never merged")
    cnt = panel_cross(sh, g, 3.06, y - 0.02, 2.30, fs + 0.20)
    Tc = panel_cross_clusters(sh, g, 5.72, y + 0.06, 1.22, fs - 0.02)
    sh.panel("g", 2.92, t)
    pd.DataFrame({"cells": cnt}).to_csv(sd / "g_two_gates_crossed.tsv", sep="\t")
    Tc.to_csv(sd / "g_two_gates_by_cluster.tsv", sep="\t")

    # ---- h markers across the focal population
    ms = 0.58
    t, y = row(0.15, ms + 0.26)      # 0.14 above for the gene names, 0.12 below for the ranges
    Tj = panel_focal_markers(sh, C, g, box, 0.40, y + 0.12, ms, 0.10, MARKERS)
    Tj.to_csv(sd / "h_marker_ranges.tsv", sep="\t", index=False)
    sh.panel("h", 0.02, t)
    ttl(sh, 0.16, t, "the same cells, AR axis then NE \u00b7 own 1st\u201399th range below each \u00b7 the NE "
                     "markers are off at this collection")

    # ---- i the one DE contrast, j the programmes with their depth control
    kh = 1.42
    t, y = row(0.17, kh + 0.34)      # 0.16 above the axes for its own title, 0.18 below for the x label
    y9 = y + 0.18
    Tk, im_k = panel_de(sh, 0.80, y9, 1.95, kh)
    Tk.to_csv(sd / "i_de_top_genes.tsv", sep="\t", index=False)
    sh.panel("i", 0.02, t)
    ttl(sh, 0.16, t, "rejected vs retained in one cluster \u00b7 faded: ribosomal, mitochondrial",
        fs=st.FS_SUB)
    Tl = panel_prog(sh, g, 3.90, y9 + 0.30, 1.70, kh - 0.30)
    Tl.to_csv(sd / "j_programme_auroc.tsv", sep="\t", index=False)
    sh.panel("j", 3.10, t)
    ttl(sh, 3.24, t, "programmes of the same cells")
    assert cur > 0.02, f"the page overflows: the cursor ended at {cur:.3f} in"
    print(f"  layout: {cur:.3f} in left at the foot")

    sh.save(out, "Figure4_ltl331_v2", dpi=400)
    json.dump({"version": a.version, "cells": int(len(C)), "focal": {
        "time": FOCAL_TIME, "state": FOCAL_STATE, "cells": int(len(g)),
        "back": list(BACK), "forward": list(FWD), "cluster_for_de": FOCAL_CLUSTER,
        "categories": {k: int(v) for k, v in cnt.items()}},
        "chosen_by": "28_ltl331_candidates.py, criteria fixed before the numbers were read"},
        open(out / "figure_provenance.json", "w"), indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()

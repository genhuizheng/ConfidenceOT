"""Supplementary Figures S4 and S5: the LTL331 result at the authors' original 18-cluster resolution (user
2026-12-28). Nothing is refitted and nothing is merged away - every one of the 18 clusters appears in every panel,
including the small ones and the ones that are almost entirely rejected.

S4  a  joint UMAP, all 51,726 cells, coloured by the 18 original clusters
    b  the same UMAP, one time point at a time
    c  cluster composition per time point (the shape of the paper's own Fig. 3A)
    d  stacked retained / rejected bars per fitted side, 18 clusters, with the retained->retained ribbons
    e  source-side rejected fraction, 18 clusters x 7 pairs
    f  target-side rejected fraction, 18 clusters x 7 pairs
S5  g  seven 18 x 18 correspondence matrices, row-normalised
    h  seven 18 x 18 correspondence matrices, the transported mass itself

Ribbon geometry, the same rule as the main figure: a ribbon's thickness is the transported mass, on the same axis
as the bars. The marginals are uniform, so a cell's nominal mass is 1/n on its side and a cluster's nominal mass is
its share of that side's cells. Nothing is renormalised per pair, so a pair that transports 0.015 draws ribbons
covering 1.5 per cent of a bar.

Usage: python 24_ltl331_supplementary.py --version V11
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
from matplotlib.patches import Rectangle, Polygon  # noqa: E402

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("ltl23", HERE / "23_ltl331_figure.py")
F = importlib.util.module_from_spec(_s); _s.loader.exec_module(F)
st = F.st
RES, AN, OT = F.RES, F.AN, F.OT
PAIRS, TIMES, TLAB, PSHORT, PLAB = F.PAIRS, F.TIMES, F.TLAB, F.PSHORT, F.PLAB
STATE_MAP, STATES, SCOL = F.STATE_MAP, F.STATES, F.SCOL
RET, REJ, BG = F.RET, F.REJ, F.BG

CLUSTERS = list(range(18))
# Cluster order follows the eight states of the main figure, so the supplementary reads against it; within a state
# the clusters keep their published numbers. Each cluster takes a shade of its state's colour.
CORDER = [c for s in STATES for c in CLUSTERS if STATE_MAP[c] == s]


def shades(base, n):
    r, g, b = matplotlib.colors.to_rgb(base)
    if n == 1:
        return [base]
    fs = np.linspace(-0.22, 0.30, n)
    out = []
    for f in fs:
        if f < 0:                                   # darker
            out.append(tuple(max(0.0, c * (1 + f)) for c in (r, g, b)))
        else:                                       # lighter
            out.append(tuple(1 - (1 - f) + (1 - f) * c for c in (r, g, b)))
    return out


CCOL = {}
for s in STATES:
    cs = [c for c in CLUSTERS if STATE_MAP[c] == s]
    for c, col in zip(cs, shades(SCOL[s], len(cs))):
        CCOL[c] = col


def load():
    cols = ["cell_id", "time", "seurat_clusters", "umap1", "umap2"]
    cols += [f"retained__{k}__{s}" for k, _, _, _ in PAIRS for s in ("source", "target")]
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", usecols=cols, low_memory=False)
    flows = {k: pd.read_csv(OT / u / "flows_seurat_clusters.tsv", sep="\t") for k, u, _, _ in PAIRS}
    fits = {k: json.load(open(OT / u / "fit.json")) for k, u, _, _ in PAIRS}
    return C, flows, fits


def cluster_flow(flows, k):
    """18 x 18 retained->retained transported mass, every cluster present whether or not it moves mass."""
    A = flows[k]
    A = A[A.support == "active"]
    return (A.pivot_table(index="source_group", columns="target_group", values="mass", aggfunc="sum")
            .reindex(index=CLUSTERS, columns=CLUSTERS).fillna(0.0))


def side_table(C):
    rows = []
    for k, _, ts, tt in PAIRS:
        for side, t in (("source", ts), ("target", tt)):
            col = f"retained__{k}__{side}"
            sub = C[C[col].notna()]
            for c in CLUSTERS:
                g = sub[sub.seurat_clusters == c]
                rows.append({"pair": k, "side": side, "time": t, "cluster": c, "cells": len(g),
                             "rejected": int((~g[col].astype(bool)).sum()),
                             "retained": int(g[col].astype(bool).sum()), "side_cells": len(sub)})
    T = pd.DataFrame(rows)
    T["share_of_side"] = T.cells / T.side_cells
    # a cluster with no cell on a side has no rejected fraction; it is N/A, never 0
    T["rejected_fraction"] = np.where(T.cells > 0, T.rejected / T.cells.replace(0, np.nan), np.nan)
    return T


# --------------------------------------------------------------------------------- panels
def panel_umap(sh, C, box, x, y, w, h):
    ax = sh.ax(x, y, w, h); F.blank(ax)
    col = C.seurat_clusters.map(CCOL).to_numpy()
    ax.scatter(C.umap1, C.umap2, s=0.5, c=col, linewidths=0, rasterized=True)
    for c in CLUSTERS:                                    # number every cluster at its median position
        g = C[C.seurat_clusters == c]
        ax.text(g.umap1.median(), g.umap2.median(), str(c), ha="center", va="center",
                fontsize=st.FS_MIN, color=st.INK,
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.72))
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])


def panel_snapshots(sh, C, box, x, y, s, g):
    for i, t in enumerate(TIMES):
        ax = sh.ax(x + i * (s + g), y, s, s); F.blank(ax)
        m = (C.time == t).to_numpy()
        ax.scatter(C.umap1[~m], C.umap2[~m], s=0.22, c=BG, linewidths=0, rasterized=True)
        ax.scatter(C.umap1[m], C.umap2[m], s=0.26, c=C.seurat_clusters[m].map(CCOL).to_numpy(),
                   linewidths=0, rasterized=True)
        ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
        ax.set_title(f"{TLAB[t]}  n={int(m.sum()):,}", fontsize=st.FS_SUB, color=st.INK, pad=1.4)


def panel_composition(sh, C, x, y, w, h):
    """One bar per time point, every cluster, fractions of the time point's cells."""
    ax = sh.ax(x, y, w, h)
    ct = pd.crosstab(C.time, C.seurat_clusters).reindex(TIMES).reindex(columns=CLUSTERS).fillna(0)
    fr = ct.div(ct.sum(1), axis=0)
    bottom = np.zeros(len(TIMES))
    for c in CORDER:
        v = fr[c].to_numpy()
        ax.bar(range(len(TIMES)), v, bottom=bottom, width=0.72, color=CCOL[c], lw=0)
        for i, (b, hgt) in enumerate(zip(bottom, v)):      # label a segment that is large enough to read
            if hgt >= 0.06:
                ax.text(i, b + hgt / 2, str(c), ha="center", va="center", fontsize=st.FS_MIN,
                        color="white" if np.mean(matplotlib.colors.to_rgb(CCOL[c])) < 0.55 else st.INK)
        bottom = bottom + v
    ax.set_xticks(range(len(TIMES))); ax.set_xticklabels([TLAB[t] for t in TIMES], fontsize=st.FS_TICK)
    ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"], fontsize=st.FS_TICK)
    ax.set_ylabel("fraction of the time point", fontsize=st.FS_AXLAB, labelpad=2)
    ax.set_xlim(-0.6, len(TIMES) - 0.4); ax.set_ylim(0, 1)
    st.tidy(ax)
    return fr


def panel_bars18(sh, C, flows, S, x, y, w, h):
    ax = sh.ax(x, y, w, h)
    bw, gap = 0.085, 0.05
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45

    def bar(x0, k, side):
        g = S[(S.pair == k) & (S.side == side)].set_index("cluster").reindex(CORDER).fillna(0)
        share = g.share_of_side.to_numpy()
        ret = (g.retained / g.side_cells.replace(0, np.nan)).fillna(0).to_numpy()
        y0 = np.concatenate([[0], np.cumsum(share)])[:-1]
        for i, c in enumerate(CORDER):
            if share[i] <= 0:
                continue
            ax.add_patch(Rectangle((x0, y0[i]), bw, ret[i], facecolor=CCOL[c], lw=0))
            if share[i] - ret[i] > 0:
                ax.add_patch(Rectangle((x0, y0[i] + ret[i]), bw, share[i] - ret[i],
                                       facecolor=F.tint(CCOL[c]), edgecolor=CCOL[c], hatch="//////", lw=0))
        ax.text(x0 + (bw if side == "target" else 0), -0.025, f"{100 * (1 - ret.sum()):.0f}%",
                ha="right" if side == "target" else "left", va="bottom", fontsize=st.FS_MIN, color=st.INK)
        return y0, ret

    for ki, (k, _, _, _) in enumerate(PAIRS):
        xs_, xt_ = ki + gap / 2, ki + 1 - gap / 2 - bw
        ys, rs = bar(xs_, k, "source"); yt, rt = bar(xt_, k, "target")
        M = cluster_flow(flows, k).reindex(index=CORDER, columns=CORDER).to_numpy()
        o_s, o_t = ys.copy(), yt.copy()
        xl, xr = xs_ + bw, xt_
        xx = np.linspace(xl, xr, 40); ww = (1 - np.cos(np.pi * (xx - xl) / (xr - xl))) / 2
        for i, c in enumerate(CORDER):
            for j in range(len(CORDER)):
                hgt = M[i, j]
                if hgt <= 0:
                    continue
                top = o_s[i] + (o_t[j] - o_s[i]) * ww
                bot = o_s[i] + hgt + (o_t[j] + hgt - o_s[i] - hgt) * ww
                o_s[i] += hgt; o_t[j] += hgt
                ax.add_patch(Polygon(np.c_[np.r_[xx, xx[::-1]], np.r_[top, bot[::-1]]], closed=True,
                                     facecolor=CCOL[c], alpha=0.45, lw=0))
        assert (o_s - ys <= rs + 1e-9).all() and (o_t - yt <= rt + 1e-9).all(), k
    plt.rcParams["hatch.linewidth"] = hl
    ax.set_xlim(-0.06, len(PAIRS) + 0.06); ax.set_ylim(1.0, -0.12)
    ax.set_xticks(range(len(TIMES))); ax.set_xticklabels([TLAB[t] for t in TIMES], fontsize=st.FS_TICK)
    ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"], fontsize=st.FS_TICK)
    ax.set_ylabel("fraction of the side's cells", fontsize=st.FS_AXLAB, labelpad=2)
    ax.spines["left"].set_bounds(0, 1)
    st.tidy(ax)


def panel_rejection(sh, S, side, x, y, cw, rh):
    """18 clusters x 7 pairs; the number is the rejected percentage, N/A where the cluster has no cell."""
    M = (S[S.side == side].pivot_table(index="cluster", columns="pair", values="rejected_fraction")
         .reindex(index=CORDER, columns=[k for k, _, _, _ in PAIRS]))
    N = (S[S.side == side].pivot_table(index="cluster", columns="pair", values="cells")
         .reindex(index=CORDER, columns=[k for k, _, _, _ in PAIRS]))
    ax = sh.ax(x, y, cw * M.shape[1], rh * M.shape[0])
    cmap = plt.get_cmap("Reds").copy(); cmap.set_bad(BG)
    ax.imshow(np.ma.masked_invalid(M.to_numpy()), cmap=cmap, vmin=0, vmax=1, aspect="auto",
              interpolation="nearest")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v, n = M.to_numpy()[i, j], N.to_numpy()[i, j]
            if not np.isfinite(v):
                ax.text(j, i, "N/A", ha="center", va="center", fontsize=st.FS_MIN, color=st.INK)
                continue
            ax.text(j, i, f"{100 * v:.0f}", ha="center", va="center", fontsize=st.FS_MIN,
                    color="white" if v > 0.6 else st.INK)
            if n < 10:                                   # too few cells to read as a fraction; marked, not hidden
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=st.INK, lw=0.4, ls=(0, (1, 1))))
    ax.set_yticks(range(len(CORDER)))
    ax.set_yticklabels([f"c{c}" for c in CORDER], fontsize=st.FS_MIN, color=st.INK)
    ax.set_xticks(range(len(PAIRS)))
    ax.set_xticklabels([PSHORT[k] for k, _, _, _ in PAIRS], fontsize=st.FS_MIN, color=st.INK, rotation=90)
    ax.tick_params(length=0, pad=1.2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for i, c in enumerate(CORDER):                        # the state each cluster belongs to, as a colour strip
        ax.add_patch(Rectangle((-0.5 - 0.55, i - 0.5), 0.45, 1, facecolor=SCOL[STATE_MAP[c]], lw=0, clip_on=False))
    return M, N


def panel_matrices(sh, flows, fits, kind, x, y, cell, gx, gy, ncol=4):
    """Seven 18 x 18 matrices. kind 'row' row-normalised, kind 'mass' the transported mass itself."""
    ims, tabs = [], []
    side = cell * len(CLUSTERS)
    for i, (k, _, _, _) in enumerate(PAIRS):
        r, c = divmod(i, ncol)
        ax = sh.ax(x + c * (side + gx), y - r * (side + gy), side, side)
        M = cluster_flow(flows, k).reindex(index=CORDER, columns=CORDER)
        if kind == "row":
            V = M.div(M.sum(1).replace(0, np.nan), axis=0)
            cmap = plt.get_cmap("Blues").copy(); cmap.set_bad(BG)
            im = ax.imshow(np.ma.masked_invalid(V.to_numpy()), cmap=cmap, vmin=0, vmax=1, aspect="auto",
                           interpolation="nearest")
        else:
            V = M
            cmap = plt.get_cmap("Blues").copy()
            im = ax.imshow(V.to_numpy(), cmap=cmap, vmin=0, vmax=float(np.nanmax(V.to_numpy())) or 1.0,
                           aspect="auto", interpolation="nearest")
        ims.append(im)
        ax.set_xticks([]); ax.set_yticks([])
        n = len(CORDER)
        for j, cl in enumerate(CORDER):
            ax.add_patch(Rectangle((-0.5 - 0.9, j - 0.5), 0.8, 1, facecolor=CCOL[cl], lw=0, clip_on=False))
            ax.add_patch(Rectangle((j - 0.5, n - 0.5 + 0.1), 1, 0.8, facecolor=CCOL[cl], lw=0, clip_on=False))
        am = fits[k]["active_mass"]
        extra = "" if kind == "row" else f"\nmax {np.nanmax(V.to_numpy()):.4f}"
        ax.set_title(f"{PSHORT[k]} \u00b7 {'open' if F.gate_open(fits[k]) else 'closed'}\nactive {am:.3f}{extra}",
                     fontsize=st.FS_MIN, color=st.INK, pad=4.0, linespacing=1.3)
        T = M.reset_index(names="source_cluster").melt(id_vars="source_cluster", var_name="target_cluster",
                                                       value_name="mass")
        T["row_share"] = (M.div(M.sum(1).replace(0, np.nan), axis=0)
                          .reset_index(names="source_cluster")
                          .melt(id_vars="source_cluster", var_name="target_cluster", value_name="v").v.to_numpy())
        T["pair"] = k
        tabs.append(T)
    return ims[-1], pd.concat(tabs, ignore_index=True)


def panel_spread(sh, R, x, y, w, h):
    """For every fitted side and every state that holds more than one cluster: the state's own rejected fraction
    (dot) against the range its clusters span (line). A long line is heterogeneity the merge hides."""
    ax = sh.ax(x, y, w, h)
    multi = [st_ for st_ in STATES if sum(STATE_MAP[c] == st_ for c in CLUSTERS) > 1]
    keys = [(k, sd_) for k, _, _, _ in PAIRS for sd_ in ("source", "target")]
    for xi, (k, sd_) in enumerate(keys):
        for si, st_ in enumerate(multi):
            r = R[(R.pair == k) & (R.side == sd_) & (R.state == st_)]
            if r.empty or not np.isfinite(r.cluster_min.iloc[0]):
                continue
            xx = xi + (si - (len(multi) - 1) / 2) * 0.17
            ax.plot([xx, xx], [r.cluster_min.iloc[0], r.cluster_max.iloc[0]], color=SCOL[st_],
                    lw=0.9, solid_capstyle="butt", zorder=2)
            ax.plot([xx], [r.state_rejected_fraction.iloc[0]], marker="o", ms=2.2, color=SCOL[st_],
                    mec="white", mew=0.3, zorder=3)
    ax.set_xticks(range(len(keys)))
    ax.set_xticklabels([f"{PSHORT[k]} {sd_[0]}" for k, sd_ in keys], fontsize=st.FS_MIN, color=st.INK,
                       rotation=90)
    ax.set_ylim(-0.03, 1.03); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"],
                                                                             fontsize=st.FS_TICK)
    ax.set_ylabel("rejected fraction", fontsize=st.FS_AXLAB, labelpad=2)
    ax.set_xlim(-0.6, len(keys) - 0.4)
    ax.tick_params(length=1.5, width=st.LW_AXIS, pad=1.0)
    st.tidy(ax)
    return multi


# --------------------------------------------------------------------------------- comparison of resolutions
def resolution_check(C, flows, S8, S18):
    """What the eight-state aggregation hides, measured on the same coupling at both resolutions."""
    rows = []
    for k, _, _, _ in PAIRS:
        for side in ("source", "target"):
            a = S18[(S18.pair == k) & (S18.side == side) & (S18.cells > 0)]
            b = S8[(S8.pair == k) & (S8.side == side) & (S8.cells > 0)]
            for st_ in STATES:
                cl = a[a.cluster.map(STATE_MAP) == st_]
                if cl.empty:
                    continue
                agg = b[b.state == st_]
                rows.append({"pair": k, "side": side, "state": st_,
                             "clusters": ",".join(f"c{int(c)}" for c in cl.cluster),
                             "state_rejected_fraction": float(agg.rejected_fraction.iloc[0]) if len(agg) else np.nan,
                             "cluster_min": float(cl.rejected_fraction.min()),
                             "cluster_max": float(cl.rejected_fraction.max()),
                             "spread": float(cl.rejected_fraction.max() - cl.rejected_fraction.min()),
                             "cells": int(cl.cells.sum())})
    R = pd.DataFrame(rows)

    dom = []
    for k, _, _, _ in PAIRS:
        M18 = cluster_flow(flows, k).reindex(index=CORDER, columns=CORDER)
        M8 = F.state_flow(flows, k)
        tot = M8.to_numpy().sum()
        for i, si in enumerate(STATES):
            for j, sj in enumerate(STATES):
                m = M8.to_numpy()[i, j]
                if m <= 0:
                    continue
                ci = [c for c in CORDER if STATE_MAP[c] == si]
                cj = [c for c in CORDER if STATE_MAP[c] == sj]
                block = M18.loc[ci, cj].to_numpy()
                dom.append({"pair": k, "source_state": si, "target_state": sj, "mass": m,
                            "share_of_active_mass": m / tot if tot else np.nan,
                            "cluster_pairs_with_mass": int((block > 0).sum()),
                            "largest_single_cluster_pair_share": float(block.max() / m) if m else np.nan})
    D = pd.DataFrame(dom)
    return R, D


# --------------------------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    a = ap.parse_args()
    out = RES / "figures" / "ltl331" / a.version
    out.mkdir(parents=True, exist_ok=True)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)

    C, flows, fits = load()
    assert len(C) == 51726
    C["state"] = C.seurat_clusters.map(STATE_MAP)
    box = F.umap_bounds(C)
    st.apply()
    S18 = side_table(C); S18.to_csv(sd / "S4_side_composition_18clusters.tsv", sep="\t", index=False)
    S8 = F.side_table(C)

    # ---------------- S4
    W, H = 7.09, 9.72
    sh = st.Sheet(W, H)
    r1 = 2.10
    y1 = H - 0.12 - r1
    panel_umap(sh, C, box, 0.20, y1, 2.10, r1)
    sh.panel("a", 0.02, H - 0.12)
    kx = 2.42
    kb = sh.ax(kx, y1 + 0.10, 1.25, 1.95); F.blank(kb); kb.set_xlim(0, 1); kb.set_ylim(0, 1)
    for i, c in enumerate(CORDER):
        kb.scatter([0.05], [0.97 - i * 0.055], s=9, c=[CCOL[c]], linewidths=0)
        kb.text(0.12, 0.97 - i * 0.055, f"c{c}  {STATE_MAP[c]}", va="center", fontsize=st.FS_MIN, color=st.INK)
    F.ttl(sh, 0.20, y1 + r1 + 0.02, "all 18 author clusters on the fixed joint UMAP")

    y2 = y1 - 0.14 - 0.14 - 0.62
    panel_snapshots(sh, C, box, 0.34, y2, 0.62, 0.11)
    sh.panel("b", 0.02, y2 + 0.62 + 0.30)
    F.ttl(sh, 0.18, y2 + 0.62 + 0.30, "one time point at a time, all 18 clusters")

    y3 = y2 - 0.30 - 0.16 - 0.92
    fr = panel_composition(sh, C, 0.60, y3, 6.20, 0.92)
    fr.to_csv(sd / "S4_composition_18clusters.tsv", sep="\t")
    sh.panel("c", 0.02, y3 + 0.92 + 0.14)
    F.ttl(sh, 0.18, y3 + 0.92 + 0.14, "cluster composition per time point, every cluster, no cut-off")

    y4 = y3 - 0.30 - 0.18 - 1.05
    panel_bars18(sh, C, flows, S18, 0.60, y4, 6.20, 1.05)
    sh.panel("d", 0.02, y4 + 1.05 + 0.14)
    F.ttl(sh, 0.18, y4 + 1.05 + 0.14,
          "every fitted side at cluster resolution \u00b7 solid retained, hatched rejected \u00b7 ribbon thickness "
          "is the transported mass, never rescaled")

    y5 = y4 - 0.26 - 0.16 - 18 * 0.072
    Ms, Ns = panel_rejection(sh, S18, "source", 0.70, y5, 0.22, 0.072)
    Mt, Nt = panel_rejection(sh, S18, "target", 3.90, y5, 0.22, 0.072)
    Ms.to_csv(sd / "S4_rejection_source_18clusters.tsv", sep="\t")
    Mt.to_csv(sd / "S4_rejection_target_18clusters.tsv", sep="\t")
    sh.panel("e", 0.02, y5 + 18 * 0.072 + 0.16)
    F.ttl(sh, 0.18, y5 + 18 * 0.072 + 0.16, "rejected % per cluster \u00b7 left source side, right target side "
                                            "\u00b7 N/A where the cluster has no cell, dotted where it has < 10")
    sh.text(3.90, y5 + 18 * 0.072 + 0.04, "target side", fontsize=st.FS_SUB, color=st.INK)
    sh.text(0.70, y5 + 18 * 0.072 + 0.04, "source side", fontsize=st.FS_SUB, color=st.INK)

    R, D = resolution_check(C, flows, S8, S18)
    y6 = y5 - 0.52 - 0.16 - 0.80
    multi = panel_spread(sh, R, 0.62, y6, 5.10, 0.80)
    sh.panel("f", 0.02, y6 + 0.80 + 0.16)
    F.ttl(sh, 0.18, y6 + 0.80 + 0.16,
          "what the eight-state merge hides \u00b7 dot: the state's own rejected fraction \u00b7 line: the range "
          "its clusters span, on the same gate")
    kf = sh.ax(5.90, y6 + 0.10, 1.15, 0.62); F.blank(kf); kf.set_xlim(0, 1); kf.set_ylim(0, 1)
    for i, st_ in enumerate(multi):
        kf.plot([0.06, 0.06], [0.92 - i * 0.22 - 0.05, 0.92 - i * 0.22 + 0.05], color=SCOL[st_], lw=0.9)
        kf.plot([0.06], [0.92 - i * 0.22], marker="o", ms=2.2, color=SCOL[st_], mec="white", mew=0.3)
        kf.text(0.14, 0.92 - i * 0.22, st_, va="center", fontsize=st.FS_MIN, color=st.INK)
    sh.save(out, "FigureS4_ltl331_18clusters", dpi=400)

    # ---------------- S5
    sh2 = st.Sheet(W, H)
    cell = 0.088
    side = cell * 18
    gy = 0.64
    yA = H - 0.12 - 0.34 - side
    im_r, Trow = panel_matrices(sh2, flows, fits, "row", 0.30, yA, cell, 0.22, gy, ncol=4)
    sh2.panel("g", 0.02, H - 0.12)
    F.ttl(sh2, 0.18, H - 0.12, "seven 18 \u00d7 18 correspondence matrices, row-normalised \u00b7 rows source, "
                               "columns target, colour strips give the cluster order")
    cax = sh2.ax(6.76, yA - gy - side + 0.30, 0.038, 0.42)
    cb = plt.colorbar(im_r, cax=cax); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=st.FS_MIN, length=1.5, color=st.RULE, labelcolor=st.INK)
    cb.set_label("share of row", fontsize=st.FS_MIN, labelpad=1, color=st.INK)

    yB = (yA - (side + gy)) - 0.72 - side
    im_m, Tmass = panel_matrices(sh2, flows, fits, "mass", 0.30, yB, cell, 0.22, gy, ncol=4)
    sh2.panel("h", 0.02, yB + side + 0.44)
    F.ttl(sh2, 0.18, yB + side + 0.44,
          "the same seven matrices as transported mass, each on its own scale, the maximum printed above")
    Trow.to_csv(sd / "S5_matrices_18x18.tsv.gz", sep="\t", index=False)
    sh2.save(out, "FigureS5_ltl331_18x18_matrices", dpi=400)

    # ---------------- what the aggregation hides
    R.to_csv(sd / "S6_state_vs_cluster_rejection.tsv", sep="\t", index=False)
    D.to_csv(sd / "S6_state_flow_decomposition.tsv", sep="\t", index=False)
    worst = R.sort_values("spread", ascending=False).head(8)
    conc = D[D.share_of_active_mass > 0.05].sort_values("largest_single_cluster_pair_share", ascending=False)
    json.dump({"version": a.version,
               "clusters": 18, "cells": int(len(C)),
               "widest_within_state_rejection_spread": worst[
                   ["pair", "side", "state", "clusters", "state_rejected_fraction", "cluster_min",
                    "cluster_max", "spread", "cells"]].to_dict("records"),
               "state_flows_over_5pct_of_active_mass_carried_by_one_cluster_pair": conc.head(10)[
                   ["pair", "source_state", "target_state", "share_of_active_mass",
                    "cluster_pairs_with_mass", "largest_single_cluster_pair_share"]].to_dict("records")},
              open(out / "resolution_check.json", "w"), indent=1)
    print("wrote", out)
    print(worst.to_string(index=False))


if __name__ == "__main__":
    main()

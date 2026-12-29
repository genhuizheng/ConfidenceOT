"""Zebrafish untreated arm: Figure 3 with the authors' own fibroblast subtypes, and the complete supplementary set
(user 2026-12-28). Reads the section 6 rerun outputs only: no OT refit, no preprocessing / gate / null / parameter
change, no batch correction, no cell or heart removed. One fixed joint UMAP (10_application_tables.py cells).

Cell-type sets (from the authors' labels, nothing merged that the authors kept apart):
  FIB  the ten labels that name fibroblasts: 'Fibroblasts (cfd|col11a1a|col12a1a|const.|cxcl12a|mpeg1.1|nppc|
       proliferating|spock3)' and 'Valve fibroblasts'. 'Perivascular cells' is kept as its own type, not a fibroblast.
  ALL  all 32 author labels, in a fixed family order, one colour each.
Hearts and libraries: library = orig.ident; heart = the replicate column of 10_application_tables.py. H8a / H8v,
Hr6a / Hr6v, Hr7a / Hr7v are the atrium / ventricle libraries of one heart (author metadata AV); Hr2a / Hr2b are
GSM4817934 'Hr2' and GSM4817935 'Hr2_morecells' of one heart. 18 hearts, 22 libraries.
Mass accounting (UOT marginals are uniform and sum to 1 per side; potentials.npz checked):
  input mass of a group on one side = n_group / N_side
  = retained->retained to fibroblasts + retained->retained to other types + mass with a rejected partner or from a
    rejected cell (row sum on all support minus on retained support) + not transported by the UOT relaxation
    (input minus all-support row sum; negative = more transported than the input).

Usage: python 23_zebrafish_fig3_complete.py --what data|main|global|matrices|alluvial|robust|robust_cells|molecular|technical
           --version V1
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
import matplotlib.lines  # noqa: E402
from matplotlib.patches import Rectangle, FancyArrowPatch, Polygon, Ellipse  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm, to_rgb  # noqa: E402

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("zf22", HERE / "22_zebrafish_fig3_nbt.py")
N22 = importlib.util.module_from_spec(_s); _s.loader.exec_module(N22)
V, Z, st = N22.V, N22.Z, N22.st
RES, AN, OT = Z.RES, Z.AN, Z.OT
PAIRS, TIMES, TLAB, PLAB = Z.PAIRS, Z.TIMES, Z.TLAB, Z.PLAB
RET, REJC, BG = Z.RET, Z.REJC, Z.BG
FS_T, FS_A, FS_K, FS_N = st.FS_TITLE, st.FS_AXLAB, st.FS_TICK, st.FS_ANNOT
SIDES = [(k, s) for k, _, _, _ in PAIRS for s in ("source", "target")]

# ------------------------------------------------------------------------------------------- types, order, colours
FIB = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)",
       "Fibroblasts (const.)", "Fibroblasts (cxcl12a)", "Fibroblasts (cfd)", "Fibroblasts (mpeg1.1)",
       "Fibroblasts (spock3)", "Valve fibroblasts"]
FIB_COL = {"Fibroblasts (col11a1a)": "#C0392B", "Fibroblasts (col12a1a)": "#2C6E9B", "Fibroblasts (nppc)": "#7D3C98",
           "Fibroblasts (proliferating)": "#D4A017", "Fibroblasts (const.)": "#4E8A6B",
           "Fibroblasts (cxcl12a)": "#8FB8A0", "Fibroblasts (cfd)": "#A7C4D9", "Fibroblasts (mpeg1.1)": "#8C564B",
           "Fibroblasts (spock3)": "#9E9AC8", "Valve fibroblasts": "#C9B79C"}
FAMILIES = [  # (family label, family colour, members in order); members get shades of the family colour
    ("Perivascular", "#7F7F3F", ["Perivascular cells"]),
    ("Epicardium", "#B4702A", ["Epicardium (Atrium)", "Epicardium (Ventricle)"]),
    ("Endocardium", "#5B5EA6", ["Endocardium (Atrium)", "Endocardium (Ventricle)", "Endocardium (frzb)"]),
    ("Cardiomyocytes", "#D98C8C", ["Cardiomyocytes (Atrium)", "Cardiomyocytes (Ventricle)",
                                   "Cardiomyocytes (proliferating)", "Cardiomyocytes (ttn.2)"]),
    ("Vessels, SMC", "#9C8F80", ["Bl.ves.EC (apnln)", "Bl.ves.EC (lyve1)", "Bl.ves.EC (plvapb)", "Smooth muscle cells"]),
    ("Immune", "#6F6F6F", ["Macrophages", "Monocytes", "Neutrophils", "T-cells", "B-cells"]),
    ("Myelin", "#1A8C8C", ["Myelin cells"]),
    ("Neuronal, prolif.", "#BDBDBD", ["Neuronal cells", "Proliferating cells"]),
]
ALL = FIB + [m for _, _, ms in FAMILIES for m in ms]
assert len(ALL) == 32 and len(set(ALL)) == 32


def _shade(hexc, i, n):
    r, g, b = to_rgb(hexc)
    if n == 1:
        return (r, g, b)
    f = -0.35 + 0.75 * i / (n - 1)              # darker ... lighter
    if f < 0:
        return (r * (1 + f), g * (1 + f), b * (1 + f))
    return (r + (1 - r) * f, g + (1 - g) * f, b + (1 - b) * f)


COL32 = dict(FIB_COL)
FAM_OF = {g: "Fibroblasts" for g in FIB}
for fam, c, ms in FAMILIES:
    for i, m in enumerate(ms):
        COL32[m] = _shade(c, i, len(ms)); FAM_OF[m] = fam
# main-figure display groups: the ten fibroblast types one by one, Perivascular apart, other families pooled
MAIN_GROUPS = FIB + [fam for fam, _, _ in FAMILIES]
MAIN_COL = dict(FIB_COL, **{fam: c for fam, c, _ in FAMILIES})


def main_group(t):
    return t if t in FIB else FAM_OF[t]


def short(t):
    s = {"Fibroblasts (proliferating)": "prolif. fib.", "Fibroblasts (const.)": "const. fib.",
         "Valve fibroblasts": "valve fib.", "Perivascular cells": "perivascular", "Perivascular": "perivascular",
         "Cardiomyocytes (proliferating)": "CM (prolif.)", "Smooth muscle cells": "smooth muscle"}
    if t in s:
        return s[t]
    for g in ("cfd", "col11a1a", "col12a1a", "cxcl12a", "mpeg1.1", "nppc", "spock3"):
        if t == f"Fibroblasts ({g})":
            return g
    return t.replace("Cardiomyocytes", "CM").replace("Endocardium", "Endocard.").replace("Epicardium", "Epicard.")


GENE_LABELS = {"cfd", "col11a1a", "col12a1a", "cxcl12a", "mpeg1.1", "nppc", "spock3"}


def is_it(t):
    return short(t) in GENE_LABELS


# ----------------------------------------------------------------------------------------------------- loading
def load(full=False):
    hdr = pd.read_csv(AN / "cells.tsv.gz", sep="\t", nrows=0).columns
    keep = [c for c in hdr if not c.startswith(("expr__", "score__HALLMARK"))]
    if full:
        keep += [c for c in hdr if c.startswith(("expr__", "score__HALLMARK"))]
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", usecols=keep, low_memory=False)
    assert len(C) == 140379 and set(C.Cell_type) == set(ALL)
    C["library"] = C["orig.ident"].astype(str)
    C["heart"] = C["replicate"].astype(str)
    C["group"] = C.Cell_type.map(main_group)
    flows = {k: pd.read_csv(OT / u / "flows_Cell_type.tsv", sep="\t") for k, u, _, _ in PAIRS}
    return C, flows


def tside(k, side):
    p = [x for x in PAIRS if x[0] == k][0]
    return p[2] if side == "source" else p[3]


# ------------------------------------------------------------------------------------------------- data tables
def tables(C, flows, out):
    """Every number a figure draws, written before any figure: rejection by type / heart / library, matrices, masses."""
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for k, side in SIDES:
        t = tside(k, side); D = C[C.time == t]
        ret = D[f"retained__{k}__{side}"].astype(bool)
        for (lvl, col) in (("cell_type", "Cell_type"), ("heart", "heart"), ("library", "library")):
            for key, d in D.groupby(col):
                r = ret.loc[d.index]
                rows.append(dict(pair=k, side=side, time=t, level=lvl, key=key, cells=len(d), rejected=int((~r).sum())))
        for (h, g), d in D.groupby(["heart", "Cell_type"]):
            r = ret.loc[d.index]
            rows.append(dict(pair=k, side=side, time=t, level="heart_x_cell_type", key=f"{h}|{g}", cells=len(d),
                             rejected=int((~r).sum())))
        for (lb, g), d in D.groupby(["library", "Cell_type"]):
            r = ret.loc[d.index]
            rows.append(dict(pair=k, side=side, time=t, level="library_x_cell_type", key=f"{lb}|{g}", cells=len(d),
                             rejected=int((~r).sum())))
    R = pd.DataFrame(rows); R["rejected_fraction"] = R.rejected / R.cells
    R.to_csv(out / "rejection_by_type_heart_library.tsv", sep="\t", index=False)
    # 32 x 32 matrices: raw retained->retained mass, share of the pair, row share (NaN = undefined: no retained mass)
    mats = []
    for k, u, src, tgt in PAIRS:
        A = flows[k][flows[k].support == "active"]
        M = A.pivot_table(index="source_group", columns="target_group", values="mass", aggfunc="sum").reindex(
            index=ALL, columns=ALL).fillna(0.0)
        for kind, X in (("mass", M), ("share_of_pair", M / M.values.sum()),
                        ("row_share", M.div(M.sum(1).where(M.sum(1) > 0), axis=0))):
            mats.append(X.assign(pair=k, kind=kind).reset_index().rename(columns={"index": "source_group"}))
    pd.concat(mats).to_csv(out / "correspondence_32x32.tsv", sep="\t", index=False)
    # mass accounting per author type, pair, side
    acc = []
    for k, u, src, tgt in PAIRS:
        A = flows[k][flows[k].support == "active"]
        for side, t in (("source", src), ("target", tgt)):
            D = C[C.time == t]; N = len(D)
            own, other = ("source_group", "target_group") if side == "source" else ("target_group", "source_group")
            for g, d in D.groupby("Cell_type"):
                a = A[A[own] == g]
                to_fib = a[a[other].isin(FIB)].mass.sum(); to_oth = a[~a[other].isin(FIB)].mass.sum()
                m_all = d[f"mass_all__{k}__{side}"].sum(); m_act = d[f"mass_active__{k}__{side}"].sum()
                acc.append(dict(pair=k, side=side, time=t, cell_type=g, cells=len(d), input=len(d) / N, all=m_all,
                                active=m_act, active_from_flows=to_fib + to_oth, rr_fibroblast=to_fib, rr_other=to_oth,
                                with_rejected=m_all - m_act, not_transported=len(d) / N - m_all,
                                retained_cells=int(d[f"retained__{k}__{side}"].astype(bool).sum())))
    M = pd.DataFrame(acc)
    M["flows_vs_cells_abs_diff"] = (M.active - M.active_from_flows).abs()
    M.to_csv(out / "mass_accounting_by_type.tsv", sep="\t", index=False)
    print("mass accounting: max |active(cells) - active(flows)| =", M.flows_vs_cells_abs_diff.max(),
          "; min not_transported share", round(float((M.not_transported / M.input).min()), 3),
          "; max", round(float((M.not_transported / M.input).max()), 3))
    comp = C.groupby(["time", "Cell_type"]).size().unstack(fill_value=0).reindex(index=TIMES, columns=ALL).fillna(0)
    comp.to_csv(out / "composition_32_types.tsv", sep="\t")
    hl = C.groupby(["time", "heart", "library"]).size().rename("cells").reset_index()
    hl.to_csv(out / "hearts_libraries.tsv", sep="\t", index=False)
    return R, M



# ======================================================================================================== helpers
def lab_axis(ax, labels, types, axis="y", rot=0, fs=FS_N):
    if axis == "y":
        ax.set_yticks(range(len(labels))); tl = ax.set_yticklabels(labels, fontsize=fs)
    else:
        ax.set_xticks(range(len(labels))); tl = ax.set_xticklabels(labels, fontsize=fs, rotation=rot)
    for t, g in zip(tl, types):
        if is_it(g):
            t.set_fontstyle("italic")


def noframe(ax):
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0, pad=1.5)


def fig_rect(sh, x, y, w, h, **kw):
    sh.fig.patches.append(Rectangle((x / sh.W, y / sh.H), w / sh.W, h / sh.H, transform=sh.fig.transFigure,
                                    figure=sh.fig, **kw))


def legend_col(sh, x, ytop, items, step=None, fs=st.FS_LEGEND, r=0.024):
    step = step or st.leading(fs) * 1.45
    for i, (c, t, ital) in enumerate(items):
        yy = ytop - i * step
        sh.fig.patches.append(N22.fig_circle(sh, x + 0.03, yy, r, fc=c, lw=0))
        sh.text(x + 0.09, yy, t, fontsize=fs, color=st.INK, va="center", fontstyle="italic" if ital else "normal")
    return ytop - (len(items) - 1) * step


def alluvial(ax, C, flows, R, types, cols, bw=0.075, gap=0.045, num=True, band_alpha=0.40):
    """Stacked bars over the cells of `types` per time point (left: target of the previous pair, right: source of the
    next); bands = retained->retained mass between two drawn types, each end = that mass / ALL retained->retained mass
    leaving (source) or entering (target) the type, times the type's retained share of the bar."""
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    Rt = R[R.level == "cell_type"]

    def bar(x0, k, side):
        g = Rt[(Rt.pair == k) & (Rt.side == side)].set_index("key").reindex(types).fillna(0)
        n = g.cells.sum()
        share, ret = (g.cells / n).to_numpy(), ((g.cells - g.rejected) / n).to_numpy()
        y0 = np.concatenate([[0], np.cumsum(share)])[:-1]
        for i, t in enumerate(types):
            if share[i] <= 0:
                continue
            ax.add_patch(Rectangle((x0, y0[i]), bw, ret[i], facecolor=cols[t], lw=0))
            ax.add_patch(Rectangle((x0, y0[i] + ret[i]), bw, share[i] - ret[i], facecolor=V.tint(_hex(cols[t])),
                                   edgecolor=cols[t], hatch="//////", lw=0))
        if num:
            ax.text(x0 + (bw if side == "target" else 0), -0.02, f"{100 * (1 - ret.sum()):.0f}%",
                    ha="right" if side == "target" else "left", va="bottom", fontsize=FS_N, color=st.INK)
        return y0, ret

    for ki, (k, u, src, tgt) in enumerate(PAIRS):
        xs_, xt_ = ki + gap / 2, ki + 1 - gap / 2 - bw
        ys, rs = bar(xs_, k, "source"); yt, rt = bar(xt_, k, "target")
        A = flows[k][flows[k].support == "active"]
        Mall = A.pivot_table(index="source_group", columns="target_group", values="mass", aggfunc="sum").reindex(
            index=ALL, columns=ALL).fillna(0)
        rowtot, coltot = Mall.sum(1).reindex(types).to_numpy(), Mall.sum(0).reindex(types).to_numpy()
        M = Mall.reindex(index=types, columns=types).to_numpy()
        with np.errstate(invalid="ignore", divide="ignore"):
            Rn = np.nan_to_num(M / rowtot[:, None]); Cn = np.nan_to_num(M / coltot[None, :])
        o_s, o_t = ys.copy(), yt.copy()
        xl, xr = xs_ + bw, xt_
        xx = np.linspace(xl, xr, 40); ww = (1 - np.cos(np.pi * (xx - xl) / (xr - xl))) / 2
        for i, t in enumerate(types):
            for j in range(len(types)):
                ha, hb = rs[i] * Rn[i, j], rt[j] * Cn[i, j]
                if ha <= 0 and hb <= 0:
                    continue
                top = o_s[i] + (o_t[j] - o_s[i]) * ww
                bot = o_s[i] + ha + (o_t[j] + hb - o_s[i] - ha) * ww
                o_s[i] += ha; o_t[j] += hb
                ax.add_patch(Polygon(np.c_[np.r_[xx, xx[::-1]], np.r_[top, bot[::-1]]], closed=True,
                                     facecolor=cols[t], alpha=band_alpha, lw=0))
    plt.rcParams["hatch.linewidth"] = hl
    ax.set_xlim(-0.05, 3.05); ax.set_ylim(1.0, -0.10)
    ax.set_xticks(range(4)); ax.set_xticklabels([TLAB[t] for t in TIMES])
    ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"])
    ax.spines["left"].set_bounds(0, 1)
    st.tidy(ax)


def _hex(c):
    if isinstance(c, str):
        return c
    return "#%02X%02X%02X" % tuple(int(round(255 * v)) for v in c)


def rejection_heatmap(ax, R, types, level="cell_type", cmap=None, fs=FS_N, nmin=10, show_n=False):
    Rt = R[R.level == level]
    M = np.full((len(types), 6), np.nan); Nn = np.zeros((len(types), 6))
    for j, (k, s) in enumerate(SIDES):
        g = Rt[(Rt.pair == k) & (Rt.side == s)].set_index("key")
        for i, t in enumerate(types):
            if t in g.index:
                M[i, j] = g.loc[t, "rejected_fraction"]; Nn[i, j] = g.loc[t, "cells"]
    ax.imshow(np.ma.masked_invalid(M), cmap=cmap or V.REJ_CMAP, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    for i in range(len(types)):
        for j in range(6):
            v, n = M[i, j], Nn[i, j]
            if np.isnan(v):
                ax.text(j, i, "N/A", ha="center", va="center", fontsize=st.FS_MIN, color=st.INK)
                continue
            if n < nmin:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, hatch="////", ec=st.NEUTRAL, lw=0))
            ax.text(j, i, f"{v * 100:.0f}" + (f" ({int(n)})" if show_n else ""), ha="center", va="center",
                    fontsize=fs, color="white" if v > 0.55 else st.INK)
    plt.rcParams["hatch.linewidth"] = hl
    ax.set_xticks(range(6))
    ax.set_xticklabels([f"{TLAB[tside(k, s)]}\n{'src' if s == 'source' else 'tgt'}" for k, s in SIDES], fontsize=fs)
    noframe(ax)
    for j in (1.5, 3.5):
        ax.axvline(j, color="white", lw=1.6)
    return M, Nn


ACC_PARTS = [("rr_fibroblast", "retained\u2192retained, fibroblasts"), ("rr_other", "retained\u2192retained, other types"),
             ("with_rejected", "involves a rejected cell"), ("not_transported", "not transported (UOT)")]
ACC_COL = {"rr_fibroblast": "#2C6E9B", "rr_other": "#9FB7CC", "with_rejected": REJC, "not_transported": "#D9D9D9"}


def accounting_bars(ax, Macc, types, side="source", w=0.8):
    """Per type and pair, the type's input mass split into the four parts (share of its input mass)."""
    for j, (k, _, _, _) in enumerate(PAIRS):
        d = Macc[(Macc.pair == k) & (Macc.side == side)].set_index("cell_type")
        for i, t in enumerate(types):
            if t not in d.index:
                ax.text(j, i, "N/A", ha="center", va="center", fontsize=st.FS_MIN, color=st.INK); continue
            r = d.loc[t]; left = j - w / 2
            for p, _ in ACC_PARTS:
                v = max(r[p] / r["input"], 0.0) * w
                ax.add_patch(Rectangle((left, i - 0.36), v, 0.72, fc=ACC_COL[p], lw=0)); left += v
    ax.set_xlim(-0.55, 2.55); ax.set_ylim(len(types) - 0.5, -0.5)
    ax.set_xticks(range(3)); ax.set_xticklabels([PLAB[k].replace(" dpi", "") for k, _, _, _ in PAIRS], fontsize=FS_N)
    ax.set_yticks([]); noframe(ax)


# ========================================================================================================== main
def fig_main(C, flows, R, Macc, out):
    import importlib
    gsea = pd.read_csv(AN / "gsea_hallmark.tsv.gz", sep="\t"); pb = pd.read_csv(AN / "deg_pseudobulk.tsv.gz", sep="\t")
    st.apply()
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    top = H - 0.10
    # a ----------------------------------------------------------------------------------------------------
    sh.panel("a", N22.LETTER_X, top)
    N22.panel_a(sh, C, 0.20, top - 2.42, 1.18, 2.36)
    # b: joint UMAP, composition per time point, one key -----------------------------------------------------
    sh.panel("b", 1.44, top)
    N22.title(sh, 1.62, top - 0.17, "Joint UMAP, 140,379 cells")
    ax = sh.ax(1.50, top - 2.30, 2.10, 2.10); N22.umap_off(ax)
    D = C.iloc[np.random.default_rng(0).permutation(len(C))]
    Z.scatter(ax, D.umap1.values, D.umap2.values, D.group.map(MAIN_COL).values, s=0.14)
    ax.set_aspect("equal", adjustable="datalim")
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    N22.umap_glyph(ax, x0 + 0.02 * (x1 - x0), y0 + 0.03 * (y1 - y0), 0.12 * (x1 - x0))
    axc = sh.ax(3.72, top - 2.20, 0.42, 1.85)
    comp = C.groupby(["time", "group"]).size().unstack(fill_value=0).reindex(index=TIMES, columns=MAIN_GROUPS).fillna(0)
    comp = comp.div(comp.sum(1), axis=0)
    for i, t in enumerate(TIMES):
        b = 0.0
        for g in MAIN_GROUPS:
            axc.bar(i, comp.loc[t, g], bottom=b, width=0.78, color=MAIN_COL[g], lw=0); b += comp.loc[t, g]
    axc.set_ylim(1, 0); axc.set_xlim(-0.6, 3.6)
    axc.set_xticks(range(4)); axc.set_xticklabels([TLAB[t].replace(" dpi", "") for t in TIMES], fontsize=FS_N)
    axc.set_yticks([0, 0.5, 1]); axc.set_yticklabels(["0", "0.5", "1"], fontsize=FS_N)
    axc.set_xlabel("dpi", fontsize=FS_N, labelpad=1); st.tidy(axc)
    axc.set_title("fraction", fontsize=FS_N, color=st.INK, pad=2)
    items = [(MAIN_COL[g], short(g), is_it(g)) for g in MAIN_GROUPS]
    ybot = legend_col(sh, 4.32, top - 0.26, items, step=0.122)
    yb0, yb1 = top - 0.26 + 0.04, top - 0.26 - 9 * 0.122 - 0.04
    bx = 4.32 + 0.66
    sh.fig.add_artist(matplotlib.lines.Line2D([bx / W, (bx + 0.04) / W, (bx + 0.04) / W, bx / W],
                                              [yb0 / H, yb0 / H, yb1 / H, yb1 / H], lw=0.5, color=st.INK))
    sh.text(bx + 0.08, (yb0 + yb1) / 2, "fibroblasts", rotation=90, ha="left", va="center", fontsize=st.FS_LEGEND)
    # c ----------------------------------------------------------------------------------------------------
    sh.panel("c", 5.20, top)
    N22.panel_c(sh, C, 5.70, top - 2.36, 0.64, 0.04, 0.14)
    N22.dot_key(sh, 5.62, top - 2.62, [(RET, "retained"), (REJC, "rejected"), (BG, "other cells")], step=0.56)
    # d alluvial over fibroblasts ---------------------------------------------------------------------------
    y2 = top - 4.15
    sh.panel("d", N22.LETTER_X, y2 + 1.42)
    N22.title(sh, 0.24, y2 + 1.25, "Fibroblast subtypes over time")
    axd = sh.ax(0.60, y2 + 0.08, 2.42, 1.08)
    alluvial(axd, C, flows, R, FIB, FIB_COL)
    axd.set_ylabel("fraction of fibroblasts", fontsize=FS_A, labelpad=2)
    N22.hatch_key(sh, 1.85, y2 + 1.31)
    # subtype key for d (user 2026-12-29: d is shown on its own in the deck, so it carries its own key)
    legend_col(sh, 3.08, y2 + 1.10, [(FIB_COL[g], short(g), is_it(g)) for g in FIB], step=0.112, fs=st.FS_LEGEND)
    # e rejection, f mass accounting (rows shared) ------------------------------------------------------------
    sh.panel("e", 3.68, y2 + 1.42)
    N22.title(sh, 3.88, y2 + 1.25, "Rejected (%)")
    rh = 0.104
    axe = sh.ax(4.42, y2 + 0.10, 0.21 * 6, rh * len(FIB))
    rejection_heatmap(axe, R, FIB, fs=FS_N)
    lab_axis(axe, [short(g) for g in FIB], FIB, "y", fs=FS_N)
    sh.panel("f", 5.80, y2 + 1.42)
    N22.title(sh, 6.00, y2 + 1.25, "Mass of each subtype")
    axf = sh.ax(5.86, y2 + 0.10, 1.28, rh * len(FIB))
    accounting_bars(axf, Macc, FIB)
    for i, (p, lab) in enumerate(ACC_PARTS):
        fig_rect(sh, 3.80 + (i % 2) * 1.70, y2 - 0.30 - (i // 2) * 0.12, 0.08, 0.07, fc=ACC_COL[p], lw=0)
        sh.text(3.92 + (i % 2) * 1.70, y2 - 0.265 - (i // 2) * 0.12, lab, fontsize=st.FS_LEGEND, va="center")
    # g correspondence matrices with non-fibroblast targets ---------------------------------------------------
    y3 = y2 - 2.30
    sh.panel("g", N22.LETTER_X, y3 + 1.80)
    N22.title(sh, 0.24, y3 + 1.63, "Retained\u2192retained coupling mass of each fibroblast subtype, by target (rows sum to 1)")
    cw, rh3 = 0.086, 0.085
    xx = 0.95
    for i, (k, u, src, tgt) in enumerate(PAIRS):
        A = flows[k][flows[k].support == "active"].copy(); A["tg"] = A.target_group.map(main_group)
        M = A.pivot_table(index="source_group", columns="tg", values="mass", aggfunc="sum").reindex(
            index=FIB, columns=MAIN_GROUPS).fillna(0)
        S = M.div(M.sum(1).where(M.sum(1) > 0), axis=0)
        ax = sh.ax(xx, y3 + 0.62, cw * len(MAIN_GROUPS), rh3 * len(FIB))
        im = ax.imshow(np.ma.masked_invalid(S.values), cmap=Z.CMAP, vmin=0, vmax=1, aspect="auto",
                       interpolation="nearest")
        for r_ in np.where(S.isna().all(1))[0]:
            ax.text(len(MAIN_GROUPS) / 2, r_, "N/A (no retained cells)", ha="center", va="center", fontsize=st.FS_MIN)
        lab_axis(ax, [short(g) for g in MAIN_GROUPS], MAIN_GROUPS, "x", rot=90)
        if i == 0:
            lab_axis(ax, [short(g) for g in FIB], FIB, "y", fs=FS_N)
        else:
            ax.set_yticks([])
        noframe(ax); ax.axvline(len(FIB) - 0.5, color="white", lw=1.4)
        ax.set_title(PLAB[k], fontsize=FS_A, color=st.INK, pad=2)
        xx += cw * len(MAIN_GROUPS) + 0.10
    cax = sh.ax(xx + 0.02, y3 + 0.65, 0.05, 0.62)
    cb = plt.colorbar(im, cax=cax); cb.outline.set_visible(False); cb.set_ticks([0, 0.5, 1])
    cb.ax.tick_params(length=1.5); cb.set_label("share of row", fontsize=FS_N, labelpad=1)
    # h-l focal col12a1a ------------------------------------------------------------------------------------
    y4 = y3 - 1.38
    Cfull = C
    box = Z.bbox_of(Cfull, (Cfull.time == "7dpi") & (Cfull.Cell_type == V.FOCUS), pad=0.5, q=(0.02, 0.98))
    sh.panel("h", N22.LETTER_X, y4 + 1.30)
    N22.title_it(sh, 0.24, y4 + 1.13, "col12a1a", " fibroblasts, 7 dpi")
    N22.panel_g(sh, Cfull, box, 0.40, y4 + 0.14, 0.86, 0.08)
    up, dn, _ = V.marker_genes(pb, Cfull); genes = up + dn
    sh.panel("i", 2.80, y4 + 1.30)
    N22.panel_h(sh, Cfull, box, genes, 3.02, y4 + 0.28, 0.86, 0.07)
    N22.ramp_key(sh, 3.20, y4 + 0.13)
    y5 = 0.30
    sh.panel("j", N22.LETTER_X, y5 + 1.50)
    n, nu, nd = N22.panel_i(sh, pb, genes, 0.50, y5 + 0.22, 1.85, 1.02)
    N22.title(sh, 0.24, y5 + 1.33, f"Rejected vs retained, {n} hearts")
    sh.panel("k", 2.62, y5 + 1.50)
    N22.title(sh, 2.82, y5 + 1.33, "Hallmark GSEA, heart level")
    terms, _ = N22.panel_j(sh, gsea, 3.90, y5 + 0.12, 0.36, 0.070)
    N22.gsea_key(sh, 2.82, y5 - 0.08)
    sh.panel("l", 4.82, y5 + 1.50)
    a_ = gsea[(gsea.pair == V.CON_SRC[0]) & (gsea.side == V.CON_SRC[1]) & (gsea.value == V.FOCUS) &
              (gsea.level == "replicates")].set_index("Term")
    pos = list(a_[a_.fdr < 0.05].sort_values("NES", ascending=False).index[:2])
    neg = list(a_[a_.fdr < 0.05].sort_values("NES").index[:2])
    hearts, PS = N22.panel_k(sh, Cfull, pos + neg, 5.38, y5 + 0.26, 1.70, 0.92)
    N22.title(sh, 5.02, y5 + 1.33, f"Program scores per heart ({len(hearts)})")
    sh.save(out, "Figure3_zebrafish", dpi=400)


# ============================================================================================ supplementary: global
def type_labels(ax, types, axis="y", fs=FS_N, rot=0):
    """Author labels verbatim (upright; a tick label cannot mix italic and roman)."""
    if axis == "y":
        ax.set_yticks(range(len(types))); ax.set_yticklabels(types, fontsize=fs)
    else:
        ax.set_xticks(range(len(types))); ax.set_xticklabels(types, fontsize=fs, rotation=rot)


def fig_global(C, flows, R, Macc, out):
    st.apply()
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    top = H - 0.10
    comp = C.groupby(["time", "Cell_type"]).size().unstack(fill_value=0).reindex(index=TIMES, columns=ALL).fillna(0)
    # a composition bars
    sh.panel("a", 0.02, top)
    N22.title(sh, 0.24, top - 0.17, "Composition, all 32 author cell types")
    ax = sh.ax(0.75, top - 1.45, 3.10, 1.10)
    frac = comp.div(comp.sum(1), axis=0)
    for i, t in enumerate(TIMES):
        left = 0.0
        for g in ALL:
            ax.barh(i, frac.loc[t, g], left=left, height=0.72, color=COL32[g], lw=0); left += frac.loc[t, g]
    ax.set_yticks(range(4)); ax.set_yticklabels([f"{TLAB[t]} ({int(comp.loc[t].sum()):,})" for t in TIMES])
    ax.invert_yaxis(); ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xlabel("fraction of cells", fontsize=FS_A)
    st.tidy(ax)
    items = [(COL32[g], g, False) for g in ALL]
    for c_ in range(3):
        legend_col(sh, 4.05 + c_ * 1.05, top - 0.30, items[c_ * 11:(c_ + 1) * 11], step=0.112, fs=st.FS_MIN)
    # b counts, c source rejection, d target rejection (rows shared)
    rh = 0.185
    y0 = 0.50; hh = rh * len(ALL)
    sh.panel("b", 0.02, y0 + hh + 0.62)
    N22.title(sh, 0.24, y0 + hh + 0.45, "Cells per type and time point")
    axb = sh.ax(1.95, y0, 0.36 * 4, hh)
    Cn = comp.T.reindex(ALL).values
    axb.imshow(np.log10(Cn + 1), cmap=LinearSegmentedColormap.from_list("cnt", ["#FFFFFF", "#7F8C99"]), aspect="auto",
               vmin=0, vmax=np.log10(Cn.max() + 1), interpolation="nearest")
    for i in range(len(ALL)):
        for j in range(4):
            axb.text(j, i, f"{int(Cn[i, j]):,}" if Cn[i, j] > 0 else "0", ha="center", va="center", fontsize=st.FS_MIN)
    type_labels(axb, ALL, "y", fs=FS_N)
    axb.set_xticks(range(4)); axb.set_xticklabels([TLAB[t] for t in TIMES], fontsize=FS_N); axb.xaxis.tick_top()
    noframe(axb)
    Rt = R[R.level == "cell_type"]
    for pn, (letter, side, x0) in enumerate((("c", "source", 3.75), ("d", "target", 5.55))):
        sides = [(k, s) for k, s in SIDES if s == side]
        sh.panel(letter, x0 - 0.30, y0 + hh + 0.62)
        N22.title(sh, x0 - 0.10, y0 + hh + 0.45, f"Rejected (%), {side} side")
        ax = sh.ax(x0, y0, 0.48 * 3, hh)
        M = np.full((len(ALL), 3), np.nan); Nn = np.zeros((len(ALL), 3))
        for j, (k, s) in enumerate(sides):
            g = Rt[(Rt.pair == k) & (Rt.side == s)].set_index("key")
            for i, t in enumerate(ALL):
                if t in g.index:
                    M[i, j] = g.loc[t, "rejected_fraction"]; Nn[i, j] = g.loc[t, "cells"]
        ax.imshow(np.ma.masked_invalid(M), cmap=V.REJ_CMAP, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
        hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
        for i in range(len(ALL)):
            for j in range(3):
                if np.isnan(M[i, j]):
                    ax.text(j, i, "N/A", ha="center", va="center", fontsize=st.FS_MIN); continue
                if Nn[i, j] < 10:
                    ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, hatch="////", ec=st.NEUTRAL, lw=0))
                ax.text(j, i, f"{100 * M[i, j]:.0f}", ha="center", va="center", fontsize=st.FS_MIN,
                        color="white" if M[i, j] > 0.55 else st.INK)
        plt.rcParams["hatch.linewidth"] = hl
        ax.set_yticks([]); ax.set_xticks(range(3))
        ax.set_xticklabels([f"{TLAB[tside(k, s)]}\n{PLAB[k]}" for k, s in sides], fontsize=st.FS_MIN)
        ax.xaxis.tick_top(); noframe(ax)
    # keys
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    fig_rect(sh, 3.75, 0.18, 0.10, 0.08, fill=False, hatch="////", ec=st.NEUTRAL, lw=0)
    plt.rcParams["hatch.linewidth"] = hl
    sh.text(3.90, 0.22, "fewer than 10 cells;  N/A: no cells", fontsize=st.FS_LEGEND, va="center")
    sh.save(out, "FigS_zebrafish_all_types_rejection", dpi=400)


def fig_matrices(C, flows, R, Macc, out):
    cm_raw = LinearSegmentedColormap.from_list("raw", ["#E8EEF4", "#9FB7CC", "#2C6E9B", "#12304A"])
    ncell = C.groupby(["time", "Cell_type"]).size()
    allpos = []
    for k, _, _, _ in PAIRS:
        A = flows[k][flows[k].support == "active"]; tot = A.mass.sum()
        v = A.groupby(["source_group", "target_group"]).mass.sum().values / tot
        allpos.append(v[v > 0])
    allpos = np.concatenate(allpos)
    raw_norm = LogNorm(vmin=max(allpos.min(), 1e-7), vmax=allpos.max())
    for kind in ("raw", "row"):
        st.apply()
        W, H = 7.20, 9.70
        sh = st.Sheet(W, H)
        s_ = 0.085 * 32
        pos = [(1.30, H - 0.45 - s_), (4.15, H - 0.45 - s_), (1.30, H - 0.45 - 2 * s_ - 1.45)]
        for r_, (k, u, src, tgt) in enumerate(PAIRS):
            A = flows[k][flows[k].support == "active"]
            M = A.pivot_table(index="source_group", columns="target_group", values="mass", aggfunc="sum").reindex(
                index=ALL, columns=ALL).fillna(0.0)
            nos = [i for i, t in enumerate(ALL) if ncell.get((src, t), 0) == 0]
            not_ = [j for j, t in enumerate(ALL) if ncell.get((tgt, t), 0) == 0]
            x, y = pos[r_]
            ax = sh.ax(x, y, s_, s_)
            if kind == "raw":
                P = (M / M.values.sum()).values; posv = P[P > 0]
                im = ax.imshow(np.ma.masked_where(P <= 0, P), cmap=cm_raw, norm=raw_norm, aspect="auto",
                               interpolation="nearest")
                ttl = "share of the pair's retained\u2192retained mass"
            else:
                Rw = M.div(M.sum(1).where(M.sum(1) > 0), axis=0).values
                im = ax.imshow(np.ma.masked_invalid(Rw), cmap=Z.CMAP, vmin=0, vmax=1, aspect="auto",
                               interpolation="nearest")
                for i in np.where(np.isnan(Rw).all(1))[0]:
                    if i not in nos:
                        ax.add_patch(Rectangle((-0.5, i - 0.5), 32, 1, fc="#EDEDED", lw=0))
                ttl = "share of the source row"
            for i in nos:
                ax.add_patch(Rectangle((-0.5, i - 0.5), 32, 1, fc="#C8C8C8", lw=0))
                ax.text(15.5, i, "N/A: no cells", ha="center", va="center", fontsize=st.FS_MIN)
            for j in not_:
                ax.add_patch(Rectangle((j - 0.5, -0.5), 1, 32, fc="#C8C8C8", lw=0))
            for b in (9.5, 10.5):
                ax.axhline(b, color="#FFFFFF", lw=0.6); ax.axvline(b, color="#FFFFFF", lw=0.6)
            type_labels(ax, ALL, "y", fs=st.FS_MIN) if x < 2 else ax.set_yticks([])
            type_labels(ax, ALL, "x", fs=st.FS_MIN, rot=90)
            noframe(ax)
            ax.set_title(f"{PLAB[k]}", fontsize=FS_A, color=st.INK, pad=2)
            sh.panel("abc"[r_], x - (1.25 if x < 2 else 0.25), y + s_ + 0.30)

        # key in the fourth slot
        kx, ky = 4.20, H - 0.45 - 2 * s_ - 1.45 + s_ - 0.2
        cax = sh.ax(kx, ky - 2.05, 1.6, 0.07)
        cb = plt.colorbar(im, cax=cax, orientation="horizontal"); cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=st.FS_MIN, length=1.2)
        cb.set_label(ttl + "\n(one scale for the three pairs)", fontsize=st.FS_MIN, linespacing=1.2)
        rows = [("#C8C8C8", "no cells of the type at that time (N/A)")]
        rows += [("#FFFFFF", "zero retained\u2192retained mass")] if kind == "raw" else [
            ("#EDEDED", "cells, but none retained (undefined)")]
        for i, (c, t) in enumerate(rows):
            fig_rect(sh, kx, ky - i * 0.16, 0.12, 0.09, fc=c, ec=st.INK, lw=0.3)
            sh.text(kx + 0.18, ky - i * 0.16 + 0.045, t, fontsize=st.FS_LEGEND, va="center")
        sh.text(kx, ky - 0.42, "rows: source type; columns: target type;\nwhite lines: fibroblasts | perivascular | rest",
                fontsize=st.FS_LEGEND, va="top", linespacing=1.3)
        sh.save(out, f"FigS_zebrafish_correspondence_32x32_{kind}", dpi=400)


def fig_alluvial(C, flows, R, Macc, out):
    st.apply()
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    sh.panel("a", 0.02, H - 0.10)
    N22.title(sh, 0.24, H - 0.27, "All 32 author cell types over time")
    ax = sh.ax(0.70, 0.55, 4.55, 8.85)
    alluvial(ax, C, flows, R, ALL, COL32, bw=0.06, gap=0.04, band_alpha=0.45)
    ax.set_ylim(1.0, -0.025)
    ax.set_ylabel("fraction of the time point's cells", fontsize=FS_A, labelpad=2)
    items = [(COL32[g], g, False) for g in ALL]
    legend_col(sh, 5.45, H - 0.70, items, step=0.25, fs=st.FS_LEGEND, r=0.03)
    N22.hatch_key(sh, 5.45, 0.75)
    sh.save(out, "FigS_zebrafish_all_types_alluvial", dpi=400)


# ======================================================================================== supplementary: robustness
def _palette(n):
    base = plt.get_cmap("tab20").colors + plt.get_cmap("tab20b").colors
    return [base[i % len(base)] for i in range(n)]


def heart_order(C):
    o = C.groupby(["time", "heart"]).size().reset_index()
    o["t"] = o.time.map({t: i for i, t in enumerate(TIMES)})
    return list(o.sort_values(["t", "heart"]).heart)


def lib_order(C):
    o = C.groupby(["time", "library"]).size().reset_index()
    o["t"] = o.time.map({t: i for i, t in enumerate(TIMES)})
    return list(o.sort_values(["t", "library"]).library)


def dot_strip(ax, R, level, keys_of_side, focal=None, col=None):
    """x = pair-side, one dot per heart / library (size ~ cells), pooled value as a bar."""
    sub = R[R.level == level]
    for j, (k, s) in enumerate(SIDES):
        d = sub[(sub.pair == k) & (sub.side == s)]
        if focal is not None:
            d = d[d.key.str.endswith("|" + focal)]
        if d.empty:
            continue
        pooled = d.rejected.sum() / d.cells.sum()
        ax.plot([j - 0.32, j + 0.32], [pooled, pooled], color=st.INK, lw=0.9, zorder=1)
        xs = j + np.linspace(-0.22, 0.22, len(d)) if len(d) > 1 else [j]
        for xx, r in zip(xs, d.itertuples()):
            key = r.key.split("|")[0]
            ax.scatter(xx, r.rejected_fraction, s=4 + 18 * np.sqrt(r.cells / d.cells.max()),
                       c=[col[key]] if col else [RET], lw=0, zorder=2)
            if focal is not None and r.cells < 10:
                ax.text(xx, r.rejected_fraction + 0.04, f"{r.cells}", ha="center", fontsize=st.FS_MIN, color=st.INK)
    ax.set_xticks(range(6))
    ax.set_xticklabels([f"{TLAB[tside(k, s)]}\n{'src' if s == 'source' else 'tgt'}" for k, s in SIDES], fontsize=FS_N)
    ax.set_ylim(-0.03, 1.05); ax.set_yticks([0, 0.5, 1]); st.tidy(ax)
    for j in (1.5, 3.5):
        ax.axvline(j, **st.REF_KW)


def fig_robust(C, flows, R, Macc, out):
    st.apply()
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    hearts = heart_order(C); libs = lib_order(C)
    hcol = dict(zip(hearts, _palette(len(hearts)))); lcol = dict(zip(libs, _palette(len(libs))))
    top = H - 0.10
    # a / b UMAP by heart, by library
    for i, (letter, key, cols, order, ttl) in enumerate((("a", "heart", hcol, hearts, "hearts (18)"),
                                                         ("b", "library", lcol, libs, "libraries (22)"))):
        x0 = 0.25 + i * 3.6
        sh.panel(letter, x0 - 0.23, top)
        N22.title(sh, x0, top - 0.17, f"Joint UMAP by {ttl}")
        ax = sh.ax(x0, top - 2.20, 1.95, 1.95); N22.umap_off(ax)
        D = C.iloc[np.random.default_rng(1).permutation(len(C))]
        Z.scatter(ax, D.umap1.values, D.umap2.values, [cols[v] for v in D[key]], s=0.10)
        ax.set_aspect("equal", adjustable="datalim")
        items = []
        for v in order:
            t = C.loc[C[key] == v, "time"].iloc[0]
            items.append((cols[v], f"{v} ({TLAB[t]})", False))
        n1 = (len(items) + 1) // 2
        legend_col(sh, x0 + 2.02, top - 0.35, items[:n1], step=0.155, fs=st.FS_MIN, r=0.022)
        legend_col(sh, x0 + 2.75, top - 0.35, items[n1:], step=0.155, fs=st.FS_MIN, r=0.022)
    # c composition per heart (main display groups)
    y = top - 4.05
    sh.panel("c", 0.02, y + 1.62)
    N22.title(sh, 0.25, y + 1.45, "Composition per heart")
    ax = sh.ax(0.55, y + 0.35, 6.55, 1.05)
    comp = C.groupby(["heart", "group"]).size().unstack(fill_value=0).reindex(index=hearts, columns=MAIN_GROUPS).fillna(0)
    comp = comp.div(comp.sum(1), axis=0)
    for i, h in enumerate(hearts):
        b = 0.0
        for g in MAIN_GROUPS:
            ax.bar(i, comp.loc[h, g], bottom=b, width=0.8, color=MAIN_COL[g], lw=0); b += comp.loc[h, g]
    ncel = C.groupby("heart").size()
    ax.set_xticks(range(len(hearts)))
    ax.set_xticklabels([f"{h}\n{TLAB[C.loc[C.heart == h, 'time'].iloc[0]]}\n{ncel[h]:,}" for h in hearts], fontsize=st.FS_MIN)
    ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1]); ax.set_ylabel("fraction", fontsize=FS_A); st.tidy(ax)
    for i, g in enumerate(MAIN_GROUPS):
        r_, c_ = divmod(i, 9)
        sh.fig.patches.append(N22.fig_circle(sh, 0.60 + c_ * 0.73, y - 0.33 - r_ * 0.13, 0.022, fc=MAIN_COL[g], lw=0))
        sh.text(0.66 + c_ * 0.73, y - 0.33 - r_ * 0.13, short(g), fontsize=st.FS_MIN, va="center",
                fontstyle="italic" if is_it(g) else "normal")
    # d hearts, e libraries
    y2 = y - 2.25
    for i, (letter, level, cols, ttl) in enumerate((("d", "heart", hcol, "Rejected fraction per heart"),
                                                    ("e", "library", lcol, "Rejected fraction per library"))):
        x0 = 0.55 + i * 3.45
        sh.panel(letter, x0 - 0.50, y2 + 1.72)
        N22.title(sh, x0 - 0.30, y2 + 1.55, ttl + (" (colours as a)" if level == "heart" else " (colours as b)")
                  + "; bar: all cells")
        ax = sh.ax(x0, y2 + 0.30, 2.95, 1.15)
        dot_strip(ax, R, level, None, col=cols)
        ax.set_ylabel("rejected fraction", fontsize=FS_A)
    # f fibroblast subtypes per heart, g Myelin per heart (small multiples)
    y3 = 0.30
    sh.panel("f", 0.02, y3 + 2.48)
    N22.title(sh, 0.25, y3 + 2.31, "Fibroblast subtypes and Myelin cells, rejected fraction per heart "
              "(dot size ~ cells; numbers: hearts with < 10 cells)")
    focus = FIB + ["Myelin cells"]
    ncol = 6
    for i, g in enumerate(focus):
        r_, c_ = divmod(i, ncol)
        ax = sh.ax(0.45 + c_ * 1.12, y3 + 1.30 - r_ * 1.10, 0.95, 0.78)
        dot_strip(ax, R, "heart_x_cell_type", None, focal=g, col=hcol)
        ax.set_title(short(g), fontsize=FS_N, color=st.INK, pad=1.5, fontstyle="italic" if is_it(g) else "normal")
        ax.tick_params(labelsize=st.FS_MIN)
        if c_:
            ax.set_yticklabels([])
        if r_ == 0:
            ax.set_xticklabels([])
        else:
            ax.set_xticklabels([f"{TLAB[tside(k, s)].replace(' dpi', '')}{'s' if s == 'source' else 't'}" for k, s in SIDES],
                               fontsize=st.FS_MIN, rotation=90)
    sh.save(out, "FigS_zebrafish_heart_library_robustness", dpi=400)


def fig_robust_cells(C, flows, R, Macc, out):
    """All 32 types x hearts, rejected fraction, every pair and side (hatched: < 10 cells; N/A: no cells)."""
    st.apply()
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    sub = R[R.level == "heart_x_cell_type"].copy()
    sub[["heart", "ct"]] = sub.key.str.split("|", expand=True)
    rh = 0.24; hh = rh * len(ALL); y0 = 0.75
    x = 1.75
    sh.panel("a", 0.02, y0 + hh + 0.85)
    N22.title(sh, 0.25, y0 + hh + 0.68, "Rejected fraction, all 32 author cell types x hearts, every pair and side")
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.4
    for j, (k, s) in enumerate(SIDES):
        d = sub[(sub.pair == k) & (sub.side == s)]
        hs = sorted(d.heart.unique())
        M = d.pivot_table(index="ct", columns="heart", values="rejected_fraction").reindex(index=ALL, columns=hs)
        N = d.pivot_table(index="ct", columns="heart", values="cells").reindex(index=ALL, columns=hs).fillna(0)
        w = 0.128 * len(hs)
        ax = sh.ax(x, y0, w, hh)
        im = ax.imshow(np.ma.masked_invalid(M.values), cmap=V.REJ_CMAP, vmin=0, vmax=1, aspect="auto",
                       interpolation="nearest")
        for i_ in range(len(ALL)):
            for j_ in range(len(hs)):
                if N.values[i_, j_] == 0:
                    ax.add_patch(Rectangle((j_ - 0.5, i_ - 0.5), 1, 1, fc="#C8C8C8", lw=0))
                elif N.values[i_, j_] < 10:
                    ax.add_patch(Rectangle((j_ - 0.5, i_ - 0.5), 1, 1, fill=False, hatch="////", ec=st.NEUTRAL, lw=0))
        if j == 0:
            type_labels(ax, ALL, "y", fs=st.FS_MIN)
        else:
            ax.set_yticks([])
        ax.set_xticks(range(len(hs))); ax.set_xticklabels(hs, rotation=90, fontsize=st.FS_MIN)
        ax.xaxis.tick_top(); noframe(ax)
        ax.set_xlabel(f"{TLAB[tside(k, s)]}, {s} of\n{PLAB[k]}", fontsize=st.FS_MIN, labelpad=2)
        x += w + 0.13
    plt.rcParams["hatch.linewidth"] = hl
    cax = sh.ax(x + 0.05, y0 + hh - 1.2, 0.05, 1.0)
    cb = plt.colorbar(im, cax=cax); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=st.FS_MIN, length=1.2)
    cb.set_label("rejected fraction", fontsize=st.FS_MIN)
    fig_rect(sh, x + 0.02, y0 + hh - 1.55, 0.10, 0.08, fc="#C8C8C8", lw=0)
    sh.text(x + 0.16, y0 + hh - 1.51, "no cells", fontsize=st.FS_MIN, va="center")
    hl = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.4
    fig_rect(sh, x + 0.02, y0 + hh - 1.72, 0.10, 0.08, fill=False, hatch="////", ec=st.NEUTRAL, lw=0)
    plt.rcParams["hatch.linewidth"] = hl
    sh.text(x + 0.16, y0 + hh - 1.68, "< 10 cells", fontsize=st.FS_MIN, va="center")
    sh.save(out, "FigS_zebrafish_types_x_hearts", dpi=400)


# ======================================================================================== supplementary: molecular
def deg_counts():
    I = pd.read_csv(AN / "deg_index.tsv", sep="\t"); I = I[I.label == "Cell_type"]
    D = pd.read_csv(AN / "deg_cells.tsv.gz", sep="\t", usecols=["pair", "side", "label", "value", "log2fc", "p_bh"])
    P = pd.read_csv(AN / "deg_pseudobulk.tsv.gz", sep="\t", usecols=["pair", "side", "label", "value", "log2fc", "p_bh"])
    out = []
    for r in I.itertuples():
        rec = dict(pair=r.pair, side=r.side, value=r.value, cells=r.cells, rejected=r.rejected_cells,
                   wilcoxon=r.wilcoxon, pseudobulk=r.pseudobulk)
        for lvl, T in (("cells", D), ("hearts", P)):
            d = T[(T.pair == r.pair) & (T.side == r.side) & (T.value == r.value) & (T.label == "Cell_type")]
            ran = len(d) > 0
            rec[f"{lvl}_up"] = int(((d.p_bh < 0.05) & (d.log2fc > 0)).sum()) if ran else np.nan
            rec[f"{lvl}_down"] = int(((d.p_bh < 0.05) & (d.log2fc < 0)).sum()) if ran else np.nan
        out.append(rec)
    return pd.DataFrame(out)


def count_heatmap(ax, Dc, lvl):
    M = np.full((len(ALL), 6), np.nan); T = [[""] * 6 for _ in ALL]
    for j, (k, s) in enumerate(SIDES):
        d = Dc[(Dc.pair == k) & (Dc.side == s)].set_index("value")
        for i, t in enumerate(ALL):
            if t in d.index and not np.isnan(d.loc[t, f"{lvl}_up"]):
                u, dn = int(d.loc[t, f"{lvl}_up"]), int(d.loc[t, f"{lvl}_down"])
                M[i, j] = np.log10(u + dn + 1); T[i][j] = f"{u}/{dn}"
            else:
                T[i][j] = "n.r."
    ax.imshow(np.ma.masked_invalid(M), cmap=LinearSegmentedColormap.from_list("d", ["#FFFFFF", "#7F8C99"]),
              vmin=0, vmax=4, aspect="auto", interpolation="nearest")
    for i in range(len(ALL)):
        for j in range(6):
            if np.isnan(M[i, j]):
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc="#EDEDED", lw=0))
            ax.text(j, i, T[i][j], ha="center", va="center", fontsize=st.FS_MIN, color=st.INK)
    ax.set_xticks(range(6))
    ax.set_xticklabels([f"{TLAB[tside(k, s)]}\n{'src' if s == 'source' else 'tgt'}" for k, s in SIDES], fontsize=st.FS_MIN)
    ax.xaxis.tick_top(); noframe(ax)


def fig_molecular(C, flows, R, Macc, out):
    st.apply()
    Dc = deg_counts(); Dc.to_csv(out / "source_data_deg_counts.tsv", sep="\t", index=False)
    gsea = pd.read_csv(AN / "gsea_hallmark.tsv.gz", sep="\t"); gsea = gsea[gsea.label == "Cell_type"]
    # page 1: DEG counts, both levels, all 32 types
    W, H = 7.20, 9.70
    sh = st.Sheet(W, H)
    rh = 0.255; hh = rh * len(ALL); y0 = 0.45
    for p, (letter, lvl, x0, ttl) in enumerate((("a", "hearts", 1.80, "Heart-level pseudobulk (DESeq2), genes at FDR < 0.05 up / down"),
                                                ("b", "cells", 4.70, "Cell-level Wilcoxon, exploratory, up / down"))):
        sh.panel(letter, x0 - (1.75 if p == 0 else 0.25), y0 + hh + 0.72)
        N22.title(sh, x0 - (1.55 if p == 0 else 0.05), y0 + hh + 0.55, ttl)
        ax = sh.ax(x0, y0, 0.40 * 6, hh)
        count_heatmap(ax, Dc, lvl)
        if p == 0:
            type_labels(ax, ALL, "y", fs=st.FS_MIN)
        else:
            ax.set_yticks([])
    sh.text(0.25, 0.12, "up / down: rejected vs retained within one type, time point, pair and side; n.r.: not run "
            "(pseudobulk needs >= 2 hearts with >= 10 cells in both groups; Wilcoxon needs >= 2 cells per group)",
            fontsize=st.FS_LEGEND, va="bottom")
    sh.save(out, "FigS_zebrafish_deg_counts", dpi=400)
    # page 2: GSEA, heart level (top) and cell level (bottom), every contrast with a result
    types = FIB + ["Perivascular cells", "Myelin cells"]
    def rows(level):
        r_ = []
        for t in types:
            for k, s in SIDES:
                g = gsea[(gsea.pair == k) & (gsea.side == s) & (gsea.value == t) & (gsea.level == level)]
                if len(g):
                    r_.append(((k, s, t, level), g.set_index("Term")))
        return r_
    rh_, rc_ = rows("replicates"), rows("cells")
    terms = sorted(set(gsea.Term), key=lambda t: -np.nanmean([g.NES.get(t, np.nan) for _, g in rh_]) if rh_ else 0)
    sh = st.Sheet(W, H)
    cw, rr = 0.094, 0.076
    for p, (letter, rws, y_top, ttl) in enumerate((("a", rh_, H - 1.05, "Hallmark GSEA, heart-level pseudobulk ranking"),
                                                   ("b", rc_, H - 1.30 - len(rh_) * rr - 0.25,
                                                    "Hallmark GSEA, cell-level ranking (exploratory)"))):
        hh_ = len(rws) * rr
        ax = sh.ax(2.20, y_top - hh_, cw * len(terms), hh_)
        for i, (key, g) in enumerate(rws):
            for j, t in enumerate(terms):
                if t not in g.index:
                    continue
                n, f = g.loc[t, "NES"], g.loc[t, "fdr"]; c = REJC if n > 0 else RET
                ax.scatter(j, i, s=(abs(n) * 1.8) ** 1.6, c=c if f < 0.05 else "white", edgecolors=c, lw=0.35)
        ax.set_xlim(-0.6, len(terms) - 0.4); ax.set_ylim(len(rws) - 0.5, -0.5)
        ax.set_yticks(range(len(rws)))
        ax.set_yticklabels([f"{k_t[2]}, {TLAB[tside(k_t[0], k_t[1])]} {'src' if k_t[1] == 'source' else 'tgt'} {PLAB[k_t[0]]}"
                            for k_t, _ in rws], fontsize=st.FS_MIN)
        ax.set_xticks(range(len(terms)))
        ax.set_xticklabels([Z.TERM_LAB(t) for t in terms] if p == 0 else [], rotation=90, fontsize=st.FS_MIN)
        ax.xaxis.tick_top(); noframe(ax)
        for j in range(len(terms)):
            ax.axvline(j, color=st.GUIDE, lw=0.25, zorder=0)
        sh.panel(letter, 0.02, y_top + (0.95 if p == 0 else 0.15))
        N22.title(sh, 0.24, y_top + (0.78 if p == 0 else 0.02), ttl)
    N22.gsea_key(sh, 2.20, 0.25)
    sh.save(out, "FigS_zebrafish_gsea_all", dpi=400)
    # page 3: Myelin cells, exploratory
    sh = st.Sheet(W, 3.70)
    pb = pd.read_csv(AN / "deg_pseudobulk.tsv.gz", sep="\t")
    CL = C.assign(group=C.Cell_type.map(Z.group_of))        # the story helper colours by the earlier display groups
    mye = CL.Cell_type.eq("Myelin cells")
    box = Z.story_top(sh, CL, mye, "Myelin cells", None, 0.15, 2.15, "a", q=(0.10, 0.90))
    Z.markers_row(sh, CL, box, Z.MYE_MARKERS, 3.80, 2.35, 0.52, "a")
    for i, con in enumerate((("3-7", "target", "Myelin cells"), ("7-30", "source", "Myelin cells"))):
        vax = Z.volcano(sh, pb, con, 0.55 + i * 3.5, 0.45, 2.6, 1.05, "b", info_y=0.62)
        vax.set_title(f"{'b' if i == 0 else 'c'}  heart level, {TLAB[tside(con[0], con[1])]}, {con[1]} of {PLAB[con[0]]}",
                      fontsize=FS_T, color=st.INK, pad=2, loc="left")
    N22.dot_key(sh, 0.55, 0.10, [(RET, "retained / up in retained"), (REJC, "rejected / up in rejected"),
                                 (st.NEUTRAL, "FDR >= 0.05")], step=1.6)
    sh.save(out, "FigS_zebrafish_myelin", dpi=400)


# ======================================================================================== supplementary: technical
def fig_technical(C, flows, R, Macc, out):
    st.apply()
    summ = pd.read_csv(RES / "summary_all_units.tsv", sep="\t").set_index("unit")
    rows = []
    for k, u, src, tgt in PAIRS:
        f = json.load(open(OT / u / "fit.json")); r = summ.loc[u]; c = f["calibration"]; co = f["coordinates"]
        gf, gs = co["gate_forward"], co["gate_swapped"]
        rows.append({
            "pair": PLAB[k],
            "source / target cells": f"{int(r.source_cells):,} / {int(r.target_cells):,}",
            "rejected, source / target": f"{r.source_rejected:.1%} / {r.target_rejected:.1%}",
            "coupling mass, retained\u2192retained / all": f"{r.active_mass:.3f} / {f['total_mass']:.3f}",
            "MNN correction gate": "open" if r.gate_open else "closed",
            "gate forward obs / ref / dis / score": f"{gf['obs']:.3f} / {gf['ref']:.3f} / {gf['dis']:.3f} / {gf['score']:.3f}",
            "gate swapped obs / ref / dis / score": f"{gs['obs']:.3f} / {gs['ref']:.3f} / {gs['dis']:.3f} / {gs['score']:.3f}",
            "gate rule (min, min): ref > dis and obs > dis": f"ref {co['ref_min']:.3f}, dis {co['dis_min']:.3f}",
            "MNN anchors": f"{int(co['anchors']):,}",
            "null: cells per side (rule min(2000, N, M))": f"{c['calibration_cells_per_side']:,}",
            "null coverage, source / target": f"{c['calibration_cells_per_side'] / r.source_cells:.1%} / {c['calibration_cells_per_side'] / r.target_cells:.1%}",
            "rejection cost (selection)": f"{r.rejection_cost:.4f} ({c['selection_status']})",
            "held-out acceptance, source / target": f"{c['validation_source_raw_acceptance']:.4f} / {c['validation_target_raw_acceptance']:.4f}",
            "M4-E calibration clean": str(c["m4e_calibration_clean"]),
            "M4-R validation clean": str(c["m4r_validation_clean"]),
            "M4-E inference valid (held-out >= 0.99)": str(c["m4e_inference_valid"]),
            "calibration valid (strict)": str(c["calibration_valid"]),
            "converged outer / inner; cycle": f"{r.outer_converged} / {r.inner_converged}; {r.cycle}",
            "solver (gates reported from)": str(r.gates_from),
            "dense vs blockwise: gate differences": ("not run (dense does not fit)" if pd.isna(r.dvb_source_gate_differences)
                                                     else f"{int(r.dvb_source_gate_differences)} / {int(r.dvb_target_gate_differences)}"),
            "dense vs blockwise: coupling L1 / mass": ("-" if pd.isna(r.dvb_coupling_l1_difference_over_total_mass)
                                                       else f"{r.dvb_coupling_l1_difference_over_total_mass:.1e}"),
        })
    T = pd.DataFrame(rows).set_index("pair").T
    T.to_csv(out / "source_data_technical.tsv", sep="\t")
    groups = [("Run", 0, 3), ("MNN correction gate (pair-level; moves target coordinates, never rejects cells)", 3, 8),
              ("Null calibration (within-side split null; null cells are not the OT cells, OT uses every cell)", 8, 11),
              ("Calibration checks (italic: not passed)", 11, 16),
              ("Numerical (convergence and solver agreement are not biological validation)", 16, len(T))]
    nrow = len(T) + len(groups)
    W, H = 7.20, 0.30 + 0.17 * (nrow + 2)
    sh = st.Sheet(W, H)
    ax = sh.ax(0.10, 0.15, 7.0, H - 0.30); ax.axis("off"); ax.set_xlim(0, 7.0); ax.set_ylim(nrow + 0.2, -1.6)
    for j, col in enumerate(T.columns):
        ax.text(3.35 + j * 1.30, -1.0, col, ha="center", va="center", fontsize=FS_A, color=st.INK)
    yy = 0
    labels = list(T.index)
    for gname, a0, a1 in groups:
        ax.text(0.0, yy, gname, ha="left", va="center", fontsize=st.FS_LEGEND, color=st.INK, fontstyle="italic"); yy += 1
        for i in range(a0, a1):
            ax.text(0.12, yy, labels[i], ha="left", va="center", fontsize=st.FS_MIN, color=st.INK)
            for j, v in enumerate(T.iloc[i]):
                ax.text(3.35 + j * 1.30, yy, v, ha="center", va="center", fontsize=st.FS_MIN, color=st.INK,
                        fontstyle="italic" if v == "False" else "normal")
            yy += 1
    sh.panel("a", 0.02, H - 0.10)
    sh.save(out, "FigS_zebrafish_technical", dpi=400)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--what", required=True); ap.add_argument("--version", default="V1")
    a = ap.parse_args()
    C, flows = load(full=a.what in ("main", "molecular"))
    out = RES / "figures" / "zebrafish_complete" / a.version
    sd = out / "source_data"
    if a.what == "data":
        tables(C, flows, sd)
    else:
        R = pd.read_csv(RES / "figures" / "zebrafish_complete" / "V1" / "source_data" / "rejection_by_type_heart_library.tsv", sep="\t")
        Macc = pd.read_csv(RES / "figures" / "zebrafish_complete" / "V1" / "source_data" / "mass_accounting_by_type.tsv", sep="\t")
        out.mkdir(parents=True, exist_ok=True)
        {"main": fig_main, "global": fig_global, "matrices": fig_matrices, "alluvial": fig_alluvial, "robust": fig_robust, "robust_cells": fig_robust_cells, "molecular": fig_molecular, "technical": fig_technical}[a.what](C, flows, R, Macc, out)

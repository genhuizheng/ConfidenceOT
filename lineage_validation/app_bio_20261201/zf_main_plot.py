"""Plot stage of 35_zebrafish_main_figure.py: the zebrafish application MAIN figure (user spec 2026-12-17).

Panels
  a  design: four time points, cells and libraries, three ConfidenceOT-UOT pairs
  b  one joint UMAP of all untreated cells (state), and the production gates per pair (source / target)
  c  transition summary: for each focus state at an intermediate time point, where its retained cells come from
     (as target of the previous pair) and go to (as source of the next pair), and the rejected share of each side
  d  fibroblast focus: fibroblast-lineage UMAP (state, gate) and retained vs rejected marker expression
  e  retained vs rejected genes (volcano): fibroblast states large, Myelin cells small (exploratory)
  f  hallmark GSEA of the retained vs rejected ranking (zebrafish genes mapped to human orthologs, ZFIN)

Inputs (full cells, untreated trajectory, primary configuration l5best, production fits of TACC job 1241553):
  <out>/zf_main_cells.tsv.gz       35_ embed stage (TACC): joint UMAP, gates, marker expression     -> b, d
  zf_bio_20261217/tables           32_ (job 1245599): rejection landscape, retained-block flows       -> a, c
  zf_two_stories_20261217/tables   33_ (job 1245809): retained vs rejected genes                       -> d, e
  <out>/gsea/hallmark_gsea.tsv     36_zebrafish_hallmark_gsea.py                                       -> f
Every plotted number is written to <out>/panel_data/ before it is drawn. Nothing is refitted or subsampled.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle

import nbt_style as st
import zf_figure_plot as z

HERE = Path(__file__).resolve().parent
CFG = z.CFG
RB = z.RB
U = z.UNITS                                    # {"Ctrl->3dpi": unit, ...}
TIMES = ["Ctrl", "3dpi", "7dpi", "30dpi"]
TLAB = {"Ctrl": "uninjured", "3dpi": "3 dpi", "7dpi": "7 dpi", "30dpi": "30 dpi"}
PREV = {"3dpi": "Ctrl->3dpi", "7dpi": "3dpi->7dpi", "30dpi": "7dpi->30dpi"}   # pair in which the time point is target
NEXT = {"Ctrl": "Ctrl->3dpi", "3dpi": "3dpi->7dpi", "7dpi": "7dpi->30dpi"}    # pair in which it is source

# gate encoding, identical in b, c, d, e and f
RET = "#1B2A49"          # retained (navy); also 'higher in retained' in e and f
REJC = "#E7298A"         # rejected (pink); also 'higher in rejected' in e and f
BG = "#E4E6E8"           # cells outside the highlighted set
DIV = LinearSegmentedColormap.from_list("ret_rej", [RET, "#5B6B8C", "#F2F2F2", "#EE7DB4", REJC])
KFS = 5.0
assert REJC not in z.COL.values() and RET not in z.COL.values()

FOCUS = [("Fibroblasts (col11a1a)", "3dpi"), ("Fibroblasts (col12a1a)", "7dpi"), ("Fibroblasts (nppc)", "7dpi"),
         ("Fibroblasts (const.)", "7dpi"), ("Myelin cells", "7dpi")]
BACKGROUND = [("Epicardium", "7dpi"), ("Endocardium", "7dpi"), ("Cardiomyocytes", "7dpi"),
              ("Vessels and smooth muscle", "7dpi"), ("Immune cells", "7dpi")]

# retained vs rejected comparisons (33_ table): (label, unit, side, cell type, time, role)
FIB_CMP = [("col11a1a fib., 3 dpi", U["3dpi->7dpi"], "source", "Fibroblasts (col11a1a)", "3 → 7 dpi, source"),
           ("col12a1a fib., 7 dpi", U["7dpi->30dpi"], "source", "Fibroblasts (col12a1a)", "7 → 30 dpi, source"),
           ("nppc fib., 7 dpi", U["7dpi->30dpi"], "source", "Fibroblasts (nppc)", "7 → 30 dpi, source")]
MY_CMP = [("Myelin cells, 7 dpi", U["3dpi->7dpi"], "target", "Myelin cells", "3 → 7 dpi, target"),
          ("Myelin cells, 7 dpi", U["7dpi->30dpi"], "source", "Myelin cells", "7 → 30 dpi, source")]
DOT_GENES = ["col11a1a", "col12a1a", "nppc", "postnb", "fn1b", "mmp2", "col1a1a", "lum", "tnc", "tagln"]
VMAX = 3.5
SMAX = 22


# =============================================================================================== small helpers
def keybox(sh, x, y, w, h, handles, ncol, title=None, **kw):
    ax = sh.ax(x, y, w, h); ax.set_axis_off()
    leg = ax.legend(handles=handles, loc="upper left", ncol=ncol, frameon=False, fontsize=KFS, handlelength=1.0,
                    handletextpad=0.4, columnspacing=0.9, borderaxespad=0, labelspacing=0.35, title=title,
                    title_fontsize=KFS, alignment="left", **kw)
    for t in leg.get_texts():
        t.set_color(st.INK)
    if leg.get_title():
        leg.get_title().set_color(st.INK)
    return ax


def sq(label, color, **kw):
    return Patch(facecolor=color, edgecolor=kw.pop("ec", color), lw=kw.pop("lw", 0), label=label, **kw)


def dot(label, color, ms=3.2, mec=None, marker="o"):
    return Line2D([], [], ls="none", marker=marker, ms=ms, mfc=color, mec=mec or color, mew=0.4, label=label)


def htitle(ax, s):
    ax.set_title(s, fontsize=st.FS_TITLE, color=st.INK, pad=2.0, loc="left")


def hbar_cmap(sh, x, y, w, h, cmap, lo, hi, ticks, labels, title):
    cax = sh.ax(x, y, w, h)
    cax.imshow(np.linspace(0, 1, 200)[None, :], aspect="auto", cmap=cmap, extent=(lo, hi, 0, 1))
    cax.set_yticks([]); cax.set_xticks(ticks); cax.set_xticklabels(labels)
    cax.tick_params(length=1.2, labelsize=KFS, pad=1)
    for s in cax.spines.values():
        s.set_linewidth(0.3)
    cax.set_title(title, fontsize=KFS, pad=1.5, color=st.INK)
    return cax


def placeholder(ax, s):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_linewidth(0.4); sp.set_linestyle((0, (2, 2))); sp.set_color(st.RULE)
    ax.text(0.5, 0.5, s, ha="center", va="center", fontsize=KFS, color=st.INK, transform=ax.transAxes)


def umap_ax(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.4)


# =============================================================================================== panel data
def data_design(pdir: Path) -> pd.DataFrame:
    t = pd.read_csv(z.BIO / "census.tsv", sep="\t")
    t = t[t["sample"].isin(z.STAGES)].groupby("sample")[["sample_cells", "hearts_total"]].first().reindex(z.STAGES)
    ph = pd.read_csv(z.BIO / "census_per_heart.tsv", sep="\t")
    ph = ph[ph["sample"].isin(z.STAGES)].drop_duplicates(["sample", "heart"])
    t["libraries_by_type"] = ph.groupby("sample").AV.apply(lambda s: ";".join(f"{k}:{v}" for k, v in s.value_counts().items()))
    t = t.reset_index(); t.insert(0, "time", TIMES)
    t.to_csv(pdir / "a_design.tsv", sep="\t", index=False)
    return t


def data_transitions(pdir: Path) -> pd.DataFrame:
    """For each (group, time): as target of the previous pair, the retained cells' received retained-block mass split
    by source group (column-normalised); as source of the next pair, their sent mass split by target group
    (row-normalised). Bar segment = retained share of the group's cells x that fraction; the rest = rejected share."""
    r = pd.read_csv(z.BIO / "rejection_landscape.tsv", sep="\t")
    r = r[(r.config == CFG) & (r.treatment == "untreated")].assign(group=lambda d: d.cell_type.map(z.group_of))
    cells = r.groupby(["step", "side", "group"])[["cells", "rejected"]].sum()
    f = pd.read_csv(z.BIO / "flows_all_methods.tsv.gz", sep="\t")
    f = f[(f.config == CFG) & (f.treatment == "untreated") & (f.method == RB)]
    f = f.assign(sg=f.source_type.map(z.group_of), tg=f.target_type.map(z.group_of))
    rows = []
    for g, t in FOCUS + BACKGROUND:
        for direction, step, side, own, other in (("arriving", PREV.get(t), "target", "tg", "sg"),
                                                  ("leaving", NEXT.get(t), "source", "sg", "tg")):
            n, rej = cells.loc[(step, side, g)]
            m = f[(f.step == step) & (f[own] == g)].groupby(other).mass.sum()
            frac = m / m.sum()
            ret_share = 1 - rej / n
            for pg in z.GROUPS:
                if frac.get(pg, 0) > 0:
                    rows.append({"group": g, "time": t, "direction": direction, "step": step, "side": side,
                                 "segment": pg, "share_of_cells": ret_share * frac[pg], "partner_mass_fraction": frac[pg],
                                 "cells": int(n), "rejected": int(rej)})
            rows.append({"group": g, "time": t, "direction": direction, "step": step, "side": side,
                         "segment": "rejected", "share_of_cells": rej / n, "partner_mass_fraction": np.nan,
                         "cells": int(n), "rejected": int(rej)})
    d = pd.DataFrame(rows)
    chk = d.groupby(["group", "time", "direction"]).share_of_cells.sum()
    assert ((chk - 1).abs() < 1e-9).all(), chk
    d.to_csv(pdir / "c_transitions.tsv", sep="\t", index=False)
    return d


def data_genes(pdir: Path) -> pd.DataFrame:
    g = pd.read_csv(z.TWO / "retained_vs_rejected_genes.tsv.gz", sep="\t")
    g = g[g.config == CFG]
    out = []
    for lab, unit, side, ct, role in FIB_CMP + MY_CMP:
        x = g[(g.unit == unit) & (g.side == side) & (g.cell_type == ct)].copy()
        assert len(x), (unit, side, ct)
        x.insert(0, "comparison", f"{lab} ({role})")
        out.append(x)
    d = pd.concat(out, ignore_index=True)
    d.to_csv(pdir / "e_retained_vs_rejected_genes.tsv.gz", sep="\t", index=False)
    return d


def data_dots(pdir: Path, genes: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for lab, unit, side, ct, role in FIB_CMP:
        x = genes[(genes.unit == unit) & (genes.side == side) & (genes.cell_type == ct)].set_index("gene")
        for gene in DOT_GENES:
            for st_ in ("retained", "rejected"):
                tested = gene in x.index
                rows.append({"comparison": lab, "role": role, "status": st_, "gene": gene, "tested": tested,
                             "mean_lognorm": x.loc[gene, f"mean_lognorm_{st_}"] if tested else np.nan,
                             "detection": x.loc[gene, f"detection_{st_}"] if tested else np.nan,
                             "q_bh": x.loc[gene, "q_bh"] if tested else np.nan,
                             "cells": int(x[f"{st_}_cells"].iloc[0])})
    d = pd.DataFrame(rows)
    d.to_csv(pdir / "d_marker_dots.tsv", sep="\t", index=False)
    return d


def data_gsea(out: Path, pdir: Path) -> tuple[pd.DataFrame, list[str], list[str]]:
    d = pd.read_csv(out / "gsea" / "hallmark_gsea.tsv", sep="\t")
    cols = list(dict.fromkeys(d.contrast))
    terms = sorted(set(d.loc[d.fdr < 0.05, "Term"]))
    fib = [c for c in cols if not c.startswith("Myelin")]
    order = d[d.Term.isin(terms) & d.contrast.isin(fib)].groupby("Term").NES.mean().reindex(terms).fillna(0)
    terms = list(order.sort_values(ascending=False).index)
    s = d[d.Term.isin(terms)].copy()
    s.to_csv(pdir / "f_hallmark_gsea_shown.tsv", sep="\t", index=False)
    return s, terms, cols


def load_cells(out: Path):
    p = out / "zf_main_cells.tsv.gz"
    if not p.exists():
        return None
    c = pd.read_csv(p, sep="\t", dtype={"Cell": str}, keep_default_na=True)
    c["group"] = c.Cell_type.map(z.group_of)
    for k in ("gate_prev", "gate_next"):
        c[k] = c[k].map({True: True, False: False, "True": True, "False": False})
    return c


# =============================================================================================== panels
def panel_a(sh, x0, y0, w, h, tl):
    ax = sh.ax(x0, y0, w, h); ax.set_axis_off(); ax.set_xlim(0, w); ax.set_ylim(0, h)
    xs = np.linspace(0.20, w - 0.22, 4)
    yh = h - 0.42
    for k, r in tl.iterrows():
        z.heart(ax, xs[k], yh, 0.075, injured=r.time != "Ctrl")
        ax.text(xs[k], yh - 0.15, TLAB[r.time], ha="center", va="top", fontsize=st.FS_TICK, color=st.INK)
        libs = ", ".join(f"{v} {k_.lower().replace('wholeheart', 'whole heart').replace('atrium', 'atrial').replace('ventricle', 'ventricular')}"
                         for k_, v in (p.split(":") for p in r.libraries_by_type.split(";")))
        ax.text(xs[k], yh - 0.30, f"{int(r.sample_cells):,} cells", ha="center", va="top", fontsize=KFS, color=st.INK)
        ax.text(xs[k], yh - 0.42, f"{int(r.hearts_total)} libraries", ha="center", va="top", fontsize=KFS, color=st.INK)
    ax.text(0.02, h - 0.06, "cryoinjury, untreated fish", ha="left", va="top", fontsize=KFS, color=st.INK)
    # pairs
    ya = yh - 0.64
    for k in range(3):
        ax.add_patch(FancyArrowPatch((xs[k] + 0.05, ya), (xs[k + 1] - 0.05, ya), arrowstyle="-|>", mutation_scale=5,
                                     lw=0.6, color=st.INK))
        ax.text((xs[k] + xs[k + 1]) / 2, ya - 0.07, f"pair {k + 1}", ha="center", va="top", fontsize=KFS, color=st.INK)
    ax.text(0.02, ya - 0.22, "one ConfidenceOT-UOT fit per pair\n(source → target, all cells)", ha="left", va="top",
            fontsize=KFS, color=st.INK, linespacing=1.3)
    # gate glyph
    yg = ya - 0.62
    for j, (lab, col) in enumerate((("retained: has a counterpart\nin the other time point", RET),
                                    ("rejected: no counterpart;\nleft out of the coupling", REJC))):
        ax.scatter([0.08], [yg - j * 0.25], s=10, c=col, lw=0)
        ax.text(0.16, yg - j * 0.25, lab, ha="left", va="center", fontsize=KFS, color=st.INK, linespacing=1.25)
    ax.text(0.02, yg - 0.42, "3 and 7 dpi have two gates:\ntarget of the earlier pair, source of the later",
            ha="left", va="top", fontsize=KFS, color=st.INK, linespacing=1.3)


def panel_b(sh, cells, x0, y0):
    big = 1.62
    axb = sh.ax(x0, y0, big, big)
    if cells is None:
        placeholder(axb, "joint UMAP\n(35_ embed stage,\nTACC, pending)")
    else:
        umap_ax(axb)
        for g in z.GROUPS:
            m = cells.group == g
            axb.scatter(cells.umap1[m], cells.umap2[m], s=0.08, c=z.COL[g], lw=0, rasterized=True)
        axb.set_xlabel("UMAP 1", fontsize=KFS, labelpad=1); axb.set_ylabel("UMAP 2", fontsize=KFS, labelpad=1)
    htitle(axb, "All untreated cells, one embedding")
    # gate blocks: columns = pairs, rows = source / target
    mw, mh, gx, gy = 0.86, 0.74, 0.10, 0.20
    bx = x0 + big + 0.26
    for k, step in enumerate(z.PAIRS):
        a_, b_ = step.split("->")
        for j, (side, t, gcol) in enumerate((("source", a_, "gate_next"), ("target", b_, "gate_prev"))):
            ax = sh.ax(bx + k * (mw + gx), y0 + big - mh - j * (mh + gy) - 0.04, mw, mh)
            if cells is None:
                placeholder(ax, "")
            else:
                umap_ax(ax)
                ax.scatter(cells.umap1, cells.umap2, s=0.04, c=BG, lw=0, rasterized=True)
                s = cells[cells.time == t]
                for val, col in ((True, RET), (False, REJC)):
                    q = s[s[gcol] == val]
                    ax.scatter(q.umap1, q.umap2, s=0.05, c=col, lw=0, rasterized=True)
            ax.set_title(f"{side}: {TLAB[t]}", fontsize=KFS, color=st.INK, pad=1.5, loc="left")
        sh.text(bx + k * (mw + gx), y0 + big + 0.08, z.PAIR_LAB[step], fontsize=st.FS_TITLE, color=st.INK, va="bottom")
    return bx + 3 * mw + 2 * gx


def panel_c(sh, x0, y0, w, h, tr):
    rows = FOCUS + [None] + BACKGROUND
    ax = sh.ax(x0, y0, w, h)
    lab = {**z.LAB, "Fibroblasts (const.)": "constitutive fib."}
    ypos = {}
    y = 0
    for r in rows:
        if r is None:
            y += 0.7
            continue
        ypos[r] = y; y += 1
    hatch_lw = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.4
    for (g, t), yy in ypos.items():
        bgrow = (g, t) in BACKGROUND
        for direction, sign in (("arriving", -1), ("leaving", 1)):
            q = tr[(tr.group == g) & (tr.time == t) & (tr.direction == direction)]
            q = pd.concat([q[q.segment == g], q[(q.segment != g) & (q.segment != "rejected")], q[q.segment == "rejected"]])
            left = 0.0
            for _, s in q.iterrows():
                v = s.share_of_cells
                col = REJC if s.segment == "rejected" else z.COL[s.segment]
                ax.barh(yy, sign * v, left=sign * left, height=0.70, color=col, lw=0, alpha=0.55 if bgrow else 1.0)
                left += v
    plt.rcParams["hatch.linewidth"] = hatch_lw
    ax.axvline(0, color=st.INK, lw=0.5)
    ax.set_yticks(list(ypos.values()))
    ax.set_yticklabels([f"{lab[g]}, {TLAB[t]}" for g, t in ypos], fontsize=st.FS_TICK)
    for tk, (g, t) in zip(ax.get_yticklabels(), ypos):
        if g in z.ITALIC:
            tk.set_fontstyle("italic")
    ax.set_ylim(y - 0.4, -0.6); ax.set_xlim(-1.0, 1.0)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1]); ax.set_xticklabels(["100", "50", "0", "50", "100"])
    ax.set_xlabel("% of the state's cells", labelpad=1.5)
    st.tidy(ax)
    ax.tick_params(axis="y", length=0)
    yb = ypos[BACKGROUND[0]] - 0.85
    ax.text(-0.97, yb, "other compartments (lighter)", fontsize=KFS, color=st.INK, va="center", ha="left")
    ax.text(-0.5, -1.05, "arriving: from the\nearlier time point", ha="center", va="bottom", fontsize=KFS, color=st.INK,
            linespacing=1.2)
    ax.text(0.5, -1.05, "leaving: to the\nlater time point", ha="center", va="bottom", fontsize=KFS, color=st.INK,
            linespacing=1.2)
    return ax


def panel_d(sh, cells, dots, x0, y0, w, h):
    us = 1.08
    # d1: fibroblast-lineage UMAP by state; d2/d3: gate of the fibroblast lineage at 3 and 7 dpi (as source)
    ax1 = sh.ax(x0, y0 + h - us - 0.18, us, us)
    gates = [("3dpi", "gate_next", "3 dpi, source of 3 → 7"), ("7dpi", "gate_next", "7 dpi, source of 7 → 30")]
    axg = [sh.ax(x0 + us + 0.10, y0 + h - 0.18 - (k + 1) * (us / 2) - k * 0.14 + 0.07, us / 2 + 0.04, us / 2 - 0.03)
           for k in range(2)]
    if cells is None:
        placeholder(ax1, "fibroblast-lineage\nUMAP (pending)")
        for a_ in axg:
            placeholder(a_, "")
    else:
        f = cells[cells.fib_umap1.notna()]
        umap_ax(ax1)
        order = [g for g in z.FIB_GROUPS[::-1]] + ["Epicardium"]
        ax1.scatter(f.fib_umap1, f.fib_umap2, s=0.08, c=BG, lw=0, rasterized=True)
        for g in order:
            m = f.group == g
            ax1.scatter(f.fib_umap1[m], f.fib_umap2[m], s=0.12, c=z.COL[g], lw=0, rasterized=True)
        for a_, (t, gcol, _) in zip(axg, gates):
            umap_ax(a_)
            a_.scatter(f.fib_umap1, f.fib_umap2, s=0.04, c=BG, lw=0, rasterized=True)
            s = f[f.time == t]
            for val, col in ((True, RET), (False, REJC)):
                q = s[s[gcol] == val]
                a_.scatter(q.fib_umap1, q.fib_umap2, s=0.06, c=col, lw=0, rasterized=True)
    htitle(ax1, "Fibroblast lineage")
    for a_, (_, _, t) in zip(axg, gates):
        a_.set_title(t, fontsize=KFS, color=st.INK, pad=1.2, loc="left")
    # d4: marker dot plot, retained vs rejected, three fibroblast states
    dx = x0 + us + 0.10 + us / 2 + 0.62
    dw = w - (dx - x0) - 0.05
    axd = sh.ax(dx, y0 + 0.62, dw, h - 0.62 - 0.30)
    cols = [(c, s_) for c, *_ in FIB_CMP for s_ in ("retained", "rejected")]
    cmap = LinearSegmentedColormap.from_list("expr", ["#F4F4F4", "#9DA9BC", RET])
    for j, (c, s_) in enumerate(cols):
        for i, gene in enumerate(DOT_GENES):
            r = dots[(dots.comparison == c) & (dots.status == s_) & (dots.gene == gene)].iloc[0]
            if not r.tested:
                axd.scatter(j, i, s=2.5, marker="x", c=st.RULE, lw=0.4)
                continue
            axd.scatter(j, i, s=max(r.detection, 0) * SMAX, c=[cmap(min(r.mean_lognorm / VMAX, 1))],
                        edgecolors=REJC if s_ == "rejected" else RET, linewidths=0.45, zorder=3)
    axd.set_xlim(-0.6, len(cols) - 0.4); axd.set_ylim(len(DOT_GENES) - 0.5, -0.5)
    axd.set_yticks(range(len(DOT_GENES))); axd.set_yticklabels(DOT_GENES, fontstyle="italic")
    axd.set_xticks(range(len(cols))); axd.set_xticklabels(["ret.", "rej."] * 3, fontsize=KFS)
    for k, (c, *_r) in enumerate(FIB_CMP):
        axd.text(2 * k + 0.5, -0.95, c.split(" fib.")[0] + "\n" + c.split(", ")[1], ha="center", va="bottom",
                 fontsize=KFS, color=z.COL[FIB_CMP[k][3]], fontstyle="normal", linespacing=1.2)
        if k:
            axd.axvline(2 * k - 0.5, color=st.GUIDE, lw=0.5)
    for s in ("top", "right"):
        axd.spines[s].set_visible(False)
    axd.tick_params(length=1.5)
    # keys of the dot plot (own keys: d is the only expression dot plot)
    kx = x0 + us + 0.16
    hbar_cmap(sh, kx, y0 + 0.17, 0.58, 0.06, cmap, 0, VMAX, [0, VMAX], ["0", f"≥{VMAX:g}"], "mean log expr.")
    sz = sh.ax(kx + 0.70, y0 + 0.02, 0.80, 0.34); sz.set_axis_off(); sz.set_xlim(0, 3.6); sz.set_ylim(0, 1)
    for k, d_ in enumerate((0.25, 0.5, 1.0)):
        sz.scatter(0.5 + k, 0.45, s=d_ * SMAX, c="white", edgecolors=st.INK, linewidths=0.3)
        sz.text(0.5 + k, 0.02, f"{int(d_ * 100)}%", ha="center", va="center", fontsize=KFS, color=st.INK)
    sz.text(1.5, 0.92, "cells detected", ha="center", va="bottom", fontsize=KFS, color=st.INK)
    sh.text(kx + 1.62, y0 + 0.22, "ring: retained (navy) /\nrejected (pink) cells\n×: gene not tested", fontsize=KFS, color=st.INK, va="center",
            linespacing=1.3)
    return axd


def named(g: str) -> bool:
    """Display only: label genes with a zebrafish symbol, not clone / contig identifiers (CT027638.1, NC_002333...)."""
    return g[:1].islower() and not any(ch in g for ch in ".:_")


def volcano(ax, x, title, nlab=3, small=False):
    cap = 50
    yv = (-np.log10(x.q_bh.clip(lower=1e-300))).clip(upper=cap)
    dx = x.diff_rejected_minus_retained
    sig = x.q_bh < 0.05
    up, dn = sig & (dx > 0), sig & (dx < 0)
    s = 1.0 if small else 1.8
    ax.scatter(dx[~sig], yv[~sig], s=s, c=BG, lw=0, rasterized=True)
    ax.scatter(dx[dn], yv[dn], s=s, c=RET, lw=0, rasterized=True)
    ax.scatter(dx[up], yv[up], s=s, c=REJC, lw=0, rasterized=True)
    ax.axhline(-np.log10(0.05), **st.REF_KW); ax.axvline(0, color=st.GUIDE, lw=0.5)
    lim = float(np.nanmax(np.abs(dx))) * (1.35 if small else 1.10)
    ax.set_xlim(-lim, lim); ax.set_ylim(0, cap * 1.12)
    ax.set_yticks([0, 25, 50]); ax.set_yticklabels(["0", "25", "≥50"])
    st.tidy(ax)
    ax.set_title(title, fontsize=KFS if small else st.FS_TITLE, color=st.INK, pad=1.5, loc="left", linespacing=1.2)
    gap = cap * (0.13 if small else 0.085)
    floor = cap * 0.12
    for m, sgn in ((up, 1), (dn, -1)):
        c = x[m & x.gene.map(named)].assign(_y=yv[m], _x=dx[m])
        c = c.assign(_a=c._x.abs()).sort_values(["_y", "_a"], ascending=False).head(nlab)
        yl = list(c._y)
        for k in range(1, len(yl)):                 # top-down: keep a gap between labels
            yl[k] = min(yl[k], yl[k - 1] - gap)
        for k in range(len(yl) - 1, -1, -1):        # bottom-up: stay above the floor
            yl[k] = max(yl[k], floor if k == len(yl) - 1 else yl[k + 1] + gap)
        for (_, r), yt in zip(c.iterrows(), yl):
            inward = abs(r._x) > 0.6 * lim          # near the edge: label towards the centre, stays in the axis
            d = -sgn if inward else sgn
            ax.annotate(r.gene, (r._x, r._y), xytext=(r._x + d * lim * 0.12, yt), textcoords="data",
                        ha="left" if d > 0 else "right", va="center", fontsize=KFS, fontstyle="italic", color=st.INK,
                        arrowprops=dict(arrowstyle="-", lw=0.3, color=st.RULE, shrinkA=0, shrinkB=1))
    return int(up.sum()), int(dn.sum())


def panel_e(sh, genes, x0, y0, w, h):
    vw = (w - 0.40 * 2) / 3; vh = 1.78
    vy = y0 + h - vh - 0.36
    n = []
    for k, (lab, unit, side, ct, role) in enumerate(FIB_CMP):
        ax = sh.ax(x0 + k * (vw + 0.40), vy, vw, vh)
        x = genes[(genes.unit == unit) & (genes.side == side) & (genes.cell_type == ct)]
        n.append(volcano(ax, x, f"{lab}\n({role})", nlab=3))
        if k == 0:
            ax.set_ylabel("−log10 FDR", labelpad=1)
        ax.set_xlabel("Δ mean log expr. (rej. − ret.)", labelpad=1, fontsize=KFS)
    # Myelin cells: small, exploratory
    mw, mh = 0.80, 0.56
    sh.text(x0 - 0.30, y0 + mh + 0.50, "Myelin cells, 7 dpi (exploratory)", fontsize=st.FS_TITLE,
            color=z.COL["Myelin cells"], va="bottom")
    for k, (lab, unit, side, ct, role) in enumerate(MY_CMP):
        ax = sh.ax(x0 + k * (mw + 0.42), y0 + 0.24, mw, mh)
        x = genes[(genes.unit == unit) & (genes.side == side) & (genes.cell_type == ct)]
        volcano(ax, x, role.replace(", ", "\n"), nlab=1, small=True)
        ax.tick_params(labelsize=KFS)
    keybox(sh, x0 + 2 * (mw + 0.42) + 0.15, y0 + 0.30, 1.3, 0.55,
           [dot("higher in rejected", REJC), dot("higher in retained", RET), dot("FDR ≥ 0.05", BG)], 1,
           title="genes (e), FDR < 0.05:")
    sh.text(x0 + 2 * (mw + 0.42) + 0.15, y0 + 0.40, "dashed line: FDR = 0.05", fontsize=KFS, color=st.INK, va="top")
    return n


def panel_f(sh, gs, terms, cols, x0, y0, w, h):
    lw_ = 1.30
    gx = 0.20
    ncol = len(cols)
    xpos = [k + (0.6 if c.startswith("Myelin") else 0) for k, c in enumerate(cols)]
    ax = sh.ax(x0 + lw_, y0 + 0.78, gx * (xpos[-1] + 1), h - 0.78 - 0.50)
    vmax = 3.0
    for i, t in enumerate(terms):
        ax.axhline(i, color=st.GUIDE, lw=0.35, zorder=0)
        for k, c in enumerate(cols):
            r = gs[(gs.Term == t) & (gs.contrast == c)]
            if not len(r):
                continue
            r = r.iloc[0]
            fdr = max(r.fdr, 1e-3)
            size = 3 + 9 * (-np.log10(fdr))
            ax.scatter(xpos[k], i, s=size, c=[DIV((np.clip(r.NES, -vmax, vmax) + vmax) / (2 * vmax))],
                       edgecolors=st.INK if r.fdr < 0.05 else "none", linewidths=0.45, zorder=3)
    ax.set_ylim(len(terms) - 0.5, -0.5); ax.set_xlim(-0.6, xpos[-1] + 0.6)
    ax.set_yticks(range(len(terms)))
    ax.set_yticklabels([t.replace("HALLMARK_", "").replace("_", " ").lower()
                        .replace("tnfa", "TNFα").replace("nfkb", "NF-κB").replace("tgf beta", "TGF-β")
                        .replace("il6 jak stat3", "IL6-JAK-STAT3").replace("il2 stat5", "IL2-STAT5")
                        .replace("myc ", "MYC ").replace("e2f", "E2F").replace("g2m", "G2M").replace("kras", "KRAS")
                        .replace("p53", "p53").replace("mtorc1", "mTORC1").replace("uv ", "UV ").replace(" dn", " down")
                        .replace("pi3k akt mtor", "PI3K-AKT-mTOR").replace("epithelial mesenchymal transition", "EMT").replace("dna", "DNA").replace("v1", "v1")
                        for t in terms], fontsize=KFS)
    ax.set_xticks(xpos)
    def clab(c):
        name, rest = c.split(" (")
        st_ = name.replace(" fib.", "").split(", ")
        role = "arriving" if rest.startswith("vs 3 dpi") else "leaving"
        return f"{st_[0]}\n{st_[1]}, {role}"
    ax.set_xticklabels([clab(c) for c in cols], fontsize=KFS, rotation=90, linespacing=1.15)
    for tk, c in zip(ax.get_xticklabels(), cols):
        if not c.startswith("Myelin"):
            tk.set_fontstyle("italic")
    ax.xaxis.tick_top(); ax.tick_params(length=0, pad=1.5)
    for s in ax.spines.values():
        s.set_visible(False)
    # keys
    hbar_cmap(sh, x0 + 0.10, y0 + 0.40, 0.90, 0.06, DIV, -vmax, vmax, [-vmax, 0, vmax], [f"≤−{vmax:g}", "0", f"≥{vmax:g}"],
              "NES (pink: higher in rejected,\nnavy: higher in retained)")
    sk = sh.ax(x0 + 1.22, y0 + 0.02, 1.15, 0.50); sk.set_axis_off(); sk.set_xlim(0, 4.6); sk.set_ylim(0, 1)
    for k, (fdr, lab) in enumerate(((0.25, "0.25"), (0.05, "0.05"), (0.01, "0.01"), (0.001, "≤0.001"))):
        sk.scatter(0.5 + k * 1.1, 0.55, s=3 + 9 * (-np.log10(fdr)), c="#BDBDBD",
                   edgecolors=st.INK if fdr < 0.05 else "none", linewidths=0.45)
        sk.text(0.5 + k * 1.1, 0.12, lab, ha="center", va="center", fontsize=KFS, color=st.INK)
    sk.text(2.15, 0.98, "FDR (dot size; black ring: < 0.05)", ha="center", va="top", fontsize=KFS, color=st.INK)
    return ax


# =============================================================================================== figure
def stage_plot(a) -> None:
    out = a.out
    pdir = out / "panel_data"; pdir.mkdir(parents=True, exist_ok=True)
    st.apply()
    W, H = 7.20, 9.60
    sh = st.Sheet(W, H)
    tl = data_design(pdir)
    tr = data_transitions(pdir)
    genes = data_genes(pdir)
    dots = data_dots(pdir, genes)
    gs, terms, cols = data_gsea(out, pdir)
    cells = load_cells(out)

    # ---- row 1: a, b
    top = H - 0.06
    sh.panel("a", 0.02, top)
    panel_a(sh, 0.10, H - 2.38, 1.92, 2.18, tl)
    sh.panel("b", 2.10, top)
    panel_b(sh, cells, 2.40, H - 2.15)

    # ---- shared keys: state colours (b, c, d) and gate colours (b, c, d; e, f use the same two hues)
    ky = H - 2.88
    hs = [sq(z.LAB[g], z.COL[g]) for g in z.GROUPS]
    for hnd, g in zip(hs, z.GROUPS):
        if g in z.ITALIC:
            hnd.set_label(z.LAB[g])
    keybox(sh, 0.45, ky, 5.30, 0.40, hs, 8, title="cell state (b, c, d)")
    keybox(sh, 5.85, ky, 1.30, 0.40, [dot("retained", RET), dot("rejected", REJC), dot("other cells", BG)], 1,
           title="gate (b, c, d)")

    # ---- row 2: c, d
    y2 = H - 5.22
    sh.panel("c", 0.02, H - 2.98)
    sh.text(0.24, H - 2.98, "Where retained cells come from and go to", fontsize=st.FS_TITLE, color=st.INK, va="top")
    panel_c(sh, 1.30, y2, 2.05, 1.88, tr)
    sh.panel("d", 3.50, H - 2.98)
    sh.text(3.72, H - 2.98, "Fibroblast focus", fontsize=st.FS_TITLE, color=st.INK, va="top")
    panel_d(sh, cells, dots, 3.62, y2 - 0.20, 3.55, 2.14)

    # ---- row 3: e, f
    sh.panel("e", 0.02, H - 5.70)
    sh.text(0.24, H - 5.70, "Genes separating rejected from retained cells", fontsize=st.FS_TITLE, color=st.INK,
            va="top")
    panel_e(sh, genes, 0.42, 0.06, 3.95, H - 5.82)
    sh.panel("f", 4.48, H - 5.70)
    sh.text(4.70, H - 5.70, "Hallmark GSEA, rejected vs retained", fontsize=st.FS_TITLE, color=st.INK, va="top")
    panel_f(sh, gs, terms, cols, 4.50, 0.06, 2.65, H - 5.80)

    stem = "Figure_Zebrafish_Main"
    sh.save(out, stem, dpi=450)
    print("terms shown", len(terms), "embedding", "present" if cells is not None else "absent")

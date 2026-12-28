"""Figure 4: ConfidenceOT on the LTL331 neuroendocrine transdifferentiation PDX (GSE297328), user 2026-12-28.

Reads the section-6 rerun outputs only. No OT refit, no gate, preprocessing or cell change, one fixed joint UMAP
computed once over all 51,726 cells and reused by every panel.

  a  design: patient-derived LTL331 under the mouse kidney capsule, host castration, eight collections, scRNA-seq
  b1 the fixed joint UMAP, coloured by the authors' four states (18 clusters grouped per Sar et al. preprint)
  b2 the same UMAP, one small panel per time point, chronological
  c  retained / rejected on the same UMAP: every pair (columns) x side (rows). A middle time point appears twice,
     as target of the earlier pair and as source of the later one, and the two gates are never merged
  d  correspondence: state x state retained->retained mass per pair, with the MNN correction gate and the active
     mass printed above each; plus real coupling links on the UMAP for the pair whose gate is open
  e  the states' molecular evidence on the fixed UMAP: AR axis, NE markers, ASCL1 / FOXA2, EMT, and the authors'
     UCell panels
  f  hallmark GSEA, rejected vs retained, for the focal clusters; cell-level and exploratory, because the design
     has one tumour per time point and no biological replicate

Usage: python 23_ltl331_figure.py --version V1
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
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import Rectangle, FancyArrowPatch, Ellipse, Circle  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
_spec = importlib.util.spec_from_file_location("nbt_style", ROOT / "lineage_validation" / "app_bio_20261201" / "nbt_style.py")
st = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(st)

RES = ROOT / "results" / "app_full_20261220"
AN = RES / "analysis" / "ltl331"
OT = RES / "ot" / "ltl331"

# ---------------------------------------------------------------- the data's own vocabulary
TIMES = ["w00", "w02", "w04", "w08", "w12", "w16", "w20R", "w22R"]
TLAB = {"w00": "preCx", "w02": "2 wk", "w04": "4 wk", "w08": "8 wk", "w12": "12 wk", "w16": "16 wk",
        "w20R": "20 wk R", "w22R": "22 wk R"}
PAIRS = [("w0-2", "LTL331__w00_preCX_1__w02_2wkCX_2", "w00", "w02"),
         ("w2-4", "LTL331__w02_2wkCX_2__w04_4wkCX_1", "w02", "w04"),
         ("w4-8", "LTL331__w04_4wkCX_1__w08_8wkCX_1", "w04", "w08"),
         ("w8-12", "LTL331__w08_8wkCX_1__w12_12wkCX_2", "w08", "w12"),
         ("w12-16", "LTL331__w12_12wkCX_2__w16_16wkCX_1", "w12", "w16"),
         ("w16-20R", "LTL331__w16_16wkCX_1__w20_20wkCX_1_R", "w16", "w20R"),
         ("w20R-22R", "LTL331__w20_20wkCX_1_R__w22_22wkCX_2_R", "w20R", "w22R")]
PLAB = {k: f"{TLAB[s]}\u2192{TLAB[t]}" for k, _, s, t in PAIRS}
PSHORT = {"w0-2": "pre\u21922", "w2-4": "2\u21924", "w4-8": "4\u21928", "w8-12": "8\u219212",
          "w12-16": "12\u219216", "w16-20R": "16\u219220R", "w20R-22R": "20R\u219222R"}

# Sar et al., bioRxiv 2025.04.25.650369v2, Results, quoted in 22_ltl331_annotation_check.py. The published Genome
# Medicine version could not be read (Springer 503); the caption says so.
STATE_MAP = {11: "AR-high PRAD", 15: "AR-high PRAD",
             0: "AR-low PRAD", 2: "AR-low PRAD", 4: "AR-low PRAD", 5: "AR-low PRAD",
             6: "AR-low PRAD", 8: "AR-low PRAD", 12: "AR-low PRAD", 16: "AR-low PRAD",
             17: "Intermediate", 1: "NEPC", 3: "NEPC", 7: "NEPC", 9: "NEPC", 10: "NEPC", 13: "NEPC", 14: "NEPC"}
STATES = ["AR-high PRAD", "AR-low PRAD", "Intermediate", "NEPC"]
SCOL = {"AR-high PRAD": "#1F4E79", "AR-low PRAD": "#8FB2C6", "Intermediate": "#C9A227", "NEPC": "#A24A28"}
SLAB = {"AR-high PRAD": "AR-high PRAD", "AR-low PRAD": "AR-low PRAD",
        "Intermediate": "Intermediate\nAR-low / NE-low", "NEPC": "NEPC"}

RET, REJ, BG = "#5F666B", "#C0392B", "#E3E6E8"

# panel e: the evidence the preprint names for these states
GENES_E = [("AR", "AR axis"), ("KLK3", "AR axis"), ("NCAM1", "NE"), ("CHGA", "NE"),
           ("ASCL1", "NE subtype"), ("FOXA2", "NE subtype"), ("VIM", "EMT"), ("SNAI2", "EMT")]
PROGS_E = [("AUTHORS_canonical_annotation_AD", "AD panel"), ("AUTHORS_canonical_annotation_NE", "NE panel"),
           ("AUTHORS_canonical_annotation_EMT", "EMT panel"),
           ("AUTHORS_Fig2D_program_panel_Proliferation", "Proliferation panel")]
GENES_SHOWN = {g for g, _ in GENES_E}

# panel f: the clusters the preprint puts at the centre of the transition, each with the state it belongs to
FOCAL = [(11, "AR-high PRAD"), (4, "AR-low PRAD, pre/early EMT"), (6, "AR-low PRAD, ciliogenesis"),
         (17, "Intermediate, EMT / stem"), (10, "NEPC ASCL1-positive"), (13, "NEPC ASCL1-negative, early"),
         (7, "NEPC, terminal state"), (1, "NEPC, dominant at 22 wk")]


def load():
    hdr = pd.read_csv(AN / "cells.tsv.gz", sep="\t", nrows=0).columns
    keep = [c for c in hdr if not c.startswith("expr__") and not c.startswith("score__")]
    keep += [f"expr__{g}" for g in GENES_SHOWN if f"expr__{g}" in hdr]
    keep += [f"score__{p}" for p, _ in PROGS_E if f"score__{p}" in hdr]
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", usecols=keep, low_memory=False)
    C["state"] = C.seurat_clusters.map(STATE_MAP)
    assert C.state.notna().all(), "a cluster has no state"
    flows = {k: pd.read_csv(OT / u / "flows_seurat_clusters.tsv", sep="\t") for k, u, _, _ in PAIRS}
    fits = {k: json.load(open(OT / u / "fit.json")) for k, u, _, _ in PAIRS}
    links = {k: pd.read_csv(AN / f"links_{k}.tsv.gz", sep="\t") for k, _, _, _ in PAIRS}
    gsea = pd.read_csv(AN / "gsea_hallmark.tsv.gz", sep="\t")
    deg_i = pd.read_csv(AN / "deg_index.tsv", sep="\t")
    cj = json.load(open(AN / "cells.json"))
    return C, flows, fits, links, gsea, deg_i, cj


def gate_open(f):
    g = f["coordinates"]["gate_forward"]
    return bool(g["ref"] > g["dis"] and g["obs"] > g["dis"])


# ---------------------------------------------------------------- small drawing helpers
def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def umap_bounds(C, pad=0.03):
    x0, x1 = C.umap1.min(), C.umap1.max(); y0, y1 = C.umap2.min(), C.umap2.max()
    dx, dy = (x1 - x0) * pad, (y1 - y0) * pad
    return x0 - dx, x1 + dx, y0 - dy, y1 + dy


def umap(ax, C, box, colours, s=0.35, order=None, bg=None):
    """colours: a Series aligned to C, or an array of colour strings. bg: cells drawn first in BG."""
    blank(ax)
    if bg is not None and bg.any():
        ax.scatter(C.umap1[bg], C.umap2[bg], s=s, c=BG, linewidths=0, rasterized=True)
        C = C[~bg]; colours = colours[~bg]
    if order is not None:
        o = np.argsort(order[~bg] if bg is not None else order)
        C = C.iloc[o]; colours = np.asarray(colours)[o]
    ax.scatter(C.umap1, C.umap2, s=s, c=colours, linewidths=0, rasterized=True)
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])


def ttl(sh, x, y, s, fs=None):
    sh.text(x, y, s, fontsize=fs or st.FS_TITLE, color=st.INK, va="bottom")


# ---------------------------------------------------------------- a: design
def panel_a(sh, C, x, y, w, h):
    ax = sh.ax(x, y, w, h); blank(ax); ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    k = dict(color=st.INK, lw=st.LW_BOX, fill=False)

    # donor tumour -> mouse -> castration -> collections -> scRNA-seq
    ax.add_patch(Circle((7, 88), 4.2, **k))
    ax.text(7, 80.5, "LTL331\npatient tumour", ha="center", va="top", fontsize=st.FS_CARTOON, color=st.INK,
            linespacing=1.2)
    ax.annotate("", xy=(20, 88), xytext=(12.5, 88),
                arrowprops=dict(arrowstyle="-|>", color=st.INK, lw=st.LW_ARROW, mutation_scale=st.ARROW_MS))

    # mouse: body + kidney with the graft
    ax.add_patch(Ellipse((31, 88), 20, 11, **k))
    ax.add_patch(Ellipse((27, 88), 5.0, 3.4, **k))
    ax.add_patch(Circle((29.2, 89.0), 1.0, color=st.INK))
    ax.text(31, 80.5, "NOD-SCID host, 11th generation\ngraft under the kidney capsule",
            ha="center", va="top", fontsize=st.FS_CARTOON, color=st.INK, linespacing=1.2)

    ax.annotate("", xy=(52, 88), xytext=(42, 88),
                arrowprops=dict(arrowstyle="-|>", color=st.INK, lw=st.LW_ARROW, mutation_scale=st.ARROW_MS))
    ax.text(47, 91.5, "host\ncastration", ha="center", va="bottom", fontsize=st.FS_CARTOON, color=st.INK,
            linespacing=1.2)

    # collection + 10x
    ax.add_patch(Rectangle((52, 83.0), 21, 10, **k))
    ax.text(62, 88, "tumour collected\n10x 3\u2032 v3.1 scRNA-seq", ha="center", va="center",
            fontsize=st.FS_CARTOON_SM, color=st.INK, linespacing=1.2)

    # the timeline
    n = C.time.value_counts()
    xs = np.linspace(9, 88, len(TIMES))
    ax.plot([xs[0] - 3, xs[-1] + 3], [52, 52], color=st.INK, lw=st.LW_AXIS, solid_capstyle="butt")
    ax.annotate("", xy=(xs[-1] + 7, 52), xytext=(xs[-1] + 3, 52),
                arrowprops=dict(arrowstyle="-|>", color=st.INK, lw=st.LW_ARROW, mutation_scale=st.ARROW_MS))
    for t, xx in zip(TIMES, xs):
        col = "#A24A28" if t.endswith("R") else st.INK
        ax.plot([xx, xx], [52, 57], color=col, lw=st.LW_AXIS, solid_capstyle="butt")
        ax.add_patch(Circle((xx, 58.6), 1.5, facecolor=col, edgecolor="none"))
        ax.text(xx, 62, TLAB[t], ha="center", va="bottom", fontsize=st.FS_CARTOON, color=st.INK, rotation=0)
        ax.text(xx, 48, f"{n[t]:,}", ha="center", va="top", fontsize=st.FS_CARTOON_SM, color=st.INK)
    ax.text(50, 41, "one tumour per time point: no biological replicate", ha="center", va="top",
            fontsize=st.FS_CARTOON, color=st.INK)
    ax.text(0.5, 48, "cells", ha="left", va="top", fontsize=st.FS_CARTOON_SM, color=st.INK)
    ax.text(xs[-1] + 8, 56, "time", ha="center", va="bottom", fontsize=st.FS_CARTOON, color=st.INK)

    # the seven fitted pairs, as brackets under the timeline
    ax.text(50, 33, "seven adjacent-pair ConfidenceOT fits, all 51,726 cells", ha="center", va="top",
            fontsize=st.FS_CARTOON, color=st.INK)
    for i in range(len(TIMES) - 1):
        xa, xb = xs[i], xs[i + 1]
        yy = 24 - (i % 2) * 6
        ax.annotate("", xy=(xb - 0.6, yy), xytext=(xa + 0.6, yy),
                    arrowprops=dict(arrowstyle="-|>", color=st.RULE, lw=st.LW_ARROW, mutation_scale=st.ARROW_MS))
        ax.plot([xa, xa], [yy, 50], color=st.GUIDE, lw=st.LW_GUIDE, zorder=0)
        ax.plot([xb, xb], [yy, 50], color=st.GUIDE, lw=st.LW_GUIDE, zorder=0)
    ax.text(50, 4, "a middle time point is fitted twice: as the target of one pair\nand the source of the next",
            ha="center", va="bottom", fontsize=st.FS_CARTOON, color=st.INK, linespacing=1.25)


# ---------------------------------------------------------------- b
def panel_b1(sh, C, box, x, y, w, h):
    ax = sh.ax(x, y, w, h)
    umap(ax, C, box, C.state.map(SCOL).to_numpy(), s=0.5)
    return ax


def panel_b2(sh, C, box, x, y, s, g):
    for i, t in enumerate(TIMES):
        ax = sh.ax(x + i * (s + g), y, s, s)
        m = (C.time == t).to_numpy()
        umap(ax, C, box, C.state.map(SCOL).to_numpy(), s=0.25, bg=~m)
        ax.set_title(f"{TLAB[t]}  n={m.sum():,}", fontsize=st.FS_SUB, color=st.INK, pad=1.4)


# ---------------------------------------------------------------- c
def panel_c(sh, C, box, x, y, s, g):
    rows = []
    for j, side in enumerate(("source", "target")):
        for i, (k, _, ts, tt) in enumerate(PAIRS):
            t = ts if side == "source" else tt
            col = f"retained__{k}__{side}"
            ax = sh.ax(x + i * (s + g), y - j * (s + g + 0.13), s, s)
            v = C[col].to_numpy()
            m = ~pd.isna(v)
            cols = np.where(np.where(m, v, False).astype(bool), RET, REJ)
            umap(ax, C, box, cols, s=0.25, bg=~m)
            rej = int((~v[m].astype(bool)).sum()); tot = int(m.sum())  # noqa: E702
            ax.set_title(f"{TLAB[t]}  {100 * rej / tot:.0f}% rej", fontsize=st.FS_SUB, color=st.INK, pad=1.4)
            rows.append({"pair": k, "side": side, "time": t, "cells": tot, "rejected": rej,
                         "rejected_fraction": rej / tot})
        sh.text(x - 0.07, y - j * (s + g + 0.13) + s / 2, side, fontsize=st.FS_AXLAB, color=st.INK,
                rotation=90, ha="center", va="center")
    for i, (k, _, _, _) in enumerate(PAIRS):
        sh.text(x + i * (s + g) + s / 2, y + s + 0.17, PLAB[k], fontsize=st.FS_SUB, color=st.INK, ha="center")
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- d
def state_flow(flows, k):
    """4x4 active retained->retained mass between states, and its row-normalised form."""
    F = flows[k]
    F = F[F.support == "active"].copy()
    F["s"] = F.source_group.map(STATE_MAP); F["t"] = F.target_group.map(STATE_MAP)
    M = F.pivot_table(index="s", columns="t", values="mass", aggfunc="sum").reindex(
        index=STATES, columns=STATES).fillna(0.0)
    return M


def panel_d(sh, fits, flows, x, y, cw, rh, g):
    ims, tabs = [], []
    for i, (k, _, _, _) in enumerate(PAIRS):
        M = state_flow(flows, k)
        tot = M.to_numpy().sum()
        R = M.div(M.sum(1).replace(0, np.nan), axis=0)
        ax = sh.ax(x + i * (4 * cw + g), y, 4 * cw, 4 * rh)
        cmap = plt.get_cmap("Blues").copy(); cmap.set_bad(BG)       # grey = the source state sends no mass at all
        im = ax.imshow(np.ma.masked_invalid(R.to_numpy()), cmap=cmap, vmin=0, vmax=1, aspect="auto")
        ims.append(im)
        ax.set_xticks(range(4)); ax.set_yticks(range(4))
        ax.set_xticklabels(["AR-h", "AR-l", "Int", "NE"], fontsize=st.FS_MIN, color=st.INK, rotation=90)
        ax.set_yticklabels(["AR-h", "AR-l", "Int", "NE"] if i == 0 else [], fontsize=st.FS_MIN, color=st.INK)
        ax.tick_params(length=1.0, width=st.LW_AXIS, pad=1.0)
        for s in ax.spines.values():
            s.set_linewidth(st.LW_AXIS); s.set_color(st.RULE)
        am = fits[k]["active_mass"]; op = gate_open(fits[k])
        ax.set_title(f"{PSHORT[k]}\nMNN {'open' if op else 'closed'}\nactive {am:.3f}",
                     fontsize=st.FS_MIN, color=st.INK, pad=1.6, linespacing=1.3)
        if am < 0.10:                      # declared in CELL_AUDIT 9.6 before the figure was drawn
            ax.add_patch(Rectangle((-0.5, -0.5), 4, 4, facecolor="none", edgecolor=REJ, lw=0.8, zorder=5))
        T = M.reset_index(names="source_state").melt(id_vars="source_state", var_name="target_state",
                                                      value_name="mass")
        Rm = R.reset_index(names="source_state").melt(id_vars="source_state", var_name="target_state",
                                                      value_name="row_share")
        T = T.merge(Rm, on=["source_state", "target_state"], how="left")
        T["pair"] = k
        T["active_mass_of_pair"] = tot
        tabs.append(T)
    return ims[-1], pd.concat(tabs, ignore_index=True)


def panel_d_links(sh, C, links, fits, box, x, y, w, h, k, nmax=120):
    ax = sh.ax(x, y, w, h); blank(ax)
    ends = {p[0]: (p[2], p[3]) for p in PAIRS}[k]
    sub = C[C.time.isin(list(ends))]
    ax.scatter(C.umap1, C.umap2, s=0.18, c=BG, linewidths=0, rasterized=True)
    ax.scatter(sub.umap1, sub.umap2, s=0.22, c=sub.state.map(SCOL).to_numpy(), linewidths=0, rasterized=True)
    L = links[k].nlargest(nmax, "mass")
    pos = C.set_index("cell_id")[["umap1", "umap2"]]
    ok = L.source_id.isin(pos.index) & L.target_id.isin(pos.index)
    L = L[ok]
    segs = [[(pos.umap1[a], pos.umap2[a]), (pos.umap1[b], pos.umap2[b])]
            for a, b in zip(L.source_id, L.target_id)]
    lw = 0.12 + 0.9 * (L.mass / L.mass.max()).to_numpy()
    ax.add_collection(LineCollection(segs, colors=st.INK, linewidths=lw, alpha=0.55, zorder=3))
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
    op = gate_open(fits[k]); am = fits[k]["active_mass"]
    ax.set_title(f"{PLAB[k]}\nMNN {'open' if op else 'closed'} \u00b7 active mass {am:.3f}\n"
                 f"{len(L)} largest retained\u2192retained links",
                 fontsize=st.FS_MIN, color=st.INK, pad=1.6, linespacing=1.3)
    return len(L)


# ---------------------------------------------------------------- e
def panel_e(sh, C, box, x, y, s, g, ncol=6):
    items = [(f"expr__{gname}", f"{gname}", grp) for gname, grp in GENES_E] + \
            [(f"score__{p}", lab, "UCell panel") for p, lab in PROGS_E]
    items = [it for it in items if it[0] in C.columns]
    scales = []
    for i, (col, lab, grp) in enumerate(items):
        r, c = divmod(i, ncol)
        ax = sh.ax(x + c * (s + g), y - r * (s + g + 0.11), s, s)
        v = C[col].to_numpy().astype(float)
        hi = np.nanpercentile(v, 99) if np.isfinite(v).any() else 1.0
        lo = np.nanpercentile(v, 1)
        o = np.argsort(v)
        blank(ax)
        ax.scatter(C.umap1.to_numpy()[o], C.umap2.to_numpy()[o], s=0.22, c=v[o], cmap="magma_r",
                   vmin=lo, vmax=max(hi, lo + 1e-9), linewidths=0, rasterized=True)
        ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
        # Each panel carries its own range, so the range is written on the panel and there is no shared bar:
        # one colour bar would imply one scale across genes and scores, which is not what is drawn.
        ax.set_title(f"{lab}\n{grp}", fontsize=st.FS_SUB, color=st.INK, pad=1.4, linespacing=1.2)
        ax.text(0.98, 0.02, f"{lo:.1f}\u2013{hi:.1f}", transform=ax.transAxes, ha="right", va="bottom",
                fontsize=st.FS_MIN, color=st.INK)
        scales.append({"panel": lab, "column": col, "p1": float(lo), "p99": float(hi)})
    return pd.DataFrame(scales), len(items)


# ---------------------------------------------------------------- f
def gsea_matrix(gsea, nsets=12):
    G = gsea[(gsea.label == "seurat_clusters") & (gsea.level == "cells")].copy()
    G["cluster"] = G.value.astype(int)
    G = G[G.cluster.isin([c for c, _ in FOCAL])]
    G["col"] = G.pair.map(PSHORT) + " " + G.side.str[0] + " c" + G.cluster.astype(str)
    order = {k: i for i, (k, _, _, _) in enumerate(PAIRS)}
    G["_o"] = (G.pair.map(order) * 1000 + (G.side == "target") * 100 + G.cluster)
    cols = G.sort_values("_o").col.drop_duplicates().tolist()
    top = (G[G.fdr < 0.05].groupby("Term").NES.apply(lambda v: np.abs(v).mean())
           .sort_values(ascending=False).head(nsets).index.tolist())
    M = G[G.Term.isin(top)].pivot_table(index="Term", columns="col", values="NES", aggfunc="mean")
    F = G[G.Term.isin(top)].pivot_table(index="Term", columns="col", values="fdr", aggfunc="min")
    cols = [c for c in cols if c in M.columns]
    return M.reindex(index=top, columns=cols), F.reindex(index=top, columns=cols), G


def panel_f(sh, gsea, x, y, cw, rh):
    M, F, G = gsea_matrix(gsea)
    ax = sh.ax(x, y, cw * M.shape[1], rh * M.shape[0])
    v = np.nanmax(np.abs(M.to_numpy())) if M.size else 1.0
    im = ax.imshow(M.to_numpy(), cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
    ax.set_xticks(range(M.shape[1])); ax.set_yticks(range(M.shape[0]))
    ax.set_xticklabels(list(M.columns), fontsize=st.FS_MIN, color=st.INK, rotation=90)
    ax.set_yticklabels([t.replace("HALLMARK_", "").replace("_", " ").title() for t in M.index],
                       fontsize=st.FS_MIN, color=st.INK)
    ax.tick_params(length=1.0, width=st.LW_AXIS, pad=1.0)
    for s in ax.spines.values():
        s.set_linewidth(st.LW_AXIS); s.set_color(st.RULE)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(F.iat[i, j]) and F.iat[i, j] < 0.05:
                ax.plot(j, i, marker="o", ms=1.4, color=st.INK, mec="none")
    return im, M, F, G


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    a = ap.parse_args()
    out = RES / "figures" / "ltl331" / a.version
    out.mkdir(parents=True, exist_ok=True)
    sd = out / "source_data"; sd.mkdir(exist_ok=True)

    C, flows, fits, links, gsea, deg_i, cj = load()
    assert len(C) == 51726, len(C)
    assert cj["cells"] == 51726
    box = umap_bounds(C)
    st.apply()
    # deliverable: the joint UMAP itself, cell by cell, so every panel can be re-checked against it
    C[["cell_id", "time", "seurat_clusters", "state", "umap1", "umap2"]].to_csv(
        sd / "joint_umap_coordinates.tsv.gz", sep="\t", index=False)

    W, H = 7.20, 9.90
    sh = st.Sheet(W, H)

    # Layout is allocated from the top as explicit blocks so that no two panels can collide.
    # ---- row 1: a (design) and b (joint UMAP)
    r1h = 2.25
    y1 = H - 0.12 - r1h
    panel_a(sh, C, 0.10, y1, 3.95, r1h)
    sh.panel("a", 0.02, H - 0.12)
    panel_b1(sh, C, box, 4.32, y1 + 0.05, 2.00, 2.00)
    sh.panel("b", 4.18, H - 0.12)
    kb = sh.ax(6.42, y1 + 0.60, 0.72, 1.10); blank(kb); kb.set_xlim(0, 1); kb.set_ylim(0, 1)
    for i, state in enumerate(STATES):
        kb.scatter([0.07], [0.90 - i * 0.26], s=11, c=SCOL[state], linewidths=0)
        kb.text(0.19, 0.90 - i * 0.26, SLAB[state], va="center", fontsize=st.FS_MIN, color=st.INK,
                linespacing=1.15)
    ttl(sh, 4.32, y1 + 2.10, "joint UMAP, all 51,726 cells, authors' states")

    # ---- row 2: b2, the same UMAP per time point
    b2s = 0.70
    y2 = y1 - 0.14 - 0.14 - b2s
    panel_b2(sh, C, box, 0.32, y2, b2s, 0.115)
    ttl(sh, 0.12, y2 + b2s + 0.16, "the same UMAP, one time point at a time (cells of other times in light grey)")

    # ---- row 3: c, retained / rejected for every pair and side
    cs = 0.70
    y3top = y2 - 0.14 - 0.16 - 0.13 - cs          # y of the upper (source) sub-row
    Rt = panel_c(sh, C, box, 0.34, y3top, cs, 0.115)
    Rt.to_csv(sd / "c_rejected_per_pair_side.tsv", sep="\t", index=False)
    sh.panel("c", 0.02, y3top + cs + 0.30)
    ttl(sh, 0.18, y3top + cs + 0.30,
        "retained and rejected cells of every pair \u00d7 side \u00b7 a middle time point carries two "
        "independent gates and they are never merged")
    y3bot = y3top - (cs + 0.115 + 0.13)
    kc = sh.ax(6.02, y3bot + 0.12, 1.10, 0.46); blank(kc); kc.set_xlim(0, 1); kc.set_ylim(0, 1)
    for i, (c, t) in enumerate(((RET, "retained"), (REJ, "rejected"), (BG, "cell of another time"))):
        kc.scatter([0.06], [0.82 - i * 0.30], s=11, c=c, linewidths=0)
        kc.text(0.17, 0.82 - i * 0.30, t, va="center", fontsize=st.FS_MIN, color=st.INK)

    # ---- row 4: d, state-level correspondence
    dcell = 0.115
    y4 = y3bot - 0.30 - 0.26 - 4 * dcell
    im_d, Td = panel_d(sh, fits, flows, 0.50, y4, dcell, dcell, 0.38)
    Td.to_csv(sd / "d_state_flows.tsv", sep="\t", index=False)
    sh.panel("d", 0.02, y4 + 4 * dcell + 0.44)
    ttl(sh, 0.18, y4 + 4 * dcell + 0.44,
        "state \u2192 state retained\u2192retained mass, each pair row-normalised "
        "(red frame: active mass < 0.10, declared before drawing)")
    cax = sh.ax(6.82, y4 + 0.04, 0.045, 0.38)
    cb = plt.colorbar(im_d, cax=cax); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=st.FS_MIN, length=1.5, color=st.RULE, labelcolor=st.INK)
    cb.set_label("share of row", fontsize=st.FS_MIN, labelpad=1, color=st.INK)
    kd = sh.ax(6.74, y4 - 0.20, 0.46, 0.14); blank(kd); kd.set_xlim(0, 1); kd.set_ylim(0, 1)
    kd.add_patch(Rectangle((0.0, 0.25), 0.22, 0.5, facecolor=BG, edgecolor="none"))
    kd.text(0.28, 0.5, "no mass", va="center", fontsize=st.FS_MIN, color=st.INK)

    # ---- row 5: real coupling links (one open gate, one near-empty) and e, the molecular evidence
    es = 0.56
    y5top = y4 - 0.24 - 0.22 - 0.16 - es
    nl_open = panel_d_links(sh, C, links, fits, box, 0.22, y5top - 0.50, 1.08, 1.08, "w2-4")
    nl_empty = panel_d_links(sh, C, links, fits, box, 1.38, y5top - 0.50, 1.08, 1.08, "w16-20R")
    Esc, ne = panel_e(sh, C, box, 2.66, y5top, es, 0.095, ncol=6)
    Esc.to_csv(sd / "e_panel_scales.tsv", sep="\t", index=False)
    sh.panel("e", 2.52, y5top + es + 0.30)
    ttl(sh, 2.66, y5top + es + 0.30, "marker and programme evidence, same UMAP \u00b7 dark = high")
    sh.text(2.66, y5top + es + 0.18, "each panel has its own range (1st\u201399th percentile), printed in its "
                                     "corner; there is no shared colour bar",
            fontsize=st.FS_MIN, color=st.INK, va="bottom")
    ttl(sh, 0.22, y5top + es + 0.30, "two pairs in full: real coupling links")

    # ---- row 6: f, hallmark GSEA
    frh = 0.058
    y6 = 0.52
    im_f, Mf, Ff, Gf = panel_f(sh, gsea, 1.30, y6, 0.060, frh)
    Mf.to_csv(sd / "f_gsea_nes.tsv", sep="\t"); Ff.to_csv(sd / "f_gsea_fdr.tsv", sep="\t")
    sh.panel("f", 0.02, y6 + frh * Mf.shape[0] + 0.14)
    ttl(sh, 0.18, y6 + frh * Mf.shape[0] + 0.14,
        "hallmark GSEA, rejected vs retained within one time point, pair side and author cluster \u00b7 "
        "cell level, exploratory: one tumour per time point, so no replicate test exists")
    fax = sh.ax(1.30 + 0.060 * Mf.shape[1] + 0.12, y6, 0.045, 0.40)
    cbf = plt.colorbar(im_f, cax=fax); cbf.outline.set_visible(False)
    cbf.ax.tick_params(labelsize=st.FS_MIN, length=1.5, color=st.RULE, labelcolor=st.INK)
    cbf.set_label("NES", fontsize=st.FS_MIN, labelpad=1, color=st.INK)
    sh.text(1.30 + 0.060 * Mf.shape[1] + 0.12, y6 + 0.52, "dot: FDR < 0.05", fontsize=st.FS_MIN, color=st.INK)

    sh.save(out, "Figure4_ltl331", dpi=400)
    json.dump({"version": a.version, "cells": int(len(C)),
               "state_map_source": "Sar et al., bioRxiv 2025.04.25.650369v2; Genome Medicine version unreachable",
               "pairs": {k: {"mnn_gate": "open" if gate_open(fits[k]) else "closed",
                             "active_mass": fits[k]["active_mass"],
                             "source_rejected": fits[k]["dense"]["source_rejected"],
                             "target_rejected": fits[k]["dense"]["target_rejected"]} for k, _, _, _ in PAIRS},
               "links_drawn": {"w2-4": nl_open, "w16-20R": nl_empty}, "e_panels": ne, "gsea_sets_shown": list(Mf.index),
               "gsea_columns": list(Mf.columns)},
              open(out / "figure_provenance.json", "w"), indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()

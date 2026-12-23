"""UMAP-centred figure for the Franca et al. 2024 HGSOC PDX application (GSE247690): panels a-h, one PDF and one PNG
per panel (project rule 2026-10-29). Style: app_bio_20261201/nbt_style.py.

    python -I 11_franca_pdx_figure.py --analysis <analysis dir> --ot <ot/franca_pdx> --out <fig dir> --version v1

Reads only what 10_application_tables.py wrote for franca_per and franca_res and the per-unit fit.json of 02_ot.py.
Nothing is refitted, no cell is dropped, no threshold is invented here.

  a  design of the two published experiments and the 11 fitted pairs (schematic)
  b  persistence joint UMAP: condition, the authors' clusters 0-4, and cluster composition per dose
  c  persistence gates: rejected fraction per pair and side, the gate on the UMAP, dose trend of the authors' modules
  d  resistance joint UMAP: condition, the authors' clusters 5-9, and cluster composition per condition
  e  resistance gates and the real OT links, drawn from the rebuilt coupling
  f  SOX17 and CD44 on the UMAP and per condition
  g  rejected versus retained volcano
  h  hallmark GSEA and the authors' module scores
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "app_bio_20261201"))
import nbt_style as S  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402

PER_ORDER = ["per_V", "per_D1", "per_D2", "per_D3", "per_D4"]
PER_LABEL = {"per_V": "Vehicle", "per_D1": "0.13", "per_D2": "0.23", "per_D3": "0.33", "per_D4": "0.66"}
RES_ORDER = ["res_V", "res_R1", "res_R3V", "res_R3"]
RES_LABEL = {"res_V": "Vehicle P1", "res_R1": "R1 (P1)", "res_R3V": "R3.V (P3 vehicle)", "res_R3": "R3 (P3)"}
PER_COL = {"per_V": "#3C6E9E", "per_D1": "#8FB2C6", "per_D2": "#D9B48A", "per_D3": "#C0803C", "per_D4": "#A24A28"}
RES_COL = {"res_V": "#3C6E9E", "res_R1": "#C0803C", "res_R3V": "#4E8A6B", "res_R3": "#A24A28"}
# the authors' clusters live on their own axes and key; a violet-teal family, so no cluster swatch can be mistaken
# for a condition swatch of the blue-to-brick treatment ramp
CL_COL = ["#3F3A6E", "#7A6FB5", "#1F6F6F", "#6FBFA8", "#A05FA8",
          "#3F3A6E", "#7A6FB5", "#1F6F6F", "#6FBFA8", "#A05FA8"]
GATE_COL = {True: "#5F666B", False: "#C0392B"}          # retained (majority) / rejected (highlight)
NOCALL = "#E3E6E8"                                       # cell not on this side of the pair
MOD_COL = {"A": "#2C6E9B", "B": "#4E8A6B", "C": "#C9A227", "D": "#A24A28", "E": "#7D3C98", "F": "#37536B"}
MODULES = [f"score__AUTHORS_Module_{m}" for m in "ABCDEF"]

EXP = {
    "per": dict(ds="franca_per", order=PER_ORDER, label=PER_LABEL, col=PER_COL, clusters=list("01234"),
                pairs=["V-D1", "V-D2", "V-D3", "V-D4", "D1-D2", "D2-D3", "D3-D4"],
                primary=["V-D1", "V-D2", "V-D3", "V-D4"], axis="talazoparib dose (mg kg$^{-1}$)",
                short="Persistence", title="Persistence (dose response)"),
    "res": dict(ds="franca_res", order=RES_ORDER, label=RES_LABEL, col=RES_COL, clusters=list("56789"),
                pairs=["V-R1", "V-R3", "R1-R3", "R3V-R3"], primary=["V-R1", "V-R3", "R1-R3", "R3V-R3"],
                axis="tumour", short="Resistance", title="Resistance (serial passaging)"),
}
UNIT_OF = {"V-D1": "FrancaPDX_per_V_to_D1", "V-D2": "FrancaPDX_per_V_to_D2", "V-D3": "FrancaPDX_per_V_to_D3",
           "V-D4": "FrancaPDX_per_V_to_D4", "D1-D2": "FrancaPDX_per_D1_to_D2", "D2-D3": "FrancaPDX_per_D2_to_D3",
           "D3-D4": "FrancaPDX_per_D3_to_D4", "V-R1": "FrancaPDX_res_V_to_R1", "V-R3": "FrancaPDX_res_V_to_R3",
           "R1-R3": "FrancaPDX_res_R1_to_R3", "R3V-R3": "FrancaPDX_res_R3V_to_R3"}
SIDE_TIME = {}   # (key, pair, side) -> condition, filled at load


def tobool(x):
    return pd.Series(x).astype(str).str.lower().isin(["true", "1", "1.0"]).to_numpy()


def load(a, key):
    e = dict(EXP[key])
    d = a.analysis / e["ds"]
    C = pd.read_csv(d / "cells.tsv.gz", sep="\t", low_memory=False)
    C["time"] = C["time"].astype(str)
    C["author_cluster"] = C["author_cluster"].fillna("non_G1").astype(str).replace({"nan": "non_G1", "": "non_G1"})
    C["is_g1"] = tobool(C["is_g1"])
    G = pd.read_csv(d / "gates_per_side.tsv", sep="\t")
    for _, r in G.iterrows():
        SIDE_TIME[(key, str(r["pair"]), str(r["side"]))] = str(r["time"])
    out = dict(key=key, cells=C, gates=G, dir=d, **e)
    for n, f in (("deg", "deg_cells.tsv.gz"), ("degpb", "deg_pseudobulk.tsv.gz"), ("gsea", "gsea_hallmark.tsv.gz"),
                 ("sets", "gene_sets_scored.tsv"), ("degidx", "deg_index.tsv")):
        p = d / f
        out[n] = pd.read_csv(p, sep="\t", low_memory=False) if p.exists() and p.stat().st_size > 20 else pd.DataFrame()
    out["links"] = {k: pd.read_csv(d / f"links_{k}.tsv.gz", sep="\t") for k in e["pairs"]
                    if (d / f"links_{k}.tsv.gz").exists()}
    out["fit"] = {k: json.loads((a.ot / UNIT_OF[k] / "fit.json").read_text()) for k in e["pairs"]
                  if (a.ot / UNIT_OF[k] / "fit.json").exists()}
    return out


def gate(C, pair, side):
    """Boolean gate for the cells on that side, NaN elsewhere -> returned as a float column."""
    c = f"retained__{pair}__{side}"
    if c not in C:
        return np.full(len(C), np.nan)
    v = C[c]
    out = np.full(len(C), np.nan)
    m = v.notna() & (v.astype(str).str.lower() != "")
    out[m.to_numpy()] = tobool(v[m]).astype(float)
    return out


def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def umap(ax, C, colours, size=1.1, alpha=0.9, xlab=True):
    ax.scatter(C.umap1.to_numpy(), C.umap2.to_numpy(), s=size, c=colours, linewidths=0, alpha=alpha, rasterized=True)
    blank(ax)
    if xlab:
        ax.set_xlabel("UMAP 1", fontsize=S.FS_AXLAB, labelpad=1)
        ax.set_ylabel("UMAP 2", fontsize=S.FS_AXLAB, labelpad=1)


def dotkey(sh, x, y, items, step=0.78, fs=None):
    fs = fs or S.FS_TICK
    for i, (lab, col) in enumerate(items):
        sh.text(x + i * step, y, "\u25CF", color=col, fontsize=fs + 1.5, va="center", ha="left")
        sh.text(x + i * step + 0.085, y, lab, color=S.INK, fontsize=fs, va="center", ha="left")


def box(ax, x, y, w, h, label, col, sub=None, ls="-", alpha=1.0):
    ax.add_patch(plt.Rectangle((x, y), w, h, facecolor=col, edgecolor=S.INK, lw=S.LW_BOX, alpha=alpha, ls=ls))
    ax.text(x + w / 2, y + h * (0.62 if sub else 0.5), label, ha="center", va="center", fontsize=S.FS_CARTOON,
            color="white" if alpha > 0.6 else S.INK)
    if sub:
        ax.text(x + w / 2, y + h * 0.26, sub, ha="center", va="center", fontsize=S.FS_CARTOON_SM,
                color="white" if alpha > 0.6 else S.INK)


def arrow(ax, x0, y0, x1, y1, col=S.INK, ls="-", lw=None):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=col, lw=lw or S.LW_ARROW, linestyle=ls,
                                shrinkA=1, shrinkB=1, mutation_scale=S.ARROW_MS))


# --------------------------------------------------------------------------------------------------------- panel a
def tree(ax, x0, ytop, centres, rise=4):
    """One parent node fanning to the box centres: a riser, a horizontal bus, and a drop per box."""
    ax.plot([x0, x0], [ytop + rise / 2, ytop + rise], color=S.SUBTLE, lw=S.LW_ARROW, solid_capstyle="round")
    ax.plot([x0, max(centres)], [ytop + rise, ytop + rise], color=S.SUBTLE, lw=S.LW_ARROW, solid_capstyle="round")
    for c in centres:
        arrow(ax, c, ytop + rise, c, ytop, col=S.SUBTLE)


def panel_a(D, out):
    """The two published experiments. The dose arms are parallel cohorts of mice, not a sequence, so the schematic
    shows the branching only; the fitted pairs are listed beneath each design."""
    H = 3.70
    sh = S.Sheet(7.2, H)
    ax = sh.ax(0.05, 0.05, 7.10, H - 0.42)
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); blank(ax)
    sh.panel("a", 0.03, H - 0.05)
    sh.text(0.30, H - 0.09, "Study design (schematic) and the 11 fitted ConfidenceOT pairs; cell counts are data",
            fontsize=S.FS_TITLE, va="top", ha="left", color=S.INK)
    nper = D["per"]["cells"].groupby("time").size()
    nres = D["res"]["cells"].groupby("time").size()
    ARR = "\u2192"

    ax.text(0, 99, "Persistence (dose response): five parallel cohorts of two mice; talazoparib five days a week; "
            "tumours collected after 50\u201357 days, vehicles at the humane endpoint",
            fontsize=S.FS_AXLAB, va="top", ha="left", color=S.INK)
    box(ax, 0, 76, 17, 11, "HGSOC PDX", "#FFFFFF", sub="BRCA2 mutant", alpha=0.0)
    ax.add_patch(plt.Rectangle((0, 76), 17, 11, facecolor="none", edgecolor=S.INK, lw=S.LW_BOX))
    xs = [23, 38, 53, 68, 83]; w = 14
    for x, c in zip(xs, PER_ORDER):
        box(ax, x, 76, w, 11, "Vehicle" if c == "per_V" else f"{c[-2:]}   {PER_LABEL[c]}", PER_COL[c],
            sub=f"{nper.get(c, 0):,} cells")
    tree(ax, 8.5, 87, [x + w / 2 for x in xs])
    ax.text(0, 70, "doses in mg kg$^{-1}$", fontsize=S.FS_CARTOON_SM, va="center", ha="left", color=S.SUBTLE)
    for i, c in enumerate(PER_ORDER[1:]):
        x = 23 + i * 19
        ax.text(x, 70, f"Vehicle {ARR} {c[-2:]}", fontsize=S.FS_CARTOON_SM, va="center", ha="left", color="#1F4E79")
    ax.text(0, 64, f"fitted pairs, primary: Vehicle {ARR} each dose (4).   auxiliary: D1 {ARR} D2, D2 {ARR} D3, "
            f"D3 {ARR} D4 (3) \u2014 a correspondence between cohorts, not a time course.",
            fontsize=S.FS_CARTOON_SM, va="center", ha="left", color=S.INK)

    ax.text(0, 56, "Resistance (serial passaging): talazoparib 0.33 mg kg$^{-1}$; passage 1 gave remission, a drug "
            "holiday, relapse, and no response on re-treatment", fontsize=S.FS_AXLAB, va="top", ha="left", color=S.INK)
    for x, lab in ((0, "passage 1"), (38, "passage 2"), (72, "passage 3")):
        ax.text(x, 48, lab, fontsize=S.FS_CARTOON_SM, va="center", ha="left", color=S.SUBTLE)
    box(ax, 0, 31, 21, 11, "Vehicle (V1, V2)", RES_COL["res_V"], sub=f"{nres.get('res_V', 0):,} cells")
    box(ax, 0, 16, 21, 11, "R1 (R1.1, R1.2)", RES_COL["res_R1"], sub=f"{nres.get('res_R1', 0):,} cells")
    ax.add_patch(plt.Rectangle((38, 23), 18, 11, facecolor="none", edgecolor=S.SUBTLE, lw=S.LW_BOX, ls="--"))
    ax.text(47, 30.5, "R2", ha="center", va="center", fontsize=S.FS_CARTOON, color=S.INK)
    ax.text(47, 26.0, "not sequenced", ha="center", va="center", fontsize=S.FS_CARTOON_SM, color=S.SUBTLE)
    box(ax, 72, 31, 26, 11, "R3.V  passage-3 vehicle", RES_COL["res_R3V"], sub=f"{nres.get('res_R3V', 0):,} cells")
    box(ax, 72, 16, 26, 11, "R3 (R3.1, R3.2)", RES_COL["res_R3"], sub=f"{nres.get('res_R3', 0):,} cells")
    arrow(ax, 21, 21.5, 38, 27, col=S.SUBTLE, ls="--")
    ax.text(22, 24.0, "R1* re-implanted", fontsize=S.FS_CARTOON_SM, va="bottom", ha="left", color=S.SUBTLE)
    arrow(ax, 56, 29, 72, 35, col=S.SUBTLE, ls="--")
    arrow(ax, 56, 28, 72, 22, col=S.SUBTLE, ls="--")
    ax.text(0, 9.5, "fitted pairs:", fontsize=S.FS_CARTOON_SM, va="center", ha="left", color=S.INK)
    for i, t in enumerate((f"Vehicle {ARR} R1", f"Vehicle {ARR} R3", f"R1 {ARR} R3", f"R3.V {ARR} R3")):
        ax.text(13 + i * 20, 9.5, t, fontsize=S.FS_CARTOON_SM, va="center", ha="left", color="#1F4E79")
    ax.text(0, 3, "R3.V is the vehicle arm of passage 3 inside the resistant lineage, not the passage-1 vehicle, so "
            f"Vehicle {ARR} R3 and R3.V {ARR} R3 ask different questions.",
            fontsize=S.FS_CARTOON_SM, va="center", ha="left", color=S.INK)
    sh.save(out, "panel_a_design")


# ------------------------------------------------------------------------------------------------------ panels b/d
def panel_umap(D, out, key, letter, stem):
    d = D[key]; C = d["cells"]
    sh = S.Sheet(7.2, 2.70)
    sh.panel(letter, 0.03, 2.65)
    sh.text(0.30, 2.61, f"{d['title']}: joint UMAP of all {len(C):,} cells of the experiment "
            f"(one embedding, no subsampling)", fontsize=S.FS_TITLE, va="top", ha="left", color=S.INK)
    a1 = sh.ax(0.25, 0.46, 1.95, 1.72)
    umap(a1, C, [d["col"].get(t, NOCALL) for t in C.time])
    a1.set_title("condition", fontsize=S.FS_AXLAB, pad=2)
    a2 = sh.ax(2.55, 0.46, 1.95, 1.72)
    cc = [CL_COL[int(x)] if x in d["clusters"] else NOCALL for x in C.author_cluster]
    o = np.argsort([0 if x == "non_G1" else 1 for x in C.author_cluster])
    a2.scatter(C.umap1.to_numpy()[o], C.umap2.to_numpy()[o], s=1.1, c=[cc[i] for i in o], linewidths=0,
               alpha=0.9, rasterized=True)
    blank(a2); a2.set_xlabel("UMAP 1", fontsize=S.FS_AXLAB, labelpad=1)
    a2.set_title("authors' clusters (G1 cells only)", fontsize=S.FS_AXLAB, pad=2)
    a3 = sh.ax(5.20, 0.46, 1.70, 1.72)
    comp = (C.groupby(["time", "author_cluster"]).size().unstack(fill_value=0).reindex(d["order"]).fillna(0))
    cols = [c for c in d["clusters"] if c in comp.columns] + (["non_G1"] if "non_G1" in comp.columns else [])
    comp = comp[cols]
    frac = comp.div(comp.sum(1), axis=0)
    bottom = np.zeros(len(frac))
    for c in cols:
        col = CL_COL[int(c)] if c != "non_G1" else NOCALL
        a3.bar(np.arange(len(frac)), frac[c].to_numpy(), bottom=bottom, color=col, width=0.72, linewidth=0)
        bottom += frac[c].to_numpy()
    a3.set_xticks(np.arange(len(frac))); a3.set_xticklabels([d["label"][t] for t in frac.index], fontsize=S.FS_TICK,
                                                            rotation=0 if key == "per" else 30,
                                                            ha="center" if key == "per" else "right")
    a3.set_ylim(0, 1); a3.set_yticks([0, 0.5, 1]); S.tidy(a3)
    a3.set_ylabel("fraction of cells", fontsize=S.FS_AXLAB, labelpad=2)
    a3.set_xlabel(d["axis"], fontsize=S.FS_AXLAB, labelpad=2)
    dotkey(sh, 0.25, 0.24, [(d["label"][t].replace("\n", " "), d["col"][t]) for t in d["order"]], step=0.98)
    dotkey(sh, 0.25, 0.09, [(f"cluster {c}", CL_COL[int(c)]) for c in d["clusters"]] +
           [("not in the authors' G1 set (S or G2M)", NOCALL)], step=0.78)
    sh.save(out, stem)


# --------------------------------------------------------------------------------------------------------- panel c/e
def rejected_table(d):
    G = d["gates"].copy()
    G["rejected_fraction"] = G.rejected / G.cells
    return G


def panel_gates(D, out, key, letter, stem):
    d = D[key]; C = d["cells"]; G = rejected_table(d)
    npair = len(d["pairs"])
    H = 3.25
    sh = S.Sheet(7.2, H)
    sh.panel(letter, 0.03, H - 0.05)
    sh.text(0.30, H - 0.09, f"{d['title']}: which cells ConfidenceOT rejects", fontsize=S.FS_TITLE, va="top",
            ha="left", color=S.INK)
    # (i) rejected fraction, one quantity on the colour scale
    a1 = sh.ax(0.60, H - 1.55, 1.45, 1.10)
    M = G.pivot_table(index="pair", columns="side", values="rejected_fraction").reindex(d["pairs"])[["source", "target"]]
    im = a1.imshow(M.to_numpy(), cmap="Reds", vmin=0, vmax=max(0.02, float(np.nanmax(M.to_numpy()))), aspect="auto")
    a1.set_xticks([0, 1]); a1.set_xticklabels(["source", "target"], fontsize=S.FS_TICK)
    a1.set_yticks(np.arange(npair)); a1.set_yticklabels(d["pairs"], fontsize=S.FS_TICK)
    for i in range(npair):
        for j in range(2):
            v = M.to_numpy()[i, j]
            if np.isfinite(v):
                a1.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=S.FS_TABLE,
                        color="white" if v > 0.6 * np.nanmax(M.to_numpy()) else S.INK)
    for sp in a1.spines.values():
        sp.set_visible(False)
    a1.set_title("rejected fraction", fontsize=S.FS_AXLAB, pad=3)
    cb = sh.fig.colorbar(im, ax=a1, fraction=0.06, pad=0.06)
    cb.ax.tick_params(labelsize=S.FS_TICK, width=S.LW_AXIS, length=1.6); cb.outline.set_linewidth(S.LW_AXIS)
    # (ii) the gate on the UMAP, target side of every primary pair
    n = len(d["primary"]); w = 1.08
    for i, p in enumerate(d["primary"]):
        ax = sh.ax(2.50 + i * (w + 0.09), H - 1.55, w, 1.10)
        g = gate(C, p, "target")
        col = np.where(np.isnan(g), NOCALL, np.where(g > 0.5, GATE_COL[True], GATE_COL[False]))
        o = np.argsort(np.where(np.isnan(g), 0, np.where(g > 0.5, 1, 2)))
        ax.scatter(C.umap1.to_numpy()[o], C.umap2.to_numpy()[o], s=0.7, c=col[o], linewidths=0, alpha=0.9,
                   rasterized=True)
        blank(ax)
        rej = float(np.nanmean(1 - g[~np.isnan(g)])) if np.isfinite(g).any() else np.nan
        ax.set_title(f"{p} target\n{rej:.1%} rejected", fontsize=S.FS_AXLAB, pad=2)
    # (iii) the authors' modules across the design, retained versus rejected
    a3 = sh.ax(0.60, 0.52, 2.55, H - 2.35)
    present = [m for m in MODULES if m in C.columns]
    for i, m in enumerate(present):
        y = [C.loc[C.time == t, m].mean() for t in d["order"]]
        nm = m.split("Module_")[-1]
        a3.plot(np.arange(len(d["order"])), y, "-o", lw=S.LW_COMP + 0.3, ms=2.4, color=MOD_COL[nm], label=nm)
    a3.set_xticks(np.arange(len(d["order"])))
    a3.set_xticklabels([d["label"][t].replace("\n", " ") for t in d["order"]], fontsize=S.FS_TICK,
                       rotation=0 if key == "per" else 25, ha="center" if key == "per" else "right")
    S.tidy(a3); a3.set_ylabel("mean module score", fontsize=S.FS_AXLAB, labelpad=2)
    a3.set_xlabel(d["axis"], fontsize=S.FS_AXLAB, labelpad=2)
    a3.set_title("authors' Kuramochi modules A\u2013F (Supplementary Table 1)", fontsize=S.FS_AXLAB, pad=3)
    a3.legend(fontsize=S.FS_TICK, ncol=6, loc="upper center", bbox_to_anchor=(0.5, 1.26), handlelength=0.9,
              columnspacing=0.6, handletextpad=0.3)
    # (iv) module score, retained versus rejected, pooled over the primary pairs' target sides
    a4 = sh.ax(3.90, 0.52, 3.00, H - 2.35)
    rows = []
    for p in d["primary"]:
        g = gate(C, p, "target")
        m = ~np.isnan(g)
        for mod in present:
            for st, sel in (("retained", m & (g > 0.5)), ("rejected", m & (g <= 0.5))):
                if sel.sum():
                    rows.append({"pair": p, "module": mod.split("Module_")[-1], "status": st,
                                 "score": float(C.loc[sel, mod].mean()), "n": int(sel.sum())})
    R = pd.DataFrame(rows)
    if len(R):
        mods = sorted(R.module.unique())
        xs = np.arange(len(mods))
        for k, st in enumerate(("retained", "rejected")):
            sub = R[R.status == st]
            for p in d["primary"]:
                v = sub[sub.pair == p].set_index("module").reindex(mods)["score"]
                a4.scatter(xs + (k - 0.5) * 0.26, v.to_numpy(), s=9, color=GATE_COL[st == "retained"],
                           alpha=0.8, linewidths=0)
        a4.set_xticks(xs); a4.set_xticklabels(mods, fontsize=S.FS_TICK)
        a4.axhline(0, **S.REF_KW)
        S.tidy(a4); a4.set_ylabel("mean module score", fontsize=S.FS_AXLAB, labelpad=2)
        a4.set_xlabel("module", fontsize=S.FS_AXLAB, labelpad=2)
        a4.set_title("target side of each primary pair, by gate", fontsize=S.FS_AXLAB, pad=3)
    dotkey(sh, 0.60, 0.22, [("retained", GATE_COL[True]), ("rejected", GATE_COL[False]),
                            ("not on this side", NOCALL)], step=0.95)
    sh.save(out, stem)


# ---------------------------------------------------------------------------------------------------------- panel e
def panel_e(D, out):
    """Resistance: what the gate rejects, and the transported mass itself. The rejected fraction is the only
    quantity on its colour scale; the links are the rebuilt coupling, not a drawn schematic."""
    d = D["res"]; C = d["cells"]; G = rejected_table(d)
    pairs = d["pairs"]
    H = 4.05
    sh = S.Sheet(7.2, H)
    sh.panel("e", 0.03, H - 0.05)
    sh.text(0.30, H - 0.09, "Resistance: the cells ConfidenceOT rejects, and the retained-to-retained links of the "
            "rebuilt coupling", fontsize=S.FS_TITLE, va="top", ha="left", color=S.INK)
    a1 = sh.ax(0.62, H - 1.70, 0.78, 1.25)
    M = G.pivot_table(index="pair", columns="side", values="rejected_fraction").reindex(pairs)[["source", "target"]]
    vmax = max(0.02, float(np.nanmax(M.to_numpy())))
    im = a1.imshow(M.to_numpy(), cmap="Reds", vmin=0, vmax=vmax, aspect="auto")
    a1.set_xticks([0, 1]); a1.set_xticklabels(["source", "target"], fontsize=S.FS_TICK, rotation=35, ha="right")
    a1.set_yticks(np.arange(len(pairs))); a1.set_yticklabels(pairs, fontsize=S.FS_TICK)
    for i in range(len(pairs)):
        for j in range(2):
            v = M.to_numpy()[i, j]
            if np.isfinite(v):
                a1.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=S.FS_TABLE,
                        color="white" if v > 0.6 * vmax else S.INK)
    for sp in a1.spines.values():
        sp.set_visible(False)
    a1.set_title("rejected\nfraction", fontsize=S.FS_AXLAB, pad=3)
    cb = sh.fig.colorbar(im, ax=a1, fraction=0.09, pad=0.08)
    cb.ax.tick_params(labelsize=S.FS_TICK, width=S.LW_AXIS, length=1.6); cb.outline.set_linewidth(S.LW_AXIS)
    w = 1.26
    for i, p_ in enumerate(pairs):
        ax = sh.ax(2.15 + i * (w + 0.06), H - 1.70, w, 1.25)
        g = gate(C, p_, "target")
        col = np.where(np.isnan(g), NOCALL, np.where(g > 0.5, GATE_COL[True], GATE_COL[False]))
        o = np.argsort(np.where(np.isnan(g), 0, np.where(g > 0.5, 1, 2)))
        ax.scatter(C.umap1.to_numpy()[o], C.umap2.to_numpy()[o], s=0.6, c=col[o], linewidths=0, alpha=0.9,
                   rasterized=True)
        blank(ax)
        gs = gate(C, p_, "source")
        rs = 1 - np.nanmean(gs) if np.isfinite(gs).any() else np.nan
        rt = 1 - np.nanmean(g) if np.isfinite(g).any() else np.nan
        ax.set_title(f"{p_}\nrejected  source {rs:.0%}, target {rt:.0%}", fontsize=S.FS_AXLAB, pad=2)
    pos = C.set_index("cell_id")[["umap1", "umap2"]]
    for i, p_ in enumerate(pairs):
        ax = sh.ax(0.62 + i * (1.58 + 0.06), 0.52, 1.58, 1.45)
        ax.scatter(C.umap1, C.umap2, s=0.4, c=NOCALL, linewidths=0, rasterized=True)
        ts, tt = SIDE_TIME.get(("res", p_, "source"), ""), SIDE_TIME.get(("res", p_, "target"), "")
        for t in (ts, tt):
            m = C.time == t
            ax.scatter(C.loc[m, "umap1"], C.loc[m, "umap2"], s=0.5, c=d["col"].get(t, NOCALL), linewidths=0,
                       alpha=0.45, rasterized=True)
        L = d["links"].get(p_)
        n = 0
        if L is not None and len(L):
            L = L[L.rule.str.startswith("500")]
            L = L[L.source_id.isin(pos.index) & L.target_id.isin(pos.index)]
            n = len(L)
            if n:
                seg = [[(pos.at[s_, "umap1"], pos.at[s_, "umap2"]), (pos.at[t_, "umap1"], pos.at[t_, "umap2"])]
                       for s_, t_ in zip(L.source_id, L.target_id)]
                lw = 0.25 + 0.9 * (L.mass.to_numpy() / L.mass.max())
                ax.add_collection(LineCollection(seg, colors="#1F4E79", linewidths=lw, alpha=0.55, rasterized=True))
        blank(ax)
        ax.set_title(f"{p_}   {n:,} links", fontsize=S.FS_AXLAB, pad=2)
    sh.text(0.62, 0.30, "grey: every cell of the experiment; coloured: the two sides of the pair; line width: "
            "transported mass (the 500 largest retained-to-retained entries per pair)",
            fontsize=S.FS_TICK, va="center", ha="left", color=S.INK)
    dotkey(sh, 0.62, 0.16, [(d["label"][t], d["col"][t]) for t in d["order"]], step=1.28)
    dotkey(sh, 5.10, 0.16, [("retained", GATE_COL[True]), ("rejected", GATE_COL[False]),
                            ("not on this side", NOCALL)], step=0.70)
    sh.save(out, "panel_e_resistance_gates_links")


# --------------------------------------------------------------------------------------------------------- panel f
def panel_f(D, out):
    sh = S.Sheet(7.2, 3.25)
    sh.panel("f", 0.03, 3.20)
    sh.text(0.30, 3.16, "SOX17 (lineage) and CD44 (plasticity): transcript, where the paper's claim is "
            "immunofluorescence on one shown replicate per tumour", fontsize=S.FS_TITLE, va="top", ha="left",
            color=S.INK)
    for r, key in enumerate(("per", "res")):
        d = D[key]; C = d["cells"]
        y = 1.85 - r * 1.60
        for c, g in enumerate(("SOX17", "CD44")):
            ax = sh.ax(0.30 + c * 1.35, y, 1.22, 1.10)
            col = f"expr__{g}"
            if col not in C:
                blank(ax); ax.set_title(f"{g}: not in the matrix", fontsize=S.FS_AXLAB, pad=2); continue
            v = C[col].to_numpy()
            o = np.argsort(v)
            sc = ax.scatter(C.umap1.to_numpy()[o], C.umap2.to_numpy()[o], s=0.7, c=v[o], cmap="YlGnBu",
                            vmin=0, vmax=np.quantile(v, 0.995), linewidths=0, rasterized=True)
            blank(ax); ax.set_title(f"{g} \u2014 {d['short']}", fontsize=S.FS_AXLAB, pad=2)
            cb = sh.fig.colorbar(sc, ax=ax, fraction=0.045, pad=0.03)
            cb.ax.tick_params(labelsize=S.FS_TICK, width=S.LW_AXIS, length=1.6); cb.outline.set_linewidth(S.LW_AXIS)
        ax = sh.ax(3.25, y, 1.55, 1.10)
        for g, mk in (("SOX17", "o"), ("CD44", "s")):
            col = f"expr__{g}"
            if col not in C:
                continue
            m = [C.loc[C.time == t, col].mean() for t in d["order"]]
            ax.plot(np.arange(len(d["order"])), m, "-" + mk, ms=2.6, lw=S.LW_COMP + 0.3,
                    color="#2C6E9B" if g == "SOX17" else "#C0392B", label=g)
        ax.set_xticks(np.arange(len(d["order"])))
        ax.set_xticklabels([d["label"][t].replace("\n", " ") for t in d["order"]], fontsize=S.FS_TICK,
                           rotation=0 if key == "per" else 25, ha="center" if key == "per" else "right")
        S.tidy(ax); ax.set_ylabel("mean log CP10k", fontsize=S.FS_AXLAB, labelpad=2)
        ax.set_xlabel(d["axis"], fontsize=S.FS_AXLAB, labelpad=2)
        ax.legend(fontsize=S.FS_TICK, handlelength=1.1, handletextpad=0.4)
        # CD44 high / SOX17 low fraction per condition, the paper's R3 observation in transcript
        ax2 = sh.ax(5.25, y, 1.60, 1.10)
        if f"expr__SOX17" in C and "expr__CD44" in C:
            hi = C["expr__CD44"] > C["expr__CD44"].quantile(0.75)
            lo = C["expr__SOX17"] < C["expr__SOX17"].quantile(0.25)
            fr = [float((hi & lo)[C.time == t].mean()) for t in d["order"]]
            ax2.bar(np.arange(len(fr)), fr, color=[d["col"][t] for t in d["order"]], width=0.7, linewidth=0)
            ax2.set_xticks(np.arange(len(fr)))
            ax2.set_xticklabels([d["label"][t].replace("\n", " ") for t in d["order"]], fontsize=S.FS_TICK,
                                rotation=0 if key == "per" else 25, ha="center" if key == "per" else "right")
            S.tidy(ax2)
            ax2.set_ylabel("fraction of cells", fontsize=S.FS_AXLAB, labelpad=2)
            ax2.set_title("CD44 top quartile and SOX17 bottom quartile\n(quartiles over the whole experiment)",
                          fontsize=S.FS_AXLAB, pad=2)
            ax2.set_xlabel(d["axis"], fontsize=S.FS_AXLAB, labelpad=2)
    sh.save(out, "panel_f_sox17_cd44")


# --------------------------------------------------------------------------------------------------------- panel g
def panel_g(D, out, groups):
    sh = S.Sheet(7.2, 2.30)
    sh.panel("g", 0.03, 2.25)
    sh.text(0.30, 2.21, "Rejected versus retained cells within one side: cell-level Wilcoxon "
            "(exploratory \u2014 cells are not independent replicates)", fontsize=S.FS_TITLE, va="top", ha="left",
            color=S.INK)
    w = 1.55
    for i, (key, pair, side) in enumerate(groups):
        d = D[key]
        ax = sh.ax(0.45 + i * (w + 0.26), 0.45, w, 1.50)
        Dg = d["deg"]
        if len(Dg) == 0:
            blank(ax); continue
        q = Dg[(Dg.pair == pair) & (Dg.side == side) & (Dg.label == "condition")]
        if not len(q):
            blank(ax); ax.set_title(f"{pair} {side}: no group", fontsize=S.FS_AXLAB, pad=2); continue
        lp = -np.log10(np.clip(q.p_bh.to_numpy(), 1e-300, None))
        sig = (q.p_bh < 0.05) & (q.log2fc.abs() > 0.5)
        ax.scatter(q.log2fc[~sig], lp[~sig.to_numpy()], s=2.0, c=NOCALL, linewidths=0, rasterized=True)
        ax.scatter(q.log2fc[sig], lp[sig.to_numpy()], s=3.2,
                   c=np.where(q.log2fc[sig] > 0, GATE_COL[False], GATE_COL[True]), linewidths=0, rasterized=True)
        top = q[sig].reindex(q[sig].log2fc.abs().sort_values(ascending=False).index)[:8]
        for _, r in top.iterrows():
            ax.annotate(r.gene, (r.log2fc, -np.log10(max(r.p_bh, 1e-300))), fontsize=S.FS_TICK - 0.4,
                        color=S.INK, xytext=(1.5, 1.5), textcoords="offset points")
        ax.axvline(0, **S.REF_KW)
        S.tidy(ax)
        ax.set_xlabel("log$_2$ fold change, rejected vs retained", fontsize=S.FS_AXLAB, labelpad=2)
        ax.set_ylabel("\u2212log$_{10}$ BH-adjusted $P$", fontsize=S.FS_AXLAB, labelpad=2)
        nr, nk = int(q.rejected_cells.iloc[0]), int(q.retained_cells.iloc[0])
        ax.set_title(f"{d['short']} {pair}, {side}\n{nr:,} rejected vs {nk:,} retained",
                     fontsize=S.FS_AXLAB, pad=2)
    dotkey(sh, 0.45, 0.20, [("higher in rejected", GATE_COL[False]), ("higher in retained", GATE_COL[True]),
                            ("BH \u2265 0.05 or |log$_2$FC| \u2264 0.5", NOCALL)], step=1.55)
    sh.save(out, "panel_g_volcano")


# --------------------------------------------------------------------------------------------------------- panel h
def panel_h(D, out, groups):
    sh = S.Sheet(7.2, 6.4)
    sh.panel("h", 0.03, 6.35)
    sh.text(0.30, 6.31, "Hallmark GSEA of the rejected-versus-retained ranking, every one of the 50 sets, "
            "and the authors' modules", fontsize=S.FS_TITLE, va="top", ha="left", color=S.INK)
    G = pd.concat([D[k]["gsea"].assign(exp=k) for k in ("per", "res") if len(D[k]["gsea"])], ignore_index=True) \
        if any(len(D[k]["gsea"]) for k in ("per", "res")) else pd.DataFrame()
    if len(G):
        G = G[(G.level == "cells") & (G.label == "condition")]
        G["col"] = G.exp + " " + G.pair.astype(str) + " " + G.side.astype(str)
        M = G.pivot_table(index="Term", columns="col", values="NES")
        Q = G.pivot_table(index="Term", columns="col", values="fdr")
        M = M.reindex(M.mean(1).sort_values().index)
        Q = Q.reindex(M.index)
        ax = sh.ax(2.05, 1.05, 3.1, 5.05)
        v = np.nanmax(np.abs(M.to_numpy())) if np.isfinite(M.to_numpy()).any() else 1
        im = ax.imshow(M.to_numpy(), cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
        ax.set_yticks(np.arange(len(M)))
        ax.set_yticklabels([t.replace("HALLMARK_", "").replace("_", " ").lower() for t in M.index],
                           fontsize=S.FS_TICK - 0.5)
        ax.set_xticks(np.arange(M.shape[1])); ax.set_xticklabels(M.columns, fontsize=S.FS_TICK - 0.5,
                                                                 rotation=55, ha="right")
        yy, xx = np.where(Q.to_numpy() < 0.05)
        ax.scatter(xx, yy, s=2.2, c="#1A1A1A", linewidths=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        cb = sh.fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03)
        cb.set_label("NES (positive: higher in rejected)", fontsize=S.FS_AXLAB)
        cb.ax.tick_params(labelsize=S.FS_TICK, width=S.LW_AXIS, length=1.6); cb.outline.set_linewidth(S.LW_AXIS)
        sh.text(0.10, 0.14, "dot: FDR < 0.05 (gseapy prerank, 1,000 permutations, seed 0, set size 15\u2013500). "
                "Columns are pair and side; rows are ordered by mean NES.",
                fontsize=S.FS_TICK, va="center", ha="left", color=S.INK)
    ax2 = sh.ax(6.05, 1.05, 0.80, 5.05)
    rows, order = [], []
    for key in ("per", "res"):
        d = D[key]; C = d["cells"]
        for t in d["order"]:
            lab = f"{d['short'][:3].lower()}  {d['label'][t]}".replace("\n", " ")
            order.append(lab)
            for m in [x for x in MODULES if x in C.columns]:
                rows.append({"row": lab, "module": m.split("Module_")[-1],
                             "score": float(C.loc[C.time == t, m].mean())})
    R = pd.DataFrame(rows)
    if len(R):
        P = R.pivot_table(index="row", columns="module", values="score").reindex(order)
        im2 = ax2.imshow(P.to_numpy(), cmap="PuOr_r", aspect="auto",
                         vmin=-np.nanmax(np.abs(P.to_numpy())), vmax=np.nanmax(np.abs(P.to_numpy())))
        ax2.set_xticks(np.arange(P.shape[1])); ax2.set_xticklabels(P.columns, fontsize=S.FS_TICK)
        ax2.set_yticks(np.arange(len(P)))
        ax2.set_yticklabels(list(P.index), fontsize=S.FS_TICK - 0.5)
        ax2.set_title("authors' modules,\nmean score per condition", fontsize=S.FS_AXLAB, pad=3)
        for sp in ax2.spines.values():
            sp.set_visible(False)
        cb2 = sh.fig.colorbar(im2, ax=ax2, fraction=0.09, pad=0.06)
        cb2.ax.tick_params(labelsize=S.FS_TICK, width=S.LW_AXIS, length=1.6); cb2.outline.set_linewidth(S.LW_AXIS)
    sh.save(out, "panel_h_gsea_modules")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--analysis", type=Path, required=True)
    p.add_argument("--ot", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--version", default="v1")
    p.add_argument("--panels", default="abcdefgh")
    a = p.parse_args()
    S.apply()
    out = a.out / a.version
    out.mkdir(parents=True, exist_ok=True)
    D = {k: load(a, k) for k in ("per", "res")}
    gsel = [("per", "V-D4", "target"), ("res", "V-R3", "target"), ("res", "R3V-R3", "target"),
            ("res", "V-R1", "target")]
    if "a" in a.panels: panel_a(D, out)
    if "b" in a.panels: panel_umap(D, out, "per", "b", "panel_b_persistence_umap")
    if "c" in a.panels: panel_gates(D, out, "per", "c", "panel_c_persistence_gates")
    if "d" in a.panels: panel_umap(D, out, "res", "d", "panel_d_resistance_umap")
    if "e" in a.panels: panel_e(D, out)
    if "f" in a.panels: panel_f(D, out)
    if "g" in a.panels: panel_g(D, out, gsel[:4])
    if "h" in a.panels: panel_h(D, out, gsel)
    print("panels written to", out)


if __name__ == "__main__":
    main()

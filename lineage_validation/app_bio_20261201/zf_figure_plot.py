"""Plot stage of 34_zebrafish_application_figure.py: the zebrafish application figure from existing full-cell tables.

Inputs (all full-cell, untreated trajectory, l5best unless stated):
  zf_bio_20261217/tables        32_zebrafish_biology.py, TACC job 1245599 (from production fits, job 1241553)
  zf_two_stories_20261217/tables 33_zebrafish_two_stories.py, TACC job 1245809
  fig_zf_application/embed/     34_ embed stage (TACC): per-cell UMAP in production coordinates + markers
Every plotted number is written to fig_zf_application/panel_data/<panel>.tsv before it is drawn.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle

import nbt_style as st

HERE = Path(__file__).resolve().parent
BIO = HERE / "zf_bio_20261217" / "tables"
TWO = HERE / "zf_two_stories_20261217" / "tables"
CFG = "l5best"
STAGES = ["Ctrl", "untreated_3dpi", "untreated_7dpi", "untreated_30dpi"]
STAGE_LAB = {"Ctrl": "Ctrl", "untreated_3dpi": "3 dpi", "untreated_7dpi": "7 dpi", "untreated_30dpi": "30 dpi"}
UNITS = {"Ctrl->3dpi": "Zebrafish_untreated_Ctrl_to_3dpi", "3dpi->7dpi": "Zebrafish_untreated_3dpi_to_7dpi",
         "7dpi->30dpi": "Zebrafish_untreated_7dpi_to_30dpi"}
RB = "ConfidenceOT-UOT (retained block)"

# cell-state colours (one hue, one meaning, across every panel)
C = {
    "Fibroblasts (col11a1a)": "#C0392B", "Fibroblasts (col12a1a)": "#2C6E9B", "Fibroblasts (nppc)": "#7D3C98",
    "Fibroblasts (const.)": "#4E8A6B", "Fibroblasts (proliferating)": "#D4A017", "Fibroblasts (cxcl12a)": "#8FB8A0",
    "Fibroblasts (cfd)": "#A7C4D9", "other fibroblasts": "#C9B79C", "Epicardium": "#B4702A", "Endocardium": "#5B5EA6",
    "Cardiomyocytes": "#D98C8C", "Macrophages": "#7F7F7F", "Smooth muscle cells": "#9C8F80",
    "Myelin cells": "#1A8C8C", "other": "#D5D8DA",
}
RET, REJ = "#1F1F1F", st.NEUTRAL
SHORT = {"Fibroblasts (col11a1a)": "col11a1a", "Fibroblasts (col12a1a)": "col12a1a", "Fibroblasts (nppc)": "nppc",
         "Fibroblasts (const.)": "const.", "Fibroblasts (proliferating)": "prolif.", "Fibroblasts (cxcl12a)": "cxcl12a",
         "Fibroblasts (cfd)": "cfd", "Fibroblasts (spock3)": "spock3", "Fibroblasts (mpeg1.1)": "mpeg1.1"}


def group_target(t: str) -> str:
    if t in ("Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (const.)",
             "Fibroblasts (proliferating)", "Fibroblasts (cxcl12a)", "Fibroblasts (cfd)"):
        return t
    if t.startswith("Fibroblasts (") or t in ("Valve fibroblasts", "Perivascular cells"):
        return "other fibroblasts"
    if t.startswith("Epicardium"):
        return "Epicardium"
    if t.startswith("Endocardium"):
        return "Endocardium"
    if t.startswith("Cardiomyocytes"):
        return "Cardiomyocytes"
    if t in ("Macrophages", "Smooth muscle cells", "Myelin cells"):
        return t
    return "other"


# --------------------------------------------------------------------------------------------- panel data
def data_timeline(out: Path) -> pd.DataFrame:
    c = pd.read_csv(BIO / "census.tsv", sep="\t")
    c = c[c["sample"].isin(STAGES)]
    t = c.groupby("sample")[["sample_cells", "hearts_total"]].first().reindex(STAGES).reset_index()
    ph = pd.read_csv(BIO / "census_per_heart.tsv", sep="\t")
    ph = ph[ph["sample"].isin(STAGES)].drop_duplicates(["sample", "heart"])
    lib = ph.groupby("sample").AV.apply(lambda s: ";".join(f"{k}:{v}" for k, v in s.value_counts().items()))
    t["libraries_by_type"] = t["sample"].map(lib)
    t.to_csv(out / "a_timeline.tsv", sep="\t", index=False)
    return t


HEAT_ORDER = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)",
              "Fibroblasts (const.)", "Fibroblasts (cxcl12a)", "Fibroblasts (cfd)", "Fibroblasts (spock3)",
              "Fibroblasts (mpeg1.1)", "Valve fibroblasts", "Perivascular cells", "Epicardium (Atrium)",
              "Epicardium (Ventricle)", "Endocardium (Atrium)", "Endocardium (Ventricle)", "Endocardium (frzb)",
              "Cardiomyocytes (Atrium)", "Cardiomyocytes (Ventricle)", "Cardiomyocytes (ttn.2)",
              "Cardiomyocytes (proliferating)", "Smooth muscle cells", "Bl.ves.EC (apnln)", "Bl.ves.EC (lyve1)",
              "Bl.ves.EC (plvapb)", "Macrophages", "Monocytes", "Neutrophils", "T-cells", "B-cells",
              "Proliferating cells", "Myelin cells", "Neuronal cells"]
HEAT_COLS = [("Ctrl->3dpi", "source"), ("Ctrl->3dpi", "target"), ("3dpi->7dpi", "source"), ("3dpi->7dpi", "target"),
             ("7dpi->30dpi", "source"), ("7dpi->30dpi", "target")]


def data_heatmap(out: Path) -> pd.DataFrame:
    r = pd.read_csv(BIO / "rejection_landscape.tsv", sep="\t")
    r = r[(r.config == CFG) & (r.treatment == "untreated")]
    rows = []
    for ct in HEAT_ORDER:
        for step, side in HEAT_COLS:
            g = r[(r.cell_type == ct) & (r.step == step) & (r.side == side)]
            if len(g):
                rows.append({"cell_type": ct, "step": step, "side": side, "cells": int(g.cells.iloc[0]),
                             "rejected": int(g.rejected.iloc[0]), "rejected_fraction": float(g.rejected_fraction.iloc[0])})
            else:
                rows.append({"cell_type": ct, "step": step, "side": side, "cells": 0, "rejected": 0,
                             "rejected_fraction": np.nan})
    side_rows = r.drop_duplicates(["step", "side"])[["step", "side", "side_rejected_fraction"]]
    d = pd.DataFrame(rows)
    d.to_csv(out / "b_rejected_fraction_by_type.tsv", sep="\t", index=False)
    side_rows.to_csv(out / "b_side_rejected_fraction.tsv", sep="\t", index=False)
    return d


FIB_TIME = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)",
            "Fibroblasts (const.)"]


def data_fib_time(out: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    c = pd.read_csv(BIO / "census.tsv", sep="\t")
    c = c[c["sample"].isin(STAGES) & c.cell_type.isin(FIB_TIME)][["sample", "cell_type", "cells", "sample_cells", "share"]]
    ph = pd.read_csv(BIO / "census_per_heart.tsv", sep="\t")
    ph = ph[ph["sample"].isin(STAGES)]
    hearts = ph.drop_duplicates(["sample", "heart"])[["sample", "heart", "AV", "heart_cells"]]
    rows = []
    for ct in FIB_TIME:
        g = ph[ph.cell_type == ct].set_index(["sample", "heart"])
        for _, h in hearts.iterrows():
            n = int(g.cells.get((h["sample"], h.heart), 0))
            rows.append({"sample": h["sample"], "heart": h.heart, "AV": h.AV, "cell_type": ct, "cells": n,
                         "heart_cells": int(h.heart_cells), "share": n / h.heart_cells})
    per = pd.DataFrame(rows)
    c.to_csv(out / "c_fibroblast_share_pooled.tsv", sep="\t", index=False)
    per.to_csv(out / "c_fibroblast_share_per_library.tsv", sep="\t", index=False)
    return c, per


def data_flows(out: Path, step: str, sources: list[str], stem: str) -> pd.DataFrame:
    f = pd.read_csv(BIO / "flows_all_methods.tsv.gz", sep="\t")
    f = f[(f.config == CFG) & (f.treatment == "untreated") & (f.step == step) & (f.method == RB) & f.source_type.isin(sources)]
    f = f.assign(target_group=f.target_type.map(group_target))
    g = f.groupby(["source_type", "target_group"], as_index=False).agg(row_share=("row_share", "sum"))
    meta = f.groupby("source_type")[["source_cells", "source_retained_cells"]].first().reset_index()
    g = g.merge(meta, on="source_type")
    for s, x in g.groupby("source_type"):
        assert abs(x.row_share.sum() - 1) < 1e-6, (step, s, x.row_share.sum())
    g.insert(0, "step", step)
    f[["source_type", "target_type", "target_group", "row_share", "mass", "source_cells", "source_retained_cells",
       "target_cells", "target_retained_cells"]].to_csv(out / f"{stem}_by_target_type.tsv", sep="\t", index=False)
    g.to_csv(out / f"{stem}.tsv", sep="\t", index=False)
    return g


def data_genes(out: Path, unit: str, side: str, ct: str, genes: list[str], stem: str) -> pd.DataFrame:
    d = pd.read_csv(TWO / "retained_vs_rejected_genes.tsv.gz", sep="\t")
    d = d[(d.config == CFG) & (d.unit == unit) & (d.side == side) & (d.cell_type == ct)].set_index("gene")
    missing = [g for g in genes if g not in d.index]
    if missing:
        raise SystemExit(f"{stem}: genes not in the comparison table {missing}")
    x = d.loc[genes, ["rejected_cells", "retained_cells", "mean_lognorm_retained", "mean_lognorm_rejected",
                      "detection_retained", "detection_rejected", "auc_rejected_over_retained", "q_bh",
                      "hearts_same_sign", "hearts_evaluable"]].reset_index()
    x.insert(0, "comparison", f"{unit}|{side}|{ct}")
    x.to_csv(out / f"{stem}.tsv", sep="\t", index=False)
    return x


def data_myelin_identity(out: Path, genes: list[str]) -> pd.DataFrame:
    b = pd.read_csv(TWO / "B_marker_panel.tsv", sep="\t")
    b = b[b["sample"].isin(STAGES) & b.gene.isin(genes)]
    b.to_csv(out / "h_myelin_identity_markers.tsv", sep="\t", index=False)
    return b


def data_myelin_library(out: Path) -> pd.DataFrame:
    m = pd.read_csv(TWO / "B_myelin_per_heart.tsv", sep="\t")
    m = m[m["sample"].isin(STAGES)]
    m.to_csv(out / "i_myelin_share_per_library.tsv", sep="\t", index=False)
    return m


def data_myelin_core(out: Path) -> pd.DataFrame:
    f = pd.read_csv(TWO / "focus_cell_programmes.tsv.gz", sep="\t")
    f = f[(f.config == CFG) & (f.cell_type == "Myelin cells") & f.unit.isin(UNITS.values())]
    g = f.groupby(["unit", "side", "retained"]).agg(cells=("core_myelin_any", "size"),
                                                    core_myelin_positive=("core_myelin_any", "sum")).reset_index()
    g["fraction_core_myelin_positive"] = g.core_myelin_positive / g.cells
    g.to_csv(out / "j_myelin_core_positive.tsv", sep="\t", index=False)
    return g


def data_cohorts(out: Path) -> dict:
    c = pd.read_csv(BIO / "census.tsv", sep="\t")
    g = c.groupby(["sample", "treatment"])[["sample_cells", "hearts_total"]].first().reset_index()
    g.to_csv(out / "a_cohorts.tsv", sep="\t", index=False)
    txt = {}
    for tr in ("morphine", "IWR1"):
        q = g[g.treatment == tr].copy()
        q["t"] = q["sample"].str.split("_").str[1]
        q = q.set_index("t").reindex([t for t in ("3dpi", "7dpi", "30dpi") if t in set(q["t"])])
        txt[tr] = ("/".join(t.replace("dpi", "") for t in q.index) + " dpi: "
                   + "/".join(str(int(v)) for v in q.hearts_total) + " libraries")
    return txt


# --------------------------------------------------------------------------------------------- drawing helpers
def heart(ax, x, y, s, injured=False, color="#E9C9C9"):
    """Ventricle glyph (same drawing as the earlier zebrafish design panel, report_20261201_bio/fw_design.py)."""
    from matplotlib.patches import Polygon
    ax.add_patch(Polygon([(x - s, y + 0.25 * s), (x - 0.75 * s, y + 0.9 * s), (x, y + 0.55 * s), (x + 0.75 * s, y + 0.9 * s),
                          (x + s, y + 0.25 * s), (x, y - s)], closed=True, fc=color, ec=st.INK, lw=0.5, zorder=4,
                         joinstyle="round"))
    if injured:
        ax.add_patch(Polygon([(x - 0.35 * s, y - 0.45 * s), (x + 0.35 * s, y - 0.45 * s), (x, y - s)], closed=True,
                             fc="#C0392B", ec="none", zorder=5))
def ptitle(ax, s, pad=2.5):
    ax.set_title(s, fontsize=st.FS_TITLE, color=st.INK, pad=pad, loc="left")


def dotplot(ax, genes, cols, mean, det, vmax, cmap, size_max=26):
    """genes on y (top to bottom), columns on x. mean/det: arrays [len(genes), len(cols)]."""
    for j in range(len(cols)):
        for i in range(len(genes)):
            ax.scatter(j, i, s=max(det[i, j], 0) * size_max, c=[cmap(min(mean[i, j] / vmax, 1.0))],
                       edgecolors=st.INK, linewidths=0.25, zorder=3)
    ax.set_xlim(-0.6, len(cols) - 0.4); ax.set_ylim(len(genes) - 0.5, -0.5)
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontstyle="italic")
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=1.5)


def size_legend(ax, x, y, size_max, cmap, vmax, lab_mean="mean log expr.", step=0.11, dy=0.06):
    """Detection-size and expression-colour keys in axes-fraction coordinates of ax."""
    tr = ax.transAxes
    ax.text(x, y, "detected", transform=tr, fontsize=st.FS_SUB, va="bottom", color=st.INK)
    for k, d in enumerate((0.25, 0.5, 1.0)):
        ax.scatter(x + 0.03 + k * step, y - dy, s=d * size_max, c="white", edgecolors=st.INK, linewidths=0.3,
                   transform=tr, clip_on=False)
        ax.text(x + 0.03 + k * step, y - 2.1 * dy, f"{int(d * 100)}%", transform=tr, fontsize=st.FS_SUB,
                ha="center", va="top", color=st.INK)


def colorbar(sh, x, y, w, h, cmap, vmax, label, ticks=None):
    cax = sh.ax(x, y, w, h)
    grad = np.linspace(0, 1, 100)[None, :]
    cax.imshow(grad, aspect="auto", cmap=cmap, extent=(0, vmax, 0, 1))
    cax.set_yticks([]); cax.set_xticks(ticks if ticks is not None else [0, vmax])
    cax.tick_params(length=1.2, labelsize=st.FS_SUB, pad=1)
    for s in cax.spines.values():
        s.set_linewidth(0.3)
    cax.set_title(label, fontsize=st.FS_SUB, pad=1.5, color=st.INK)
    return cax


def stacked_bars(ax, rows, order, labels):
    """rows: list of (label, {group: share}). Horizontal 100% bars, groups in `order`."""
    for i, (lab, shares) in enumerate(rows):
        left = 0.0
        for g in order:
            v = shares.get(g, 0.0)
            if v <= 0:
                continue
            ax.barh(i, v, left=left, height=0.62, color=C[g], edgecolor="white", linewidth=0.4)
            if v >= 0.09:
                ink = "white" if g in ("Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)",
                                       "Endocardium", "Myelin cells", "Fibroblasts (const.)", "Macrophages") else st.INK
                ax.text(left + v / 2, i, f"{v:.2f}", ha="center", va="center", fontsize=st.FS_SUB, color=ink)
            left += v
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(labels)
    ax.set_ylim(len(rows) - 0.5, -0.5); ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.5, 1]); st.tidy(ax)


# --------------------------------------------------------------------------------------------- figure
HEAT_LABEL = {"Fibroblasts (col11a1a)": "col11a1a", "Fibroblasts (col12a1a)": "col12a1a", "Fibroblasts (nppc)": "nppc",
              "Fibroblasts (proliferating)": "Fib. prolif.", "Fibroblasts (const.)": "Fib. const.",
              "Fibroblasts (cxcl12a)": "Fib. cxcl12a", "Fibroblasts (cfd)": "Fib. cfd", "Fibroblasts (spock3)": "Fib. spock3",
              "Fibroblasts (mpeg1.1)": "Fib. mpeg1.1", "Valve fibroblasts": "Valve fib.", "Perivascular cells": "Perivascular",
              "Epicardium (Atrium)": "Epicard. A", "Epicardium (Ventricle)": "Epicard. V", "Endocardium (Atrium)": "Endocard. A",
              "Endocardium (Ventricle)": "Endocard. V", "Endocardium (frzb)": "Endocard. frzb", "Cardiomyocytes (Atrium)": "CM A",
              "Cardiomyocytes (Ventricle)": "CM V", "Cardiomyocytes (ttn.2)": "CM ttn.2", "Cardiomyocytes (proliferating)": "CM prolif.",
              "Smooth muscle cells": "Smooth muscle", "Bl.ves.EC (apnln)": "EC apnln", "Bl.ves.EC (lyve1)": "EC lyve1",
              "Bl.ves.EC (plvapb)": "EC plvapb", "Proliferating cells": "Prolif. cells", "Neuronal cells": "Neuronal",
              "Myelin cells": "Myelin cells"}
VMAX = 3.5  # shared colour scale of every expression dot plot (mean log-normalised expression)


def stage_plot(a) -> None:
    st.apply()
    out = a.out; pdir = out / "panel_data"; pdir.mkdir(parents=True, exist_ok=True)
    emb_path = out / "embed" / "embed_Zebrafish_untreated_3dpi_to_7dpi.tsv.gz"
    W, H = 7.20, 9.20
    sh = st.Sheet(W, H)
    seq = LinearSegmentedColormap.from_list("rej", ["#FFFFFF", "#F2D7D3", "#D9897C", "#A8352A", "#6E1A12"])
    expr_cmap = LinearSegmentedColormap.from_list("expr", ["#F3F4F5", "#9FB8C9", "#2C6E9B", "#123B57"])
    italic_states = ("Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)")

    # ================= band 1: design + global overview
    tl = data_timeline(pdir)
    coh = data_cohorts(pdir)
    sh.panel("a", 0.02, 9.17)
    ax = sh.ax(0.10, 7.98, 3.30, 1.02); ax.set_axis_off(); ax.set_xlim(0, 3.30); ax.set_ylim(0, 1.02)
    ax.text(0.0, 1.0, "Adult heart, ventricular cryoinjury (Hu et al. 2022): design", fontsize=st.FS_TITLE,
            color=st.INK, va="bottom")
    xs = [0.36, 1.21, 2.06, 2.91]; yh = 0.70
    for k in range(3):
        ax.add_patch(FancyArrowPatch((xs[k] + 0.20, yh + 0.02), (xs[k + 1] - 0.20, yh + 0.02), arrowstyle="-|>",
                                     mutation_scale=5, color=st.INK, lw=0.6, zorder=2))
        ax.text((xs[k] + xs[k + 1]) / 2, yh + 0.06, ["Ctrl→3", "3→7", "7→30"][k], ha="center", va="bottom",
                fontsize=st.FS_SUB, color=st.INK)
    for x, (_, r) in zip(xs, tl.iterrows()):
        heart(ax, x, yh, 0.105, injured=r["sample"] != "Ctrl")
        ax.text(x, yh + 0.155, STAGE_LAB[r["sample"]] if r["sample"] != "Ctrl" else "uninjured", ha="center",
                va="bottom", fontsize=st.FS_AXLAB, color=st.INK)
        ax.text(x, yh - 0.15, f"{int(r.sample_cells):,} cells", ha="center", va="top", fontsize=st.FS_SUB, color=st.INK)
        ax.text(x, yh - 0.25, f"{int(r.hearts_total)} libraries", ha="center", va="top", fontsize=st.FS_SUB, color=st.INK)
    for k, line in enumerate([
            "Shown: untreated cohort, all author-QC cells, ConfidenceOT-UOT per consecutive pair.",
            f"Not shown (separate batches): morphine, 6 h analgesia ({coh['morphine']});",
            f"IWR-1 ({coh['IWR1']}); one DMSO vehicle heart per time point."]):
        ax.text(0.0, 0.215 - 0.085 * k, line, fontsize=st.FS_SUB, color=st.INK, va="top")

    hm = data_heatmap(pdir)
    sh.panel("b", 3.55, 9.17)
    axb = sh.ax(4.42, 5.42, 2.30, 3.35)
    M = hm.pivot_table(index="cell_type", columns=["step", "side"], values="rejected_fraction", dropna=False)
    M = M.reindex(index=HEAT_ORDER, columns=pd.MultiIndex.from_tuples(HEAT_COLS))
    V = M.to_numpy(float)
    axb.imshow(np.ma.masked_invalid(V), cmap=seq, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    for i in range(V.shape[0]):
        for j in range(V.shape[1]):
            if np.isnan(V[i, j]):
                axb.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="white", edgecolor=st.GUIDE, lw=0.3,
                                        hatch="////"))
            else:
                axb.text(j, i, "1" if V[i, j] >= 0.995 else f"{V[i, j]:.2f}".lstrip("0"), ha="center", va="center",
                         fontsize=st.FS_MIN, color="white" if V[i, j] > 0.55 else st.INK)
    axb.set_yticks(range(len(HEAT_ORDER)))
    axb.set_yticklabels([HEAT_LABEL.get(x, x) for x in HEAT_ORDER], fontsize=st.FS_MIN)
    for t, ct in zip(axb.get_yticklabels(), HEAT_ORDER):
        if ct in ("Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Myelin cells"):
            t.set_color(C[ct])
        if ct in italic_states:
            t.set_fontstyle("italic")
    axb.set_xticks(range(6)); axb.set_xticklabels(["source", "target"] * 3, fontsize=st.FS_MIN, rotation=90)
    axb.tick_params(length=1.2, pad=1)
    axb.xaxis.tick_top(); axb.xaxis.set_label_position("top")
    for k, lab in enumerate(["Ctrl→3 dpi", "3→7 dpi", "7→30 dpi"]):
        axb.text(2 * k + 0.5, len(HEAT_ORDER) - 0.1, lab, ha="center", va="top", fontsize=st.FS_SUB, color=st.INK)
    for s in axb.spines.values():
        s.set_visible(False)
    for k in (1.5, 3.5):
        axb.axvline(k, color="white", lw=1.4)
    for k in (10.5, 12.5, 15.5, 19.5, 23.5, 29.5):
        axb.axhline(k, color="white", lw=0.9)
    sh.text(3.72, 9.17, "Rejected fraction per cell state and side", fontsize=st.FS_TITLE, color=st.INK, va="top")
    cax = sh.ax(6.86, 7.20, 0.07, 1.15)
    cax.imshow(np.linspace(1, 0, 100)[:, None], aspect="auto", cmap=seq, extent=(0, 1, 0, 1))
    cax.set_xticks([]); cax.yaxis.tick_right(); cax.set_yticks([0, 0.5, 1])
    cax.tick_params(length=1.2, labelsize=st.FS_SUB, pad=1)
    for s in cax.spines.values():
        s.set_linewidth(0.3)
    cax.set_title("rejected\nfraction", fontsize=st.FS_SUB, pad=3, color=st.INK)

    # ================= band 2: fibroblast remodelling
    sh.text(0.02, 7.86, "Fibroblast remodelling", fontsize=st.FS_AXLAB + 0.6, color=C["Fibroblasts (col11a1a)"], va="top")
    pooled, per = data_fib_time(pdir)
    sh.panel("c", 0.02, 7.70)
    lg = sh.ax(0.40, 7.28, 3.4, 0.10); lg.set_axis_off()
    hs = [Line2D([], [], marker="o", ls="", color=st.INK, ms=2.4, alpha=0.6, label="whole-heart library"),
          Line2D([], [], marker="^", ls="", color=st.INK, ms=2.4, alpha=0.6, label="atrium library"),
          Line2D([], [], marker="v", ls="", color=st.INK, ms=2.4, alpha=0.6, label="ventricle library"),
          Line2D([], [], marker="o", ls="-", lw=1.0, color=st.INK, ms=2.8, label="pooled")]
    lg.legend(handles=hs, ncol=4, loc="center left", frameon=False, fontsize=st.FS_SUB, handletextpad=0.3,
              columnspacing=0.9, borderaxespad=0)
    x0, w, gap = 0.42, 0.52, 0.215
    for k, ct in enumerate(FIB_TIME):
        ax = sh.ax(x0 + k * (w + gap), 5.92, w, 1.24); st.tidy(ax)
        p = per[per.cell_type == ct]
        for si, s in enumerate(STAGES):
            q = p[p["sample"] == s]
            jit = np.linspace(-0.18, 0.18, len(q)) if len(q) > 1 else np.zeros(len(q))
            mk = np.where(q.AV.eq("Wholeheart"), "o", np.where(q.AV.eq("Atrium"), "^", "v"))
            for xx, yy, m in zip(si + jit, q.share * 100, mk):
                ax.scatter(xx, yy, s=5, marker=m, color=C[ct], alpha=0.55, linewidths=0, zorder=2)
        pv = pooled[pooled.cell_type == ct].set_index("sample").reindex(STAGES)
        ax.plot(range(4), pv.share * 100, color=C[ct], lw=1.0, zorder=3)
        ax.scatter(range(4), pv.share * 100, s=9, color=C[ct], edgecolors="white", linewidths=0.4, zorder=4)
        ax.set_xticks(range(4)); ax.set_xticklabels(["C", "3", "7", "30"])
        ax.set_xlim(-0.5, 3.5); ax.set_ylim(bottom=0)
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
        ax.set_title(HEAT_LABEL[ct], fontsize=st.FS_TITLE, color=C[ct], pad=2,
                     fontstyle="italic" if ct in italic_states else "normal")
        if k == 0:
            ax.set_ylabel("% of library cells")
    sh.text(x0 + 2.5 * w + 2 * gap, 5.66, "dpi (C, uninjured control)", ha="center", va="center",
            fontsize=st.FS_AXLAB, color=st.INK)

    # d: embedding
    sh.panel("d", 0.02, 5.28)
    emb_ok = emb_path.exists()
    axd1 = sh.ax(0.10, 3.22, 1.38, 1.80); axd2 = sh.ax(1.54, 3.22, 1.38, 1.80)
    for ax in (axd1, axd2):
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
    if emb_ok:
        e = pd.read_csv(emb_path, sep="\t")
        e["group"] = e.Cell_type.map(lambda t: t if t in C else ("Epicardium" if t.startswith("Epicardium") else "other fibroblasts"))
        e[["side", "order", "Cell", "heart", "Cell_type", "group", "retained", "umap1", "umap2"]].to_csv(
            pdir / "d_embedding_cells.tsv.gz", sep="\t", index=False)
        tgt = e[e.side == "target"]; src = e[e.side == "source"]
        axd1.scatter(src.umap1, src.umap2, s=0.5, c="#ECEDEE", linewidths=0, rasterized=True)
        for g in ["other fibroblasts", "Epicardium", "Fibroblasts (cfd)", "Fibroblasts (cxcl12a)", "Fibroblasts (const.)",
                  "Fibroblasts (proliferating)", "Fibroblasts (nppc)", "Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)"]:
            q = tgt[tgt.group == g]
            axd1.scatter(q.umap1, q.umap2, s=0.5, c=C[g], linewidths=0, rasterized=True)
        ptitle(axd1, f"7 dpi cells by state (n = {len(tgt):,})")
        col = src[src.Cell_type == "Fibroblasts (col11a1a)"]
        axd2.scatter(e.umap1, e.umap2, s=0.5, c="#ECEDEE", linewidths=0, rasterized=True)
        c12 = tgt[tgt.Cell_type == "Fibroblasts (col12a1a)"]
        axd2.scatter(c12.umap1, c12.umap2, s=0.5, c="#BCD3E3", linewidths=0, rasterized=True)
        rj, rt = col[~col.retained], col[col.retained]
        axd2.scatter(rj.umap1, rj.umap2, s=2.0, c="#8E9499", edgecolors="none", rasterized=True)
        axd2.scatter(rt.umap1, rt.umap2, s=3.0, c=C["Fibroblasts (col11a1a)"], edgecolors="white", linewidths=0.15,
                     rasterized=True)
        ptitle(axd2, "3 dpi col11a1a cells by gate")
        for ax in (axd1, axd2):
            ax.set_xlim(e.umap1.min() - 0.3, e.umap1.max() + 0.3); ax.set_ylim(e.umap2.min() - 0.3, e.umap2.max() + 0.3)
        hs = [Line2D([], [], marker="o", ls="", ms=2.6, color=C["Fibroblasts (col11a1a)"], label=f"retained ({len(rt)})"),
              Line2D([], [], marker="o", ls="", ms=2.6, color="#8E9499", label=f"rejected ({len(rj)})"),
              Line2D([], [], marker="o", ls="", ms=2.6, color="#BCD3E3", label="7 dpi col12a1a")]
        axd2.legend(handles=hs, loc="upper left", bbox_to_anchor=(0.0, -0.01), frameon=False, fontsize=st.FS_SUB,
                    handletextpad=0.1, borderaxespad=0, ncol=1)
        keys = ["Fibroblasts (col12a1a)", "Fibroblasts (col11a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)",
                "Fibroblasts (const.)", "Fibroblasts (cxcl12a)", "Fibroblasts (cfd)", "Epicardium", "other fibroblasts"]
        hs = [Line2D([], [], marker="o", ls="", ms=2.6, color=C[k], label=SHORT.get(k, k)) for k in keys]
        axd1.legend(handles=hs, loc="upper left", bbox_to_anchor=(0.0, -0.01), frameon=False, fontsize=st.FS_SUB,
                    handletextpad=0.05, borderaxespad=0, ncol=3, columnspacing=0.35)
    else:
        for ax in (axd1, axd2):
            ax.text(0.5, 0.5, "embedding pending\n(34_ embed stage, TACC)", ha="center", va="center",
                    transform=ax.transAxes, fontsize=st.FS_ANNOT, color=st.INK)
            ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, fill=False, ec=st.GUIDE, lw=0.5))

    # f: retained vs rejected col11a1a markers (next to the embedding)
    fg = ["col12a1a", "postnb", "fn1b", "mmp2", "dcn", "lum", "col6a1", "aldh1a2", "col11a1a", "tnc", "tagln",
          "loxl2a", "tnfaip6", "eno1a"]
    gf = data_genes(pdir, UNITS["3dpi->7dpi"], "source", "Fibroblasts (col11a1a)", fg, "e_col11a1a_markers")
    sh.panel("e", 3.02, 5.28)
    axf = sh.ax(3.52, 3.30, 0.50, 1.78)
    mean = np.c_[gf.mean_lognorm_retained, gf.mean_lognorm_rejected]
    det = np.c_[gf.detection_retained, gf.detection_rejected]
    dotplot(axf, fg, [f"ret.\n{int(gf.retained_cells.iloc[0])}", f"rej.\n{int(gf.rejected_cells.iloc[0])}"],
            mean, det, VMAX, expr_cmap, size_max=20)
    axf.axhline(7.5, color=st.GUIDE, lw=0.6)
    axf.tick_params(axis="x", labelsize=st.FS_SUB)
    ptitle(axf, "3 dpi col11a1a", pad=3)

    # e: where retained source mass goes
    f37 = data_flows(pdir, "3dpi->7dpi", ["Fibroblasts (col11a1a)"], "f_flows_3to7")
    f730 = data_flows(pdir, "7dpi->30dpi", ["Fibroblasts (col12a1a)", "Fibroblasts (nppc)"], "f_flows_7to30")
    sh.panel("f", 4.18, 5.28)
    axe = sh.ax(4.98, 4.06, 2.12, 0.98)
    order = ["Fibroblasts (col12a1a)", "Fibroblasts (col11a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)",
             "Fibroblasts (const.)", "Fibroblasts (cxcl12a)", "Fibroblasts (cfd)", "other fibroblasts", "Epicardium",
             "Endocardium", "Cardiomyocytes", "Smooth muscle cells", "Macrophages", "Myelin cells", "other"]
    rows, labs = [], []
    for g, src_t, lab in ((f37, "Fibroblasts (col11a1a)", "col11a1a 3→7"),
                          (f730, "Fibroblasts (col12a1a)", "col12a1a 7→30"),
                          (f730, "Fibroblasts (nppc)", "nppc 7→30")):
        x = g[g.source_type == src_t]
        rows.append((lab, dict(zip(x.target_group, x.row_share))))
        labs.append(f"{lab}\n{int(x.source_retained_cells.iloc[0])} / {int(x.source_cells.iloc[0]):,} ret.")
    stacked_bars(axe, rows, order, labs)
    for t in axe.get_yticklabels():
        t.set_fontsize(st.FS_SUB)
    axe.set_xlabel("share of retained outgoing mass")
    ptitle(axe, "Target states of retained source cells", pad=3)
    used = [g for g in order if any(r[1].get(g, 0) > 0.004 for r in rows)]
    lge = sh.ax(4.30, 3.10, 2.85, 0.42); lge.set_axis_off()
    lge.legend(handles=[Rectangle((0, 0), 1, 1, color=C[g], label=SHORT.get(g, g).replace("Smooth muscle cells", "smooth muscle")
                                  .replace("other fibroblasts", "other fib.").replace("Cardiomyocytes", "CM"))
                        for g in used], ncol=5, loc="upper left", frameon=False, fontsize=st.FS_SUB, handlelength=0.9,
               handleheight=0.7, handletextpad=0.3, columnspacing=0.55, borderaxespad=0)

    # ================= band 3: Myelin / Schwann-like cells
    sh.fig.add_artist(Line2D([0.02 / W, 7.15 / W], [2.96 / H, 2.96 / H], color=st.GUIDE, lw=0.6))
    sh.text(0.02, 2.90, "Myelin (Schwann-like) cells", fontsize=st.FS_AXLAB + 0.6, color=C["Myelin cells"], va="top")

    ig = ["mbpa", "mbpb", "mpz", "plp1b", "sox10", "foxd3", "egr2b", "elavl3", "snap25a", "col1a1a", "kdrl", "mfap4"]
    idt = data_myelin_identity(pdir, ig)
    sh.panel("g", 0.02, 2.68)
    axg = sh.ax(0.52, 0.50, 0.92, 1.86)
    colsg = [("Myelin cells", s) for s in STAGES] + [("Neuronal cells", "untreated_7dpi"), ("all other cells", "untreated_7dpi")]
    mean = np.zeros((len(ig), len(colsg))); det = np.zeros_like(mean)
    for j, (grp, s) in enumerate(colsg):
        q = idt[(idt.group == grp) & (idt["sample"] == s)].set_index("gene")
        mean[:, j] = q.loc[ig, "mean_lognorm"].to_numpy(); det[:, j] = q.loc[ig, "detection"].to_numpy()
    ncell = [int(idt[(idt.group == grp) & (idt["sample"] == s)].cells.iloc[0]) for grp, s in colsg]
    dotplot(axg, ig, ["C", "3", "7", "30", "N", "O"], mean, det, VMAX, expr_cmap, size_max=20)
    axg.axvline(3.5, color=st.GUIDE, lw=0.6); axg.axhline(6.5, color=st.GUIDE, lw=0.6)
    axg.tick_params(axis="x", labelsize=st.FS_SUB)
    axg.text(1.5, -0.13, "Myelin cells, dpi", transform=axg.get_xaxis_transform(), ha="center", va="top",
             fontsize=st.FS_SUB, color=st.INK)
    axg.text(4.5, -0.13, "7 dpi refs", transform=axg.get_xaxis_transform(), ha="center", va="top",
             fontsize=st.FS_SUB, color=st.INK)
    ptitle(axg, "Marker identity", pad=3)
    pd.DataFrame({"column": ["Myelin Ctrl", "Myelin 3dpi", "Myelin 7dpi", "Myelin 30dpi", "Neuronal 7dpi (N)",
                             "all other cells 7dpi (O)"], "cells": ncell}).to_csv(pdir / "g_identity_columns.tsv",
                                                                                   sep="\t", index=False)

    lib = data_myelin_library(pdir)
    sh.panel("h", 1.55, 2.68)
    axh = sh.ax(1.98, 1.52, 0.86, 0.86); st.tidy(axh)
    mk = {"Wholeheart": ("o", C["Myelin cells"]), "Atrium": ("^", "#0B4F4F"), "Ventricle": ("v", "#7CC2C2")}
    for si, s in enumerate(STAGES):
        q = lib[lib["sample"] == s]
        jit = np.linspace(-0.2, 0.2, len(q)) if len(q) > 1 else np.zeros(len(q))
        for xx, (_, r) in zip(si + jit, q.iterrows()):
            m, col_ = mk[r.AV]
            axh.scatter(xx, r.myelin_share * 100, s=8, marker=m, color=col_, linewidths=0)
    axh.set_xticks(range(4)); axh.set_xticklabels(["C", "3", "7", "30"]); axh.set_xlim(-0.5, 3.5)
    axh.set_ylabel("% of library cells"); axh.set_ylim(0, 1.8); axh.set_yticks([0, 0.5, 1.0, 1.5])
    axh.set_xlabel("dpi", labelpad=1)
    ptitle(axh, "Abundance per library", pad=3)
    axh.legend(handles=[Line2D([], [], marker=mk[k][0], ls="", color=mk[k][1], ms=2.6, label=l) for k, l in
                        (("Wholeheart", "whole heart"), ("Atrium", "atrium"), ("Ventricle", "ventricle"))],
               loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=st.FS_SUB, handletextpad=0.1,
               borderaxespad=0.1)

    core = data_myelin_core(pdir)
    sh.panel("i", 1.55, 1.12)
    axi = sh.ax(1.98, 0.34, 1.15, 0.68); st.tidy(axi)
    comps = [("Ctrl->3dpi", "source", "C"), ("Ctrl->3dpi", "target", "3"), ("3dpi->7dpi", "source", "3"),
             ("3dpi->7dpi", "target", "7"), ("7dpi->30dpi", "source", "7"), ("7dpi->30dpi", "target", "30")]
    for k, (step, side, lab) in enumerate(comps):
        q = core[(core.unit == UNITS[step]) & (core.side == side)].set_index("retained")
        for rflag, dx, colr in ((True, -0.18, C["Myelin cells"]), (False, 0.18, REJ)):
            if rflag in q.index:
                v = q.loc[rflag]; axi.bar(k + dx, v.fraction_core_myelin_positive, width=0.34, color=colr)
                axi.text(k + dx, v.fraction_core_myelin_positive + 0.03, str(int(v.cells)), ha="center", va="bottom",
                         fontsize=st.FS_MIN, color=st.INK, rotation=90)
    axi.set_xticks(range(6)); axi.set_xticklabels([c[2] for c in comps], fontsize=st.FS_SUB)
    axi.set_ylim(0, 1.3); axi.set_yticks([0, 0.5, 1]); axi.set_ylabel("core-myelin$^+$")
    for k in (1.5, 3.5):
        axi.axvline(k, color=st.GUIDE, lw=0.5)
    ptitle(axi, "Myelin-gene$^+$ fraction by gate", pad=2)
    for k, lab in enumerate(["Ctrl→3", "3→7", "7→30"]):
        axi.text(2 * k + 0.5, -0.30, lab, transform=axi.get_xaxis_transform(), ha="center", va="top",
                 fontsize=st.FS_SUB, color=st.INK)

    jg = ["mbpa", "mbpb", "mpz", "plp1b", "pmp22b", "cd59", "scn4ab", "s100a10b", "anxa2a", "calm3a", "serpinh1b",
          "krt18", "junba", "socs3b"]
    j1 = data_genes(pdir, UNITS["3dpi->7dpi"], "target", "Myelin cells", jg, "j_myelin_markers_3to7_target")
    j2 = data_genes(pdir, UNITS["7dpi->30dpi"], "source", "Myelin cells", jg, "j_myelin_markers_7to30_source")
    sh.panel("j", 3.35, 2.68)
    axj = sh.ax(3.90, 0.50, 0.80, 1.86)
    mean = np.c_[j1.mean_lognorm_retained, j1.mean_lognorm_rejected, j2.mean_lognorm_retained, j2.mean_lognorm_rejected]
    det = np.c_[j1.detection_retained, j1.detection_rejected, j2.detection_retained, j2.detection_rejected]
    labs_j = [f"ret.\n{int(j1.retained_cells.iloc[0])}", f"rej.\n{int(j1.rejected_cells.iloc[0])}",
              f"ret.\n{int(j2.retained_cells.iloc[0])}", f"rej.\n{int(j2.rejected_cells.iloc[0])}"]
    dotplot(axj, jg, labs_j, mean, det, VMAX, expr_cmap, size_max=20)
    axj.axvline(1.5, color=st.GUIDE, lw=0.6); axj.axhline(5.5, color=st.GUIDE, lw=0.6)
    axj.tick_params(axis="x", labelsize=st.FS_SUB)
    axj.text(0.5, -0.17, "vs 3 dpi", transform=axj.get_xaxis_transform(), ha="center", va="top",
             fontsize=st.FS_SUB, color=st.INK)
    axj.text(2.5, -0.17, "vs 30 dpi", transform=axj.get_xaxis_transform(), ha="center", va="top",
             fontsize=st.FS_SUB, color=st.INK)
    ptitle(axj, "7 dpi Myelin cells", pad=3)

    fm = pd.concat([data_flows(pdir, s, ["Myelin cells"], f"k_myelin_flows_{s.replace('->', '_to_')}")
                    for s in ("Ctrl->3dpi", "3dpi->7dpi", "7dpi->30dpi")])
    sh.panel("k", 4.85, 2.68)
    axk = sh.ax(5.62, 1.62, 1.45, 0.70)
    order_k = ["Myelin cells", "Endocardium", "Cardiomyocytes", "Fibroblasts (const.)", "other fibroblasts",
               "Smooth muscle cells", "Macrophages", "Epicardium", "Fibroblasts (col12a1a)", "Fibroblasts (col11a1a)",
               "Fibroblasts (nppc)", "Fibroblasts (proliferating)", "Fibroblasts (cxcl12a)", "Fibroblasts (cfd)", "other"]
    rows_k, labs_k = [], []
    for s, lab in (("Ctrl->3dpi", "Ctrl→3"), ("3dpi->7dpi", "3→7"), ("7dpi->30dpi", "7→30")):
        x = fm[fm.step == s]
        rows_k.append((lab, dict(zip(x.target_group, x.row_share))))
        labs_k.append(f"{lab}  ({int(x.source_retained_cells.iloc[0])} / {int(x.source_cells.iloc[0])})")
    stacked_bars(axk, rows_k, order_k, labs_k)
    for t in axk.get_yticklabels():
        t.set_fontsize(st.FS_SUB)
    axk.set_xlabel("share of retained outgoing mass", labelpad=1)
    ptitle(axk, "Target states of retained Myelin cells", pad=3)
    used_k = [g for g in order_k if any(r[1].get(g, 0) > 0.02 for r in rows_k)]
    lgk = sh.ax(4.95, 0.98, 2.2, 0.28); lgk.set_axis_off()
    lgk.legend(handles=[Rectangle((0, 0), 1, 1, color=C[g], label=SHORT.get(g, g).replace("Smooth muscle cells", "smooth muscle")
                                  .replace("other fibroblasts", "other fib.").replace("Cardiomyocytes", "CM")
                                  .replace("Myelin cells", "Myelin") if g != "other" else "other types")
                        for g in used_k],
               ncol=4, loc="upper left", frameon=False, fontsize=st.FS_SUB, handlelength=0.9, handleheight=0.7,
               handletextpad=0.3, columnspacing=0.55, borderaxespad=0)

    # shared expression keys (f, g, j)
    colorbar(sh, 5.10, 0.50, 0.55, 0.06, expr_cmap, VMAX, "mean log expr. (e, g, j)", ticks=[0, VMAX])
    sz = sh.ax(5.95, 0.34, 0.95, 0.40); sz.set_axis_off(); sz.set_xlim(0, 3); sz.set_ylim(0, 1)
    for k, d in enumerate((0.25, 0.5, 1.0)):
        sz.scatter(0.5 + k, 0.50, s=d * 20, c="white", edgecolors=st.INK, linewidths=0.3)
        sz.text(0.5 + k, 0.08, f"{int(d * 100)}%", ha="center", va="center", fontsize=st.FS_SUB, color=st.INK)
    sz.text(1.5, 0.92, "cells detected", ha="center", va="bottom", fontsize=st.FS_SUB, color=st.INK)

    src = [
        ("a", "a_timeline.tsv; a_cohorts.tsv", "zf_bio_20261217/tables/census.tsv, census_per_heart.tsv (32_, job 1245599)"),
        ("b", "b_rejected_fraction_by_type.tsv", "zf_bio_20261217/tables/rejection_landscape.tsv (32_; gates of job 1241553)"),
        ("c", "c_fibroblast_share_pooled.tsv; c_fibroblast_share_per_library.tsv", "zf_bio_20261217/tables/census*.tsv"),
        ("d", "d_embedding_cells.tsv.gz", "34_ embed stage (TACC) on zf_full_20261216 coords.npz + cells.tsv.gz + h5ad"),
        ("e", "e_col11a1a_markers.tsv", "zf_two_stories_20261217/tables/retained_vs_rejected_genes.tsv.gz (33_, job 1245809)"),
        ("f", "f_flows_3to7*.tsv; f_flows_7to30*.tsv", "zf_bio_20261217/tables/flows_all_methods.tsv.gz, method 'ConfidenceOT-UOT (retained block)'"),
        ("g", "h_myelin_identity_markers.tsv; g_identity_columns.tsv", "zf_two_stories_20261217/tables/B_marker_panel.tsv (33_)"),
        ("h", "i_myelin_share_per_library.tsv", "zf_two_stories_20261217/tables/B_myelin_per_heart.tsv (33_)"),
        ("i", "j_myelin_core_positive.tsv", "zf_two_stories_20261217/tables/focus_cell_programmes.tsv.gz (33_)"),
        ("j", "j_myelin_markers_3to7_target.tsv; j_myelin_markers_7to30_source.tsv", "retained_vs_rejected_genes.tsv.gz (33_)"),
        ("k", "k_myelin_flows_*.tsv", "zf_bio_20261217/tables/flows_all_methods.tsv.gz, retained block"),
    ]
    pd.DataFrame(src, columns=["panel", "panel_data_files", "production_source"]).to_csv(
        pdir / "PANEL_SOURCES.tsv", sep="\t", index=False)

    stem = "Figure_Zebrafish_Application"
    sh.fig.savefig(out / f"{stem}.svg", facecolor="white")
    sh.save(out, stem, dpi=450)
    json.dump({"embedding_present": bool(emb_ok), "config": CFG}, open(out / "render_log.json", "w"), indent=1)

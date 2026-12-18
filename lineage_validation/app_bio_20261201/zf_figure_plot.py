"""Plot stage of 34_zebrafish_application_figure.py: the zebrafish application figures from existing full-cell tables.

Figures (user spec 2026-12-17, final refinement):
  Figure_Zebrafish_Overview      a  global cell-state flow, all cells, true abundance (PDX flow grammar)
                                 b  focused flow of the fibroblast states and Myelin cells, % of all cells, own y-scales
  Figure_Zebrafish_Biology       a-d fibroblast remodelling, e-i Myelin / Schwann-like cells
  Figure_Zebrafish_S_Rejection   supplementary: rejected fraction of every author cell type, both sides of every pair

Inputs (all full-cell, untreated trajectory, l5best = primary configuration):
  zf_bio_20261217/tables         32_zebrafish_biology.py, TACC job 1245599 (from production fits, job 1241553)
  zf_two_stories_20261217/tables 33_zebrafish_two_stories.py, TACC job 1245809
  fig_zf_application/embed/      34_ embed stage, TACC job 1245881: per-cell UMAP in production coordinates
Every plotted number is written to fig_zf_application/panel_data/<figure>_<panel>_*.tsv before it is drawn.
No coupling is rebuilt, nothing is refitted or subsampled.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Rectangle

import nbt_style as st

HERE = Path(__file__).resolve().parent
BIO = HERE / "zf_bio_20261217" / "tables"
TWO = HERE / "zf_two_stories_20261217" / "tables"
CFG = "l5best"
STAGES = ["Ctrl", "untreated_3dpi", "untreated_7dpi", "untreated_30dpi"]
STAGE_LAB = {"Ctrl": "uninjured", "untreated_3dpi": "3 dpi", "untreated_7dpi": "7 dpi", "untreated_30dpi": "30 dpi"}
PAIRS = ["Ctrl->3dpi", "3dpi->7dpi", "7dpi->30dpi"]
PAIR_LAB = {"Ctrl->3dpi": "uninjured → 3 dpi", "3dpi->7dpi": "3 → 7 dpi", "7dpi->30dpi": "7 → 30 dpi"}
UNITS = {"Ctrl->3dpi": "Zebrafish_untreated_Ctrl_to_3dpi", "3dpi->7dpi": "Zebrafish_untreated_3dpi_to_7dpi",
         "7dpi->30dpi": "Zebrafish_untreated_7dpi_to_30dpi"}
RB = "ConfidenceOT-UOT (retained block)"
REJ = "#8E9499"

# ---------------------------------------------------------------- one grouping and one colour per group, every panel
FIB_GROUPS = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)",
              "Fibroblasts (const.)", "Fibroblasts (cxcl12a)", "Fibroblasts (cfd)", "other fibroblasts"]
OTHER_GROUPS = ["Epicardium", "Endocardium", "Cardiomyocytes", "Vessels and smooth muscle", "Immune cells",
                "Myelin cells", "other"]
GROUPS = FIB_GROUPS + OTHER_GROUPS          # top to bottom in the flows, left to right in the bars
COL = {"Fibroblasts (col11a1a)": "#C0392B", "Fibroblasts (col12a1a)": "#2C6E9B", "Fibroblasts (nppc)": "#7D3C98",
       "Fibroblasts (proliferating)": "#D4A017", "Fibroblasts (const.)": "#4E8A6B", "Fibroblasts (cxcl12a)": "#8FB8A0",
       "Fibroblasts (cfd)": "#A7C4D9", "other fibroblasts": "#C9B79C", "Epicardium": "#B4702A",
       "Endocardium": "#5B5EA6", "Cardiomyocytes": "#D98C8C", "Vessels and smooth muscle": "#9C8F80",
       "Immune cells": "#6F6F6F", "Myelin cells": "#1A8C8C", "other": "#E2D3E6", "minor": "#E6E8EA"}
LAB = {"Fibroblasts (col11a1a)": "col11a1a fib.", "Fibroblasts (col12a1a)": "col12a1a fib.",
       "Fibroblasts (nppc)": "nppc fib.", "Fibroblasts (proliferating)": "proliferating fib.",
       "Fibroblasts (const.)": "constitutive fib.", "Fibroblasts (cxcl12a)": "cxcl12a fib.",
       "Fibroblasts (cfd)": "cfd fib.", "other fibroblasts": "other fib.", "Epicardium": "epicardium",
       "Endocardium": "endocardium", "Cardiomyocytes": "cardiomyocytes", "Vessels and smooth muscle": "vessels, SMC",
       "Immune cells": "immune cells", "Myelin cells": "Myelin cells", "other": "neuronal, prolif. cells",
       "minor": "other targets"}
SHORT = {"Fibroblasts (col11a1a)": "col11a1a", "Fibroblasts (col12a1a)": "col12a1a", "Fibroblasts (nppc)": "nppc",
         "Fibroblasts (proliferating)": "prolif.", "Fibroblasts (const.)": "const.", "Fibroblasts (cxcl12a)": "cxcl12a",
         "Fibroblasts (cfd)": "cfd", "other fibroblasts": "other fib.", "Epicardium": "epicard.",
         "Endocardium": "endocard.", "Cardiomyocytes": "CM", "Vessels and smooth muscle": "vessels, SMC",
         "Immune cells": "immune", "Myelin cells": "Myelin", "other": "other", "minor": "other targets"}
ITALIC = ("Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)")
WHITE_INK = ("Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (const.)",
             "Endocardium", "Myelin cells", "Immune cells", "Epicardium")


def group_of(t: str) -> str:
    """Author cell type -> display group (identical in every figure)."""
    if t in GROUPS:
        return t
    if t.startswith("Fibroblasts (") or t in ("Valve fibroblasts", "Perivascular cells"):
        return "other fibroblasts"
    for p in ("Epicardium", "Endocardium", "Cardiomyocytes"):
        if t.startswith(p):
            return p
    if t.startswith("Bl.ves.EC") or t == "Smooth muscle cells":
        return "Vessels and smooth muscle"
    if t in ("Macrophages", "Monocytes", "Neutrophils", "T-cells", "B-cells"):
        return "Immune cells"
    if t in ("Neuronal cells", "Proliferating cells"):
        return "other"
    raise SystemExit(f"group_of: unmapped cell type {t!r}")


def tint(c: str, f: float = 0.30) -> tuple:
    r, g, b = (int(c[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return (1 - f + f * r, 1 - f + f * g, 1 - f + f * b)


def italic_label(g: str) -> dict:
    return {"fontstyle": "italic"} if g in ITALIC else {}


# =============================================================================================== panel data
def data_timeline(pdir: Path) -> pd.DataFrame:
    c = pd.read_csv(BIO / "census.tsv", sep="\t")
    c.groupby(["sample", "treatment"])[["sample_cells", "hearts_total"]].first().reset_index().to_csv(
        pdir / "fig1_cohorts_all_treatments.tsv", sep="\t", index=False)
    c = c[c["sample"].isin(STAGES)]
    t = c.groupby("sample")[["sample_cells", "hearts_total"]].first().reindex(STAGES).reset_index()
    ph = pd.read_csv(BIO / "census_per_heart.tsv", sep="\t")
    ph = ph[ph["sample"].isin(STAGES)].drop_duplicates(["sample", "heart"])
    lib = ph.groupby("sample").AV.apply(lambda s: ";".join(f"{k}:{v}" for k, v in s.value_counts().items()))
    t["libraries_by_type"] = t["sample"].map(lib)
    t.to_csv(pdir / "fig1_timeline.tsv", sep="\t", index=False)
    return t


def data_flow(pdir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Segments: every untreated cell of each pair and side, by group (rejection_landscape.tsv = production gates).
    Ribbons: coupling mass on the retained x retained block (flows_all_methods.tsv.gz, method RB = production
    flows.tsv support 'active'), summed by source group x target group, with the end heights used in the drawing."""
    r = pd.read_csv(BIO / "rejection_landscape.tsv", sep="\t")
    r = r[(r.config == CFG) & (r.treatment == "untreated")].copy()
    r["group"] = r.cell_type.map(group_of)
    seg = r.groupby(["step", "side", "time", "group"], as_index=False)[["cells", "rejected"]].sum()
    tot = r.groupby(["step", "side"]).agg(side_cells=("cells", "sum"), side_rejected=("rejected", "sum"),
                                          side_rejected_fraction=("side_rejected_fraction", "first")).reset_index()
    seg = seg.merge(tot, on=["step", "side"])
    seg["retained"] = seg.cells - seg.rejected
    seg["share_of_cells"] = seg.cells / seg.side_cells
    seg["retained_share_of_cells"] = seg.retained / seg.side_cells
    seg["rejected_share_of_cells"] = seg.rejected / seg.side_cells
    chk = tot.side_rejected / tot.side_cells - tot.side_rejected_fraction
    assert (chk.abs() < 1e-9).all(), chk
    # the two bars of an intermediate time point hold the same cells
    for a_, b_ in (("Ctrl->3dpi", "3dpi->7dpi"), ("3dpi->7dpi", "7dpi->30dpi")):
        x = seg[(seg.step == a_) & (seg.side == "target")].set_index("group").cells.sort_index()
        y = seg[(seg.step == b_) & (seg.side == "source")].set_index("group").cells.sort_index()
        assert x.equals(y), (a_, b_)
    f = pd.read_csv(BIO / "flows_all_methods.tsv.gz", sep="\t")
    f = f[(f.config == CFG) & (f.treatment == "untreated")]
    allm = f[f.method == "ConfidenceOT-UOT (all entries)"].groupby("step").mass.sum()
    f = f[f.method == RB].copy()
    f["source_group"] = f.source_type.map(group_of); f["target_group"] = f.target_type.map(group_of)
    rib = f.groupby(["step", "source_group", "target_group"], as_index=False).mass.sum()
    rows = []
    for step in PAIRS:
        M = rib[rib.step == step].pivot(index="source_group", columns="target_group", values="mass").reindex(
            index=GROUPS, columns=GROUPS).fillna(0.0)
        R = M.div(M.sum(1).replace(0, np.nan), axis=0).fillna(0.0)
        Cn = M.div(M.sum(0).replace(0, np.nan), axis=1).fillna(0.0)
        s = seg[(seg.step == step) & (seg.side == "source")].set_index("group").reindex(GROUPS).fillna(0)
        t = seg[(seg.step == step) & (seg.side == "target")].set_index("group").reindex(GROUPS).fillna(0)
        T = M.to_numpy().sum()
        for gs in GROUPS:
            for gt in GROUPS:
                m = M.loc[gs, gt]
                if m <= 0:
                    continue
                rows.append({"step": step, "source_group": gs, "target_group": gt, "mass": m,
                             "share_of_retained_block_mass": m / T, "row_fraction": R.loc[gs, gt],
                             "column_fraction": Cn.loc[gs, gt],
                             "source_end_height": s.loc[gs, "retained_share_of_cells"] * R.loc[gs, gt],
                             "target_end_height": t.loc[gt, "retained_share_of_cells"] * Cn.loc[gs, gt],
                             "retained_block_mass": T, "all_entries_mass": float(allm[step]),
                             "retained_block_share_of_fitted_mass": T / float(allm[step])})
    ribs = pd.DataFrame(rows)
    seg.to_csv(pdir / "fig1_flow_segments.tsv", sep="\t", index=False)
    ribs.to_csv(pdir / "fig1_flow_ribbons.tsv", sep="\t", index=False)
    return seg, ribs


HEAT_ORDER = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)",
              "Fibroblasts (const.)", "Fibroblasts (cxcl12a)", "Fibroblasts (cfd)", "Fibroblasts (spock3)",
              "Fibroblasts (mpeg1.1)", "Valve fibroblasts", "Perivascular cells", "Epicardium (Atrium)",
              "Epicardium (Ventricle)", "Endocardium (Atrium)", "Endocardium (Ventricle)", "Endocardium (frzb)",
              "Cardiomyocytes (Atrium)", "Cardiomyocytes (Ventricle)", "Cardiomyocytes (ttn.2)",
              "Cardiomyocytes (proliferating)", "Smooth muscle cells", "Bl.ves.EC (apnln)", "Bl.ves.EC (lyve1)",
              "Bl.ves.EC (plvapb)", "Macrophages", "Monocytes", "Neutrophils", "T-cells", "B-cells",
              "Myelin cells", "Neuronal cells", "Proliferating cells"]
HEAT_COLS = [(p, s) for p in PAIRS for s in ("source", "target")]


def data_heatmap(pdir: Path) -> pd.DataFrame:
    r = pd.read_csv(BIO / "rejection_landscape.tsv", sep="\t")
    r = r[(r.config == CFG) & (r.treatment == "untreated")]
    missing = sorted(set(r.cell_type) - set(HEAT_ORDER))
    assert not missing, missing
    rows = []
    for ct in HEAT_ORDER:
        for step, side in HEAT_COLS:
            g = r[(r.cell_type == ct) & (r.step == step) & (r.side == side)]
            rows.append({"cell_type": ct, "step": step, "side": side,
                         "cells": int(g.cells.iloc[0]) if len(g) else 0,
                         "rejected": int(g.rejected.iloc[0]) if len(g) else 0,
                         "rejected_fraction": float(g.rejected_fraction.iloc[0]) if len(g) else np.nan})
    d = pd.DataFrame(rows)
    d.to_csv(pdir / "figS1_rejected_fraction_by_type.tsv", sep="\t", index=False)
    return d


FIB_TIME = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (const.)"]


def data_fib_time(pdir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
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
    c.to_csv(pdir / "fig2a_fibroblast_share_pooled.tsv", sep="\t", index=False)
    per.to_csv(pdir / "fig2a_fibroblast_share_per_library.tsv", sep="\t", index=False)
    return c, per


def data_targets(pdir: Path, step: str, sources: list[str], stem: str) -> pd.DataFrame:
    """Share of each retained source type's outgoing retained-block mass, by target display group."""
    f = pd.read_csv(BIO / "flows_all_methods.tsv.gz", sep="\t")
    f = f[(f.config == CFG) & (f.treatment == "untreated") & (f.step == step) & (f.method == RB) & f.source_type.isin(sources)]
    f = f.assign(target_group=f.target_type.map(group_of))
    g = f.groupby(["source_type", "target_group"], as_index=False).agg(row_share=("row_share", "sum"))
    meta = f.groupby("source_type")[["source_cells", "source_retained_cells"]].first().reset_index()
    g = g.merge(meta, on="source_type")
    for s, x in g.groupby("source_type"):
        assert abs(x.row_share.sum() - 1) < 1e-6, (step, s, x.row_share.sum())
    g.insert(0, "step", step)
    f[["source_type", "target_type", "target_group", "row_share", "mass", "source_cells", "source_retained_cells",
       "target_cells", "target_retained_cells"]].to_csv(pdir / f"{stem}_by_target_type.tsv", sep="\t", index=False)
    g.to_csv(pdir / f"{stem}.tsv", sep="\t", index=False)
    return g


def data_genes(pdir: Path, unit: str, side: str, ct: str, genes: list[str], stem: str) -> pd.DataFrame:
    d = pd.read_csv(TWO / "retained_vs_rejected_genes.tsv.gz", sep="\t")
    d = d[(d.config == CFG) & (d.unit == unit) & (d.side == side) & (d.cell_type == ct)].set_index("gene")
    missing = [g for g in genes if g not in d.index]
    if missing:
        raise SystemExit(f"{stem}: genes not in the comparison table {missing}")
    x = d.loc[genes, ["rejected_cells", "retained_cells", "mean_lognorm_retained", "mean_lognorm_rejected",
                      "detection_retained", "detection_rejected", "auc_rejected_over_retained", "q_bh",
                      "hearts_same_sign", "hearts_evaluable"]].reset_index()
    x.insert(0, "comparison", f"{unit}|{side}|{ct}")
    x.to_csv(pdir / f"{stem}.tsv", sep="\t", index=False)
    return x


def data_myelin_identity(pdir: Path, genes: list[str]) -> pd.DataFrame:
    b = pd.read_csv(TWO / "B_marker_panel.tsv", sep="\t")
    b = b[b["sample"].isin(STAGES) & b.gene.isin(genes)]
    b.to_csv(pdir / "fig2e_myelin_identity_markers.tsv", sep="\t", index=False)
    return b


def data_myelin_library(pdir: Path) -> pd.DataFrame:
    m = pd.read_csv(TWO / "B_myelin_per_heart.tsv", sep="\t")
    m = m[m["sample"].isin(STAGES)]
    m.to_csv(pdir / "fig2f_myelin_share_per_library.tsv", sep="\t", index=False)
    return m


def data_myelin_core(pdir: Path) -> pd.DataFrame:
    f = pd.read_csv(TWO / "focus_cell_programmes.tsv.gz", sep="\t")
    f = f[(f.config == CFG) & (f.cell_type == "Myelin cells") & f.unit.isin(UNITS.values())]
    g = f.groupby(["unit", "side", "retained"]).agg(cells=("core_myelin_any", "size"),
                                                    core_myelin_positive=("core_myelin_any", "sum")).reset_index()
    g["fraction_core_myelin_positive"] = g.core_myelin_positive / g.cells
    g.to_csv(pdir / "fig2g_myelin_core_positive.tsv", sep="\t", index=False)
    return g


# =============================================================================================== drawing helpers
def heart(ax, x, y, s, injured=False, color="#E9C9C9"):
    """Ventricle glyph (same drawing as the earlier zebrafish design panel, report_20261201_bio/fw_design.py)."""
    ax.add_patch(Polygon([(x - s, y + 0.25 * s), (x - 0.75 * s, y + 0.9 * s), (x, y + 0.55 * s), (x + 0.75 * s, y + 0.9 * s),
                          (x + s, y + 0.25 * s), (x, y - s)], closed=True, fc=color, ec=st.INK, lw=0.5, zorder=4,
                         joinstyle="round", clip_on=False))
    if injured:
        ax.add_patch(Polygon([(x - 0.35 * s, y - 0.45 * s), (x + 0.35 * s, y - 0.45 * s), (x, y - s)], closed=True,
                             fc="#C0392B", ec="none", zorder=5, clip_on=False))


def ptitle(ax, s, pad=2.5, **kw):
    ax.set_title(s, fontsize=st.FS_TITLE, color=st.INK, pad=pad, loc="left", **kw)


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


def gene_groups(ax, bounds, x=1.04):
    """bounds: list of (label, first_row, last_row, colour). Bracket + label to the right of a dot plot."""
    tr = ax.get_yaxis_transform()
    for lab, a, b, col in bounds:
        ax.plot([x, x], [a - 0.35, b + 0.35], transform=tr, color=col, lw=0.7, clip_on=False, solid_capstyle="butt")
        ax.text(x + 0.07, (a + b) / 2, lab, transform=tr, ha="left", va="center", fontsize=st.FS_SUB, color=col,
                rotation=90, linespacing=1.15)


def colorbar(sh, x, y, w, h, cmap, vmax, label, ticks=None, ticklabels=None):
    cax = sh.ax(x, y, w, h)
    cax.imshow(np.linspace(0, 1, 100)[None, :], aspect="auto", cmap=cmap, extent=(0, vmax, 0, 1))
    cax.set_yticks([]); cax.set_xticks(ticks if ticks is not None else [0, vmax])
    if ticklabels is not None:
        cax.set_xticklabels(ticklabels)
    cax.tick_params(length=1.2, labelsize=st.FS_SUB, pad=1)
    for s in cax.spines.values():
        s.set_linewidth(0.3)
    cax.set_title(label, fontsize=st.FS_SUB, pad=1.5, color=st.INK)
    return cax


def size_key(sh, x, y, size_max, w=0.80):
    sz = sh.ax(x, y, w, 0.34); sz.set_axis_off(); sz.set_xlim(0, 3); sz.set_ylim(0, 1)
    for k, d in enumerate((0.25, 0.5, 1.0)):
        sz.scatter(0.5 + k, 0.50, s=d * size_max, c="white", edgecolors=st.INK, linewidths=0.3)
        sz.text(0.5 + k, 0.06, f"{int(d * 100)}%", ha="center", va="center", fontsize=st.FS_SUB, color=st.INK)
    sz.text(1.5, 0.95, "cells detected", ha="center", va="bottom", fontsize=st.FS_SUB, color=st.INK)


def target_bars(ax, rows, minor=0.03, label_min=0.08):
    """rows: list of (label, {group: share}). 100% horizontal bars in GROUPS order; groups below `minor` in every row
    are pooled as 'other targets' at the end. Returns the groups drawn (for the legend)."""
    keep = [g for g in GROUPS if any(r[1].get(g, 0) >= minor for r in rows)]
    for i, (lab, shares) in enumerate(rows):
        vals = [(g, shares.get(g, 0.0)) for g in keep] + [("minor", sum(v for g, v in shares.items() if g not in keep))]
        left = 0.0
        for g, v in vals:
            if v <= 0:
                continue
            ax.barh(i, v, left=left, height=0.64, color=COL[g], edgecolor="white", linewidth=0.5)
            if v >= label_min:
                ax.text(left + v / 2, i, f"{v:.2f}".lstrip("0"), ha="center", va="center", fontsize=st.FS_SUB,
                        color="white" if g in WHITE_INK else st.INK)
            left += v
        assert abs(left - 1) < 1e-6, (lab, left)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows])
    ax.set_ylim(len(rows) - 0.5, -0.5); ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"]); st.tidy(ax)
    has_minor = any(sum(v for g, v in r[1].items() if g not in keep) > 0 for r in rows)
    return keep + (["minor"] if has_minor else [])


def fig_legend_swatch(sh, x, y, label, fc, ec=None, hatch=None, alpha=1.0, italic=False, color=None):
    W, H = sh.fig.get_size_inches()
    sh.fig.patches.append(Rectangle((x / W, (y - 0.03) / H), 0.09 / W, 0.06 / H, transform=sh.fig.transFigure,
                                    figure=sh.fig, facecolor=fc, edgecolor=ec or fc, hatch=hatch, lw=0, alpha=alpha))
    sh.text(x + 0.13, y, label, va="center", fontsize=st.FS_SUB, color=color or st.INK,
            fontstyle="italic" if italic else "normal", linespacing=1.2)


# =============================================================================================== flow drawing
BW, GAP = 0.085, 0.05  # bar width and the gap between a time point's two bars, in time-point units (PDX flow)


def _seg(seg, step, side):
    return seg[(seg.step == step) & (seg.side == side)].set_index("group").reindex(GROUPS).fillna(0)


def draw_bars(ax, seg, groups, pct_y=None):
    """Stacked bars of `groups` (in order) for every pair and side. Heights are shares of ALL cells of that time
    point, so a focused view keeps the true scale. Returns {(step, side): (x0, top_of_group, retained_height)}."""
    pos = {}
    hatch_lw = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    for k, step in enumerate(PAIRS):
        for side, x0 in (("source", k + GAP / 2), ("target", k + 1 - GAP / 2 - BW)):
            g = _seg(seg, step, side).loc[groups]
            share, ret = g.share_of_cells.to_numpy(), g.retained_share_of_cells.to_numpy()
            y = np.concatenate([[0], np.cumsum(share)])[:-1]
            for i, s in enumerate(groups):
                if share[i] <= 0:
                    continue
                ax.add_patch(Rectangle((x0, y[i]), BW, ret[i], facecolor=COL[s], lw=0))
                ax.add_patch(Rectangle((x0, y[i] + ret[i]), BW, share[i] - ret[i], facecolor=tint(COL[s]),
                                       edgecolor=COL[s], hatch="//////", lw=0))
            pos[step, side] = (x0, dict(zip(groups, y)), dict(zip(groups, ret)))
            if pct_y is not None:
                rej = float(_seg(seg, step, side).side_rejected_fraction.max())
                ax.text(x0 + (BW if side == "target" else 0), pct_y, f"{100 * rej:.0f}%",
                        ha="right" if side == "target" else "left", va="bottom", fontsize=st.FS_TICK, color=st.INK)
    plt.rcParams["hatch.linewidth"] = hatch_lw
    return pos


def draw_ribbons(ax, ribs, pos, groups, stubs=False):
    """Ribbons on the retained x retained block, PDX grammar: at the source end a band's height is the source
    group's retained share x the fraction of its retained mass going to that target group (row-normalised); at
    the target end, the target group's retained share x the fraction of its received mass from that source group
    (column-normalised). Ribbons therefore start and end inside retained (solid) segments only.
    With stubs=True (focused view) only ribbons between `groups` are drawn, with the same end heights as in the
    global view; the part of each retained segment coupled to groups outside the view is a short grey stub."""
    out = []
    for step in PAIRS:
        q = ribs[ribs.step == step].set_index(["source_group", "target_group"])
        xs0, ys, rs = pos[step, "source"]; xt0, yt, rt = pos[step, "target"]
        o_src = dict(ys); o_tgt = dict(yt)
        xl, xr = xs0 + BW, xt0
        xx = np.linspace(xl, xr, 48); w = (1 - np.cos(np.pi * (xx - xl) / (xr - xl))) / 2
        for gs in groups:
            for gt in groups:
                if (gs, gt) not in q.index:
                    continue
                ha = q.loc[(gs, gt), "source_end_height"]; hb = q.loc[(gs, gt), "target_end_height"]
                top = o_src[gs] + (o_tgt[gt] - o_src[gs]) * w
                bot = o_src[gs] + ha + (o_tgt[gt] + hb - o_src[gs] - ha) * w
                o_src[gs] += ha; o_tgt[gt] += hb
                ax.add_patch(Polygon(np.c_[np.r_[xx, xx[::-1]], np.r_[top, bot[::-1]]], closed=True,
                                     facecolor=COL[gs], alpha=0.42, lw=0))
        for gs in groups:
            assert o_src[gs] <= ys[gs] + rs[gs] + 1e-12, (step, gs)
        for gt in groups:
            assert o_tgt[gt] <= yt[gt] + rt[gt] + 1e-12, (step, gt)
        if stubs:
            L = 0.16 * (xr - xl)
            for gs in groups:   # retained source mass coupled to groups outside the view
                h = ys[gs] + rs[gs] - o_src[gs]
                if h > 1e-12:
                    ax.add_patch(Polygon([(xl, o_src[gs]), (xl + L, o_src[gs] + 0.25 * h), (xl + L, o_src[gs] + 0.75 * h),
                                          (xl, o_src[gs] + h)], closed=True, facecolor=st.NEUTRAL, alpha=0.55, lw=0))
                out.append({"step": step, "end": "source", "group": gs, "retained_height": rs[gs],
                            "height_outside_view": max(h, 0.0)})
            for gt in groups:   # retained target mass received from groups outside the view
                h = yt[gt] + rt[gt] - o_tgt[gt]
                if h > 1e-12:
                    ax.add_patch(Polygon([(xr, o_tgt[gt]), (xr - L, o_tgt[gt] + 0.25 * h), (xr - L, o_tgt[gt] + 0.75 * h),
                                          (xr, o_tgt[gt] + h)], closed=True, facecolor=st.NEUTRAL, alpha=0.55, lw=0))
                out.append({"step": step, "end": "target", "group": gt, "retained_height": rt[gt],
                            "height_outside_view": max(h, 0.0)})
    return pd.DataFrame(out)


def flow_axis(ax, ymax, ylab, ticks, ticklabels, top_pad=0.0):
    ax.set_xlim(-0.05, len(PAIRS) + 0.05); ax.set_ylim(ymax, -top_pad)
    ax.set_yticks(ticks); ax.set_yticklabels(ticklabels); ax.set_ylabel(ylab, labelpad=2)
    st.tidy(ax); ax.spines["bottom"].set_visible(False); ax.spines["left"].set_bounds(0, ymax)
    ax.set_xticks([])


# =============================================================================================== Figure 1: overview
def figure_overview(out: Path, pdir: Path) -> dict:
    W, H = 7.20, 5.86
    sh = st.Sheet(W, H)
    tl = data_timeline(pdir)
    seg, ribs = data_flow(pdir)
    fx, fw = 0.72, 5.05
    xlim = (-0.05, len(PAIRS) + 0.05)

    def xin(k):  # time-point position in inches on the sheet
        return fx + (k - xlim[0]) / (xlim[1] - xlim[0]) * fw

    # ---- a: global flow, all cells
    sh.panel("a", 0.02, H - 0.03)
    sh.text(0.24, H - 0.03, "All cells: composition, ConfidenceOT gates and retained-block coupling",
            fontsize=st.FS_TITLE, color=st.INK, va="top")
    ya, ha_ = 3.62, 1.80
    axa = sh.ax(fx, ya, fw, ha_)
    pos = draw_bars(axa, seg, GROUPS, pct_y=-0.012)
    draw_ribbons(axa, ribs, pos, GROUPS)
    flow_axis(axa, 1.0, "% of cells", [0, 0.25, 0.5, 0.75, 1], ["0", "25", "50", "75", "100"], top_pad=0.075)
    axh = sh.ax(fx, ya + ha_ + 0.02, fw, 0.28); axh.set_axis_off(); axh.set_xlim(0, fw); axh.set_ylim(0, 0.28)
    for k, (_, r) in enumerate(tl.iterrows()):
        xi = xin(k) - fx
        heart(axh, xi - 0.28, 0.13, 0.055, injured=r["sample"] != "Ctrl")
        axh.text(xi - 0.19, 0.13, STAGE_LAB[r["sample"]], ha="left", va="center", fontsize=st.FS_AXLAB, color=st.INK)
        sh.text(xin(k), ya - 0.05, f"{int(r.sample_cells):,} cells\n{int(r.hearts_total)} libraries", ha="center",
                va="top", fontsize=st.FS_SUB, color=st.INK, linespacing=1.25)
    sh.text(fx - 0.06, ya + ha_ - 0.01, "rejected", fontsize=st.FS_SUB, color=st.INK, va="bottom", ha="right")

    # legend (shared by a and b)
    lx, ly, ld = 5.98, H - 0.30, st.leading(st.FS_SUB) * 1.18
    sh.text(lx, ly, "Fibroblast states", fontsize=st.FS_SUB, color=st.INK, va="center")
    k = 0.0
    for g in FIB_GROUPS:
        k += 1
        fig_legend_swatch(sh, lx, ly - k * ld, LAB[g], COL[g], italic=g in ITALIC)
    k += 1.4
    sh.text(lx, ly - k * ld, "Other compartments", fontsize=st.FS_SUB, color=st.INK, va="center")
    for g in OTHER_GROUPS:
        k += 1
        fig_legend_swatch(sh, lx, ly - k * ld, LAB[g], COL[g])
    k += 1.6
    hatch_lw = plt.rcParams["hatch.linewidth"]; plt.rcParams["hatch.linewidth"] = 0.45
    fig_legend_swatch(sh, lx, ly - k * ld, "retained cells", st.INK)
    fig_legend_swatch(sh, lx, ly - (k + 1) * ld, "rejected cells", tint(st.INK), ec=st.INK, hatch="//////")
    fig_legend_swatch(sh, lx, ly - (k + 2.3) * ld, "coupling between\nretained cells", st.INK, alpha=0.42)
    fig_legend_swatch(sh, lx, ly - (k + 4.0) * ld, "coupling to / from\ngroups outside b", st.NEUTRAL, alpha=0.55)
    plt.rcParams["hatch.linewidth"] = hatch_lw

    # ---- b: focused view, same bars and ribbon heights, fibroblast states and Myelin cells only, own y-scales
    sh.panel("b", 0.02, 2.96)
    sh.text(0.24, 2.96, "Fibroblast states and Myelin cells enlarged; y: % of all cells of the time point",
            fontsize=st.FS_TITLE, color=st.INK, va="top")
    fib_top = max(_seg(seg, s, sd).loc[FIB_GROUPS].share_of_cells.sum() for s in PAIRS for sd in ("source", "target"))
    my_top = max(_seg(seg, s, sd).loc["Myelin cells"].share_of_cells for s in PAIRS for sd in ("source", "target"))
    fmax = float(np.ceil(fib_top * 100 + 0.5) / 100); mmax = float(np.ceil(my_top * 1000 + 0.2) / 1000)
    axb = sh.ax(fx, 1.02, fw, 1.68)
    posb = draw_bars(axb, seg, FIB_GROUPS)
    stub_f = draw_ribbons(axb, ribs, posb, FIB_GROUPS, stubs=True)
    tk = np.arange(0, fmax + 1e-9, 0.05)
    flow_axis(axb, fmax, "% of cells", tk, [f"{int(round(v * 100))}" for v in tk])
    sh.text(fx + fw + 0.06, 1.02 + 1.68 / 2, f"fibroblast\nstates\n(0–{int(round(fmax * 100))}%)", ha="left",
            va="center", fontsize=st.FS_SUB, color=st.INK, linespacing=1.2)
    axm = sh.ax(fx, 0.42, fw, 0.44)
    posm = draw_bars(axm, seg, ["Myelin cells"])
    stub_m = draw_ribbons(axm, ribs, posm, ["Myelin cells"], stubs=True)
    flow_axis(axm, mmax, "%", [0, mmax], ["0", f"{mmax * 100:.2g}"])
    sh.text(fx + fw + 0.06, 0.42 + 0.22, f"Myelin cells\n(0–{mmax * 100:.2g}%)", ha="left", va="center",
            fontsize=st.FS_SUB, color=COL["Myelin cells"], linespacing=1.2)
    for k_, (_, r) in enumerate(tl.iterrows()):
        sh.text(xin(k_), 0.35, STAGE_LAB[r["sample"]], ha="center", va="top", fontsize=st.FS_TICK, color=st.INK)
    pd.concat([stub_f.assign(view="fibroblast states"), stub_m.assign(view="Myelin cells")]).to_csv(
        pdir / "fig1b_coupling_outside_view.tsv", sep="\t", index=False)
    pd.DataFrame({"view": ["global (a)", "fibroblast states (b)", "Myelin cells (b)"],
                  "y_axis_max_share_of_cells": [1.0, fmax, mmax],
                  "largest_stack_share_of_cells": [1.0, fib_top, my_top]}).to_csv(pdir / "fig1b_scales.tsv", sep="\t",
                                                                                   index=False)
    stem = "Figure_Zebrafish_Overview"
    sh.fig.savefig(out / f"{stem}.svg", facecolor="white")
    sh.save(out, stem, dpi=450)
    return {"fib_scale": fmax, "myelin_scale": mmax, "fib_top": fib_top, "myelin_top": my_top}


# =============================================================================================== Figure 2: biology
VMAX = 3.5  # shared colour scale of every expression dot plot (mean log-normalised expression)
SIZE_MAX = 22


def figure_biology(out: Path, pdir: Path, emb_path: Path) -> dict:
    W, H = 7.20, 7.32
    Y = 0.42  # bottom key strip under the Myelin row (e-h); the Myelin section sits above it
    sh = st.Sheet(W, H)
    expr_cmap = LinearSegmentedColormap.from_list("expr", ["#F3F4F5", "#9FB8C9", "#2C6E9B", "#123B57"])
    info = {}

    # ================= fibroblast remodelling
    sh.text(0.02, H - 0.02, "Fibroblast remodelling", fontsize=st.FS_AXLAB + 0.6, color=COL["Fibroblasts (col11a1a)"],
            va="top")
    pooled, per = data_fib_time(pdir)
    ytop = H - 0.30
    sh.panel("a", 0.02, ytop)
    x0, w, gap = 0.48, 0.52, 0.26
    for k, ct in enumerate(FIB_TIME):
        ax = sh.ax(x0 + k * (w + gap), H - 1.42, w, 0.86); st.tidy(ax)
        p = per[per.cell_type == ct]
        for si, s in enumerate(STAGES):
            q = p[p["sample"] == s]
            jit = np.linspace(-0.18, 0.18, len(q)) if len(q) > 1 else np.zeros(len(q))
            mk = np.where(q.AV.eq("Wholeheart"), "o", np.where(q.AV.eq("Atrium"), "^", "v"))
            for xx, yy, m in zip(si + jit, q.share * 100, mk):
                ax.scatter(xx, yy, s=5, marker=m, color=COL[ct], alpha=0.55, linewidths=0, zorder=2)
        pv = pooled[pooled.cell_type == ct].set_index("sample").reindex(STAGES)
        ax.plot(range(4), pv.share * 100, color=COL[ct], lw=1.0, zorder=3)
        ax.scatter(range(4), pv.share * 100, s=9, color=COL[ct], edgecolors="white", linewidths=0.4, zorder=4)
        ax.set_xticks(range(4)); ax.set_xticklabels(["C", "3", "7", "30"])
        ax.set_xlim(-0.5, 3.5); ax.set_ylim(bottom=0)
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
        ax.set_title(LAB[ct], fontsize=st.FS_TITLE, color=COL[ct], pad=2, **italic_label(ct))
        if k == 0:
            ax.set_ylabel("% of library cells")
    sh.text(x0 + 2 * w + 1.5 * gap, H - 1.68, "dpi (C, uninjured)", ha="center", va="center", fontsize=st.FS_AXLAB,
            color=st.INK)
    lg = sh.ax(0.42, ytop - 0.10, 2.6, 0.10); lg.set_axis_off()
    lg.legend(handles=[Line2D([], [], marker="o", ls="", color=st.INK, ms=2.4, alpha=0.6, label="whole-heart"),
                       Line2D([], [], marker="^", ls="", color=st.INK, ms=2.4, alpha=0.6, label="atrial"),
                       Line2D([], [], marker="v", ls="", color=st.INK, ms=2.4, alpha=0.6, label="ventricular library"),
                       Line2D([], [], marker="o", ls="-", lw=1.0, color=st.INK, ms=2.8, label="pooled")],
              ncol=4, loc="center left", frameon=False, fontsize=st.FS_SUB, handletextpad=0.3, columnspacing=0.8,
              borderaxespad=0)

    # b: UMAP, 3 dpi col11a1a cells by gate with 7 dpi col12a1a cells as reference
    sh.panel("b", 3.60, ytop)
    axb = sh.ax(3.78, H - 1.78, 1.80, 1.36)
    axb.set_xticks([]); axb.set_yticks([])
    for s in axb.spines.values():
        s.set_visible(False)
    e = pd.read_csv(emb_path, sep="\t")
    e[["side", "order", "Cell", "heart", "Cell_type", "retained", "umap1", "umap2"]].to_csv(
        pdir / "fig2b_embedding_cells.tsv.gz", sep="\t", index=False)
    src, tgt = e[e.side == "source"], e[e.side == "target"]
    col = src[src.Cell_type == "Fibroblasts (col11a1a)"]
    c12 = tgt[tgt.Cell_type == "Fibroblasts (col12a1a)"]
    rest = e.drop(index=col.index.union(c12.index))
    rj, rt = col[~col.retained], col[col.retained]
    axb.scatter(rest.umap1, rest.umap2, s=0.4, c="#E9EBEC", linewidths=0, rasterized=True)
    axb.scatter(c12.umap1, c12.umap2, s=0.8, c="#9EC3DD", linewidths=0, rasterized=True)
    axb.scatter(rj.umap1, rj.umap2, s=2.2, c="#55595C", linewidths=0, rasterized=True)
    axb.scatter(rt.umap1, rt.umap2, s=4.5, c=COL["Fibroblasts (col11a1a)"], edgecolors="white", linewidths=0.2,
                rasterized=True, zorder=5)
    axb.set_xlim(e.umap1.min() - 0.3, e.umap1.max() + 0.3); axb.set_ylim(e.umap2.min() - 0.3, e.umap2.max() + 0.3)
    ptitle(axb, "3 → 7 dpi fibroblasts and epicardium (UMAP)", pad=2)
    hs = [Line2D([], [], marker="o", ls="", ms=3.0, color=COL["Fibroblasts (col11a1a)"],
                 label=f"3 dpi col11a1a, retained ({len(rt)})"),
          Line2D([], [], marker="o", ls="", ms=2.6, color="#55595C", label=f"3 dpi col11a1a, rejected ({len(rj)})"),
          Line2D([], [], marker="o", ls="", ms=2.6, color="#9EC3DD", label=f"7 dpi col12a1a ({len(c12):,})"),
          Line2D([], [], marker="o", ls="", ms=2.6, color="#D5D8DA", label=f"other cells ({len(rest):,})")]
    axb.legend(handles=hs, loc="upper left", bbox_to_anchor=(1.02, 0.80), frameon=False, fontsize=st.FS_SUB,
               handletextpad=0.1, borderaxespad=0, ncol=1, labelspacing=0.6)
    info["umap"] = {"retained": len(rt), "rejected": len(rj), "col12a1a_7dpi": len(c12), "other": len(rest),
                    "cells": len(e)}

    # c: retained vs rejected 3 dpi col11a1a cells, grouped programmes
    up = ["col12a1a", "postnb", "fn1b", "mmp2", "dcn", "lum", "col6a1"]
    dn = ["col11a1a", "tnc", "tagln", "loxl2a", "tnfaip6", "eno1a"]
    gf = data_genes(pdir, UNITS["3dpi->7dpi"], "source", "Fibroblasts (col11a1a)", up + dn, "fig2c_col11a1a_markers")
    gi = gf.set_index("gene")
    assert (gi.loc[up].auc_rejected_over_retained < 0.5).all() and (gi.loc[dn].auc_rejected_over_retained > 0.5).all()
    info["fig2c_qmax"] = float(gf.q_bh.max())
    sh.panel("c", 0.02, H - 2.02)
    axc = sh.ax(0.98, H - 3.66, 0.56, 1.44)
    dotplot(axc, up + dn, [f"ret.\n{int(gf.retained_cells.iloc[0])}", f"rej.\n{int(gf.rejected_cells.iloc[0])}"],
            np.c_[gf.mean_lognorm_retained, gf.mean_lognorm_rejected], np.c_[gf.detection_retained, gf.detection_rejected],
            VMAX, expr_cmap, size_max=SIZE_MAX)
    axc.axhline(len(up) - 0.5, color=st.GUIDE, lw=0.6)
    axc.tick_params(axis="x", labelsize=st.FS_SUB)
    gene_groups(axc, [("matrix remodelling", 0, len(up) - 1, COL["Fibroblasts (col12a1a)"]),
                      ("other injury-assoc.", len(up), len(up) + len(dn) - 1, COL["Fibroblasts (col11a1a)"])])
    ptitle(axc, "3 dpi col11a1a", pad=3)

    # d: where retained source mass goes
    d37 = data_targets(pdir, "3dpi->7dpi", ["Fibroblasts (col11a1a)"], "fig2d_targets_3to7")
    d730 = data_targets(pdir, "7dpi->30dpi", ["Fibroblasts (col12a1a)", "Fibroblasts (nppc)"], "fig2d_targets_7to30")
    sh.panel("d", 2.60, H - 2.02)
    axd = sh.ax(4.10, H - 3.06, 3.00, 0.80)
    rows = []
    for g, src_t, lab in ((d37, "Fibroblasts (col11a1a)", "col11a1a, 3 → 7 dpi"),
                          (d730, "Fibroblasts (col12a1a)", "col12a1a, 7 → 30 dpi"),
                          (d730, "Fibroblasts (nppc)", "nppc, 7 → 30 dpi")):
        x = g[g.source_type == src_t]
        rows.append((f"{lab}\n{int(x.source_retained_cells.iloc[0])} of {int(x.source_cells.iloc[0]):,} retained",
                     dict(zip(x.target_group, x.row_share))))
    used = target_bars(axd, rows)
    for t in axd.get_yticklabels():
        t.set_fontsize(st.FS_SUB)
    axd.set_xlabel("share of retained outgoing coupling", labelpad=1)
    ptitle(axd, "Targets of retained source cells", pad=3)
    lgd = sh.ax(3.00, H - 3.72, 4.15, 0.24); lgd.set_axis_off()
    lgd.legend(handles=[Rectangle((0, 0), 1, 1, color=COL[g], label=SHORT[g]) for g in used], ncol=7, loc="upper left",
               frameon=False, fontsize=st.FS_SUB, handlelength=0.9, handleheight=0.7, handletextpad=0.3,
               columnspacing=0.6, borderaxespad=0)
    pd.DataFrame([{"row": r[0].replace("\n", " | "), **r[1]} for r in rows]).to_csv(pdir / "fig2d_bars_drawn.tsv",
                                                                                     sep="\t", index=False)

    # ================= Myelin / Schwann-like cells
    sh.fig.add_artist(Line2D([0.02 / W, 7.15 / W], [(3.00 + Y) / H, (3.00 + Y) / H], color=st.GUIDE, lw=0.6))
    sh.text(0.02, 2.95 + Y, "Myelin (Schwann-like) cells", fontsize=st.FS_AXLAB + 0.6, color=COL["Myelin cells"], va="top")
    ig = ["mbpa", "mbpb", "mpz", "plp1b", "sox10", "foxd3", "egr2b", "elavl3", "snap25a", "col1a1a", "kdrl", "mfap4"]
    idt = data_myelin_identity(pdir, ig)
    sh.panel("e", 0.02, 2.72 + Y)
    axe = sh.ax(0.50, 0.52 + Y, 0.92, 1.86)
    colsg = [("Myelin cells", s) for s in STAGES] + [("Neuronal cells", "untreated_7dpi"), ("all other cells", "untreated_7dpi")]
    mean = np.zeros((len(ig), len(colsg))); det = np.zeros_like(mean)
    for j, (grp, s) in enumerate(colsg):
        q = idt[(idt.group == grp) & (idt["sample"] == s)].set_index("gene")
        mean[:, j] = q.loc[ig, "mean_lognorm"].to_numpy(); det[:, j] = q.loc[ig, "detection"].to_numpy()
    ncell = [int(idt[(idt.group == grp) & (idt["sample"] == s)].cells.iloc[0]) for grp, s in colsg]
    dotplot(axe, ig, ["C", "3", "7", "30", "N", "O"], mean, det, VMAX, expr_cmap, size_max=SIZE_MAX)
    axe.axvline(3.5, color=st.GUIDE, lw=0.6)
    for yv in (3.5, 6.5, 8.5):
        axe.axhline(yv, color=st.GUIDE, lw=0.6)
    axe.tick_params(axis="x", labelsize=st.FS_SUB)
    axe.text(1.5, -0.13, "Myelin cells, dpi", transform=axe.get_xaxis_transform(), ha="center", va="top",
             fontsize=st.FS_SUB, color=st.INK)
    axe.text(4.5, -0.13, "7 dpi ref.", transform=axe.get_xaxis_transform(), ha="center", va="top",
             fontsize=st.FS_SUB, color=st.INK)
    gene_groups(axe, [("myelin", 0, 3, COL["Myelin cells"]), ("Schwann/NC", 4, 6, COL["Myelin cells"]),
                      ("neur.", 7, 8, st.INK), ("other", 9, 11, st.INK)])
    ptitle(axe, "Identity", pad=3)
    pd.DataFrame({"column": ["Myelin Ctrl", "Myelin 3dpi", "Myelin 7dpi", "Myelin 30dpi", "Neuronal 7dpi (N)",
                             "all other cells 7dpi (O)"], "cells": ncell}).to_csv(pdir / "fig2e_identity_columns.tsv",
                                                                                   sep="\t", index=False)
    info["identity_cells"] = ncell

    # f: abundance per library (small)
    lib = data_myelin_library(pdir)
    sh.panel("f", 1.88, 2.72 + Y)
    axf = sh.ax(2.32, 1.86 + Y, 0.74, 0.58); st.tidy(axf)
    mk = {"Wholeheart": ("o", COL["Myelin cells"]), "Atrium": ("^", COL["Myelin cells"]), "Ventricle": ("v", COL["Myelin cells"])}
    for si, s in enumerate(STAGES):
        q = lib[lib["sample"] == s]
        jit = np.linspace(-0.2, 0.2, len(q)) if len(q) > 1 else np.zeros(len(q))
        for xx, (_, r) in zip(si + jit, q.iterrows()):
            m, col_ = mk[r.AV]
            axf.scatter(xx, r.myelin_share * 100, s=7, marker=m, color=col_, linewidths=0)
    axf.set_xticks(range(4)); axf.set_xticklabels(["C", "3", "7", "30"], fontsize=st.FS_SUB); axf.set_xlim(-0.5, 3.5)
    axf.set_ylabel("% of library", fontsize=st.FS_SUB, labelpad=1); axf.set_ylim(0, 1.8); axf.set_yticks([0, 0.8, 1.6])
    axf.tick_params(axis="y", labelsize=st.FS_SUB)
    ptitle(axf, "Abundance", pad=2)
    axf.legend(handles=[Line2D([], [], marker=mk[k][0], ls="", color=mk[k][1], ms=2.4, label=l) for k, l in
                        (("Wholeheart", "whole-heart"), ("Atrium", "atrial"), ("Ventricle", "ventricular library"))],
               loc="upper left", bbox_to_anchor=(1.0, 1.05), frameon=False, fontsize=st.FS_SUB, handletextpad=0.1,
               borderaxespad=0.1, labelspacing=0.3)

    # g: myelin-gene-positive fraction, retained vs rejected, every side of every pair
    core = data_myelin_core(pdir)
    sh.panel("g", 1.88, 1.48 + Y)
    axg = sh.ax(2.32, 0.40 + Y, 1.22, 0.86); st.tidy(axg)
    comps = [(p, s) for p in PAIRS for s in ("source", "target")]
    for k, (step, side) in enumerate(comps):
        q = core[(core.unit == UNITS[step]) & (core.side == side)].set_index("retained")
        for rflag, dx, colr in ((True, -0.19, COL["Myelin cells"]), (False, 0.19, REJ)):
            if rflag in q.index:
                v = q.loc[rflag]
                axg.bar(k + dx, v.fraction_core_myelin_positive, width=0.36, color=colr)
                axg.text(k + dx, v.fraction_core_myelin_positive + 0.03, str(int(v.cells)), ha="center", va="bottom",
                         fontsize=st.FS_MIN, color=st.INK, rotation=90)
    axg.set_xticks(range(6)); axg.set_xticklabels(["src", "tgt"] * 3, fontsize=st.FS_SUB)
    axg.set_ylim(0, 1.32); axg.set_yticks([0, 0.5, 1]); axg.set_ylabel("myelin-gene$^+$ fraction", labelpad=1)
    for k in (1.5, 3.5):
        axg.axvline(k, color=st.GUIDE, lw=0.5)
    for k, lab in enumerate(["C → 3", "3 → 7", "7 → 30"]):
        axg.text(2 * k + 0.5, -0.24, lab, transform=axg.get_xaxis_transform(), ha="center", va="top",
                 fontsize=st.FS_SUB, color=st.INK)
    ptitle(axg, "Retained vs rejected", pad=2)
    axg.legend(handles=[Rectangle((0, 0), 1, 1, color=COL["Myelin cells"], label="retained"),
                        Rectangle((0, 0), 1, 1, color=REJ, label="rejected")], loc="upper left",
               bbox_to_anchor=(0.0, 1.0), ncol=2, frameon=False, fontsize=st.FS_SUB, handlelength=0.8,
               handleheight=0.6, handletextpad=0.3, columnspacing=0.6, borderaxespad=0)

    # h: 7 dpi Myelin cells, retained vs rejected, against 3 dpi (as targets) and 30 dpi (as sources)
    g1 = ["mbpa", "mbpb", "mpz", "plp1b", "pmp22b"]
    g2 = ["sox10", "foxd3", "egr2b", "s100b"]
    g3 = ["s100a10b", "anxa2a", "krt18", "serpinh1b", "calm3a", "scn4ab", "junba", "socs3b"]
    hg = g1 + g2 + g3
    h1 = data_genes(pdir, UNITS["3dpi->7dpi"], "target", "Myelin cells", hg, "fig2h_myelin_markers_3to7_target")
    h2 = data_genes(pdir, UNITS["7dpi->30dpi"], "source", "Myelin cells", hg, "fig2h_myelin_markers_7to30_source")
    qmax = np.maximum(h1.q_bh.to_numpy(), h2.q_bh.to_numpy())
    info["fig2h_qmax_of_two_comparisons"] = {g: float(f"{q:.3g}") for g, q in zip(hg, qmax)}
    sh.panel("h", 3.98, 2.72 + Y)
    axh = sh.ax(4.56, 0.40 + Y, 0.84, 2.06)
    dotplot(axh, hg, [f"ret.\n{int(h1.retained_cells.iloc[0])}", f"rej.\n{int(h1.rejected_cells.iloc[0])}",
                      f"ret.\n{int(h2.retained_cells.iloc[0])}", f"rej.\n{int(h2.rejected_cells.iloc[0])}"],
            np.c_[h1.mean_lognorm_retained, h1.mean_lognorm_rejected, h2.mean_lognorm_retained, h2.mean_lognorm_rejected],
            np.c_[h1.detection_retained, h1.detection_rejected, h2.detection_retained, h2.detection_rejected],
            VMAX, expr_cmap, size_max=SIZE_MAX)
    axh.set_yticklabels([f"{g} (n.s.)" if qq >= 0.05 else g for g, qq in zip(hg, qmax)], fontstyle="italic")
    axh.axvline(1.5, color=st.GUIDE, lw=0.6)
    for yv in (len(g1) - 0.5, len(g1) + len(g2) - 0.5):
        axh.axhline(yv, color=st.GUIDE, lw=0.6)
    axh.tick_params(axis="x", labelsize=st.FS_SUB)
    axh.text(0.5, -0.115, "vs 3 dpi", transform=axh.get_xaxis_transform(), ha="center", va="top",
             fontsize=st.FS_SUB, color=st.INK)
    axh.text(2.5, -0.115, "vs 30 dpi", transform=axh.get_xaxis_transform(), ha="center", va="top",
             fontsize=st.FS_SUB, color=st.INK)
    gene_groups(axh, [("myelin structural", 0, len(g1) - 1, COL["Myelin cells"]),
                      ("Schwann / NC", len(g1), len(g1) + len(g2) - 1, COL["Myelin cells"]),
                      ("alternative / stress-assoc.", len(g1) + len(g2), len(hg) - 1, st.INK)])
    ptitle(axh, "7 dpi Myelin cells", pad=3)

    # i: Myelin coupling: Myelin-to-Myelin vs all other target types
    fm = pd.concat([data_targets(pdir, s, ["Myelin cells"], f"fig2i_myelin_targets_{s.replace('->', '_to_')}")
                    for s in PAIRS])
    sh.panel("i", 5.62, 2.72 + Y)
    axi = sh.ax(6.30, 1.62 + Y, 0.82, 0.78)
    rows_i = []
    for s in PAIRS:
        x = fm[fm.step == s]
        m = float(x.loc[x.target_group == "Myelin cells", "row_share"].sum())
        rows_i.append((f"{PAIR_LAB[s].replace('uninjured', 'C')}\n{int(x.source_retained_cells.iloc[0])} of "
                       f"{int(x.source_cells.iloc[0])} ret.", m))
    for i, (lab, m) in enumerate(rows_i):
        axi.barh(i, m, height=0.64, color=COL["Myelin cells"], edgecolor="white", linewidth=0.5)
        axi.barh(i, 1 - m, left=m, height=0.64, color="#DADDDF", edgecolor="white", linewidth=0.5)
        big = m >= 0.12
        axi.text(m / 2 if big else m + 0.03, i, f"{m:.2f}".lstrip("0") if m >= 0.005 else "<.01",
                 ha="center" if big else "left", va="center", fontsize=st.FS_SUB, color="white" if big else st.INK)
    axi.set_yticks(range(3)); axi.set_yticklabels([r[0] for r in rows_i], fontsize=st.FS_SUB)
    axi.set_ylim(2.5, -0.5); axi.set_xlim(0, 1); axi.set_xticks([0, 0.5, 1]); axi.set_xticklabels(["0", "0.5", "1"])
    st.tidy(axi)
    axi.set_xlabel("share of retained\noutgoing coupling", labelpad=1, fontsize=st.FS_SUB)
    ptitle(axi, "Myelin → next stage", pad=3)
    lgi = sh.ax(5.70, 0.86 + Y, 1.45, 0.22); lgi.set_axis_off()
    lgi.legend(handles=[Rectangle((0, 0), 1, 1, color=COL["Myelin cells"], label="to Myelin cells"),
                        Rectangle((0, 0), 1, 1, color="#DADDDF", label="to other cell types")], ncol=1,
               loc="upper left", frameon=False, fontsize=st.FS_SUB, handlelength=0.9, handleheight=0.7,
               handletextpad=0.3, borderaxespad=0)
    pd.DataFrame([{"row": lab.replace("\n", " | "), "to_Myelin": m, "to_other_types": 1 - m} for lab, m in rows_i]) \
        .to_csv(pdir / "fig2i_bars_drawn.tsv", sep="\t", index=False)

    # expression keys: c has its own, beside it; e and h share one strip on the bottom edge of their row
    colorbar(sh, 2.06, H - 2.86, 0.62, 0.06, expr_cmap, VMAX, "mean log expr.", ticks=[0, VMAX],
             ticklabels=["0", f"≥{VMAX:g}"])
    size_key(sh, 1.98, H - 3.42, SIZE_MAX, w=0.80)
    colorbar(sh, 2.10, 0.12, 0.62, 0.06, expr_cmap, VMAX, "mean log expr. (e, h)", ticks=[0, VMAX],
             ticklabels=["0", f"≥{VMAX:g}"])
    size_key(sh, 3.00, 0.02, SIZE_MAX, w=0.80)

    stem = "Figure_Zebrafish_Biology"
    sh.fig.savefig(out / f"{stem}.svg", facecolor="white")
    sh.save(out, stem, dpi=450)
    return info


# =============================================================================================== Supplementary
HEAT_LABEL = {"Fibroblasts (col11a1a)": "Fib. col11a1a", "Fibroblasts (col12a1a)": "Fib. col12a1a",
              "Fibroblasts (nppc)": "Fib. nppc", "Fibroblasts (proliferating)": "Fib. proliferating",
              "Fibroblasts (const.)": "Fib. const.", "Fibroblasts (cxcl12a)": "Fib. cxcl12a", "Fibroblasts (cfd)": "Fib. cfd",
              "Fibroblasts (spock3)": "Fib. spock3", "Fibroblasts (mpeg1.1)": "Fib. mpeg1.1"}


def figure_supp_heatmap(out: Path, pdir: Path) -> None:
    W, H = 5.40, 5.50
    sh = st.Sheet(W, H)
    seq = LinearSegmentedColormap.from_list("rej", ["#FFFFFF", "#F2D7D3", "#D9897C", "#A8352A", "#6E1A12"])
    hm = data_heatmap(pdir)
    M = hm.pivot_table(index="cell_type", columns=["step", "side"], values="rejected_fraction", dropna=False)
    M = M.reindex(index=HEAT_ORDER, columns=pd.MultiIndex.from_tuples(HEAT_COLS))
    V = M.to_numpy(float)
    N = hm.pivot_table(index="cell_type", columns=["step", "side"], values="cells", dropna=False) \
        .reindex(index=HEAT_ORDER, columns=pd.MultiIndex.from_tuples(HEAT_COLS)).fillna(0).to_numpy(int)
    ax = sh.ax(1.45, 0.20, 3.10, 4.55)
    ax.imshow(np.ma.masked_invalid(V), cmap=seq, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    for i in range(V.shape[0]):
        for j in range(V.shape[1]):
            if np.isnan(V[i, j]):
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="white", edgecolor=st.GUIDE, lw=0.3,
                                       hatch="////"))
            else:
                ax.text(j, i, f"{V[i, j]:.2f} ({N[i, j]:,})", ha="center", va="center", fontsize=st.FS_MIN,
                        color="white" if V[i, j] > 0.55 else st.INK)
    ax.set_yticks(range(len(HEAT_ORDER)))
    ax.set_yticklabels([HEAT_LABEL.get(x, x) for x in HEAT_ORDER], fontsize=st.FS_SUB)
    ax.set_xticks(range(6)); ax.set_xticklabels(["source", "target"] * 3, fontsize=st.FS_SUB)
    ax.xaxis.tick_top(); ax.tick_params(length=1.2, pad=1)
    for k, lab in enumerate([PAIR_LAB[p] for p in PAIRS]):
        ax.text(2 * k + 0.5, -1.6, lab, ha="center", va="bottom", fontsize=st.FS_SUB, color=st.INK)
    for s in ax.spines.values():
        s.set_visible(False)
    for k in (1.5, 3.5):
        ax.axvline(k, color="white", lw=1.6)
    for k in (10.5, 12.5, 15.5, 19.5, 23.5, 28.5):
        ax.axhline(k, color="white", lw=1.0)
    sh.text(0.04, H - 0.04, "Rejected fraction per author cell type (untreated, l5best)", fontsize=st.FS_TITLE,
            color=st.INK, va="top")
    cax = sh.ax(4.78, 3.40, 0.08, 1.10)
    cax.imshow(np.linspace(1, 0, 100)[:, None], aspect="auto", cmap=seq, extent=(0, 1, 0, 1))
    cax.set_xticks([]); cax.yaxis.tick_right(); cax.set_yticks([0, 0.5, 1])
    cax.tick_params(length=1.2, labelsize=st.FS_SUB, pad=1)
    for s in cax.spines.values():
        s.set_linewidth(0.3)
    cax.set_title("rejected\nfraction", fontsize=st.FS_SUB, pad=3, color=st.INK)
    stem = "Figure_Zebrafish_S_Rejection"
    sh.fig.savefig(out / f"{stem}.svg", facecolor="white")
    sh.save(out, stem, dpi=450)


# =============================================================================================== entry
def stage_plot(a) -> None:
    st.apply()
    out = a.out; pdir = out / "panel_data"; pdir.mkdir(parents=True, exist_ok=True)
    emb_path = out / "embed" / "embed_Zebrafish_untreated_3dpi_to_7dpi.tsv.gz"
    if not emb_path.exists():
        raise SystemExit(f"missing {emb_path}: run the embed stage on TACC (job 1245881) and copy embed_*.tsv.gz")
    log = {"config": CFG}
    log["overview"] = figure_overview(out, pdir)
    log["biology"] = figure_biology(out, pdir, emb_path)
    figure_supp_heatmap(out, pdir)
    src = [
        ("Fig1", "a", "fig1_flow_segments.tsv; fig1_flow_ribbons.tsv; fig1_timeline.tsv",
         "segments: zf_bio_20261217/tables/rejection_landscape.tsv (32_, job 1245599; gates of production job 1241553); "
         "ribbons: flows_all_methods.tsv.gz method 'ConfidenceOT-UOT (retained block)' (= production flows.tsv, support "
         "active); counts: census.tsv, census_per_heart.tsv"),
        ("Fig1", "b", "fig1_flow_segments.tsv; fig1_flow_ribbons.tsv; fig1b_coupling_outside_view.tsv; fig1b_scales.tsv",
         "same as Fig1 a (same bars and ribbon end heights, restricted to fibroblast states and Myelin cells)"),
        ("Fig2", "a", "fig2a_fibroblast_share_pooled.tsv; fig2a_fibroblast_share_per_library.tsv",
         "zf_bio_20261217/tables/census.tsv, census_per_heart.tsv"),
        ("Fig2", "b", "fig2b_embedding_cells.tsv.gz", "34_ embed stage, TACC job 1245881 (production coords.npz of the "
         "3dpi->7dpi unit, job 1241553)"),
        ("Fig2", "c", "fig2c_col11a1a_markers.tsv", "zf_two_stories_20261217/tables/retained_vs_rejected_genes.tsv.gz "
         "(33_, job 1245809)"),
        ("Fig2", "d", "fig2d_targets_3to7*.tsv; fig2d_targets_7to30*.tsv; fig2d_bars_drawn.tsv",
         "zf_bio_20261217/tables/flows_all_methods.tsv.gz, retained block"),
        ("Fig2", "e", "fig2e_myelin_identity_markers.tsv; fig2e_identity_columns.tsv",
         "zf_two_stories_20261217/tables/B_marker_panel.tsv (33_)"),
        ("Fig2", "f", "fig2f_myelin_share_per_library.tsv", "zf_two_stories_20261217/tables/B_myelin_per_heart.tsv (33_)"),
        ("Fig2", "g", "fig2g_myelin_core_positive.tsv", "zf_two_stories_20261217/tables/focus_cell_programmes.tsv.gz (33_)"),
        ("Fig2", "h", "fig2h_myelin_markers_3to7_target.tsv; fig2h_myelin_markers_7to30_source.tsv",
         "retained_vs_rejected_genes.tsv.gz (33_)"),
        ("Fig2", "i", "fig2i_myelin_targets_*.tsv; fig2i_bars_drawn.tsv", "flows_all_methods.tsv.gz, retained block"),
        ("FigS", "-", "figS1_rejected_fraction_by_type.tsv", "zf_bio_20261217/tables/rejection_landscape.tsv (32_)"),
    ]
    pd.DataFrame(src, columns=["figure", "panel", "panel_data_files", "production_source"]).to_csv(
        pdir / "PANEL_SOURCES.tsv", sep="\t", index=False)
    json.dump(log, open(out / "render_log.json", "w"), indent=1, default=str)

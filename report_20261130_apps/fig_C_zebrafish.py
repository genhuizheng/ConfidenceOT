"""Figure C | Zebrafish heart regeneration: which states lack a counterpart, and where does the retained coupling place the
origins of injury fibroblasts?

    python fig_C_zebrafish.py
"""
from __future__ import annotations

import glob
import os

import numpy as np
import pandas as pd
from matplotlib.patches import Patch

from common import BEST, CFG_COL, CFG_NAME, LOGCPM, OUT, SZ, fs, gl, sch_frame, tsv, write_data, write_text

NAME = "FigureC_Zebrafish"
Z = SZ / "zebrafish"
S = Z / "ot_20261123/score"
UNT = ["Zebrafish_untreated_Ctrl_to_3dpi", "Zebrafish_untreated_3dpi_to_7dpi", "Zebrafish_untreated_7dpi_to_30dpi"]
ULAB = {"Zebrafish_untreated_Ctrl_to_3dpi": "Ctrl→3 dpi", "Zebrafish_untreated_3dpi_to_7dpi": "3→7 dpi", "Zebrafish_untreated_7dpi_to_30dpi": "7→30 dpi"}
ROWS = ["Cardiomyocytes (Ventricle)", "Cardiomyocytes (Atrium)", "Endocardium (Ventricle)", "Endocardium (Atrium)", "Epicardium (Ventricle)",
        "Epicardium (Atrium)", "Fibroblasts (const.)", "Fibroblasts (cfd)", "Fibroblasts (cxcl12a)", "Fibroblasts (col11a1a)",
        "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)", "Macrophages", "Neutrophils"]
INJ = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)"]
ICOL = dict(zip(INJ, ["#B07AA1", "#D08770", "#5B8DB8", "#C9A54B"]))
SHORT = {t: t.replace("Fibroblasts", "Fib.").replace("Cardiomyocytes", "CM").replace("Endocardium", "Endocard.").replace("Epicardium", "Epicard.")
         .replace("(Ventricle)", "(V)").replace("(Atrium)", "(A)") for t in ROWS}
# source groups for the origin panel; MOSLIN_SET = candidate origins listed in moslin's Methods as summarised (unverified)
GROUPS = [("epicardium (A, V)", ["Epicardium (Atrium)", "Epicardium (Ventricle)"], "#4E8A6B"),
          ("fib. const. / cfd / cxcl12a / prolif.", ["Fibroblasts (const.)", "Fibroblasts (cfd)", "Fibroblasts (cxcl12a)", "Fibroblasts (proliferating)"], "#A9C9B5"),
          ("endocardium (A, V)", ["Endocardium (Atrium)", "Endocardium (Ventricle)"], "#2C6E9B"),
          ("endocard. frzb / fib. spock3", ["Endocardium (frzb)", "Fibroblasts (spock3)"], "#9DBBD3"),
          ("injury fibroblasts", ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (mpeg1.1)"], "#D9C3A5"),
          ("other", None, "#D5D8DB")]
MOSLIN_SET = {"Fibroblasts (col12a1a)": ["Epicardium (Atrium)", "Epicardium (Ventricle)", "Fibroblasts (const.)", "Fibroblasts (cfd)",
                                          "Fibroblasts (cxcl12a)", "Fibroblasts (proliferating)"],
              "Fibroblasts (nppc)": ["Endocardium (Atrium)", "Endocardium (Ventricle)", "Fibroblasts (spock3)"]}
MOSLIN_PUB = {"Fibroblasts (col12a1a)": 0.77, "Fibroblasts (nppc)": 0.87}   # Lange et al. 2024, Fig. 4c (PMC11492637)


def load():
    g = tsv(S / "gates.tsv"); g = g[g.method == "M4-E"]
    c = tsv(S / "coupling.tsv"); c = c[c.method == "M4-E"]
    sl = tsv(S / "same_label.tsv"); sl = sl[sl.method == "M4-E"]
    tr = tsv(S / "tree_relatedness.tsv"); tr = tr[tr.method == "M4-E"]
    cc = pd.read_csv(Z / "prep/condition_celltype.tsv", sep="\t", header=[0, 1, 2], index_col=0)
    leaves = tsv(Z / "prep/tree_leaves_per_heart.tsv")
    fl = []
    for f in glob.glob(str(Z / "ot_20261123/rows/*/*/*/pair_metrics.csv")):
        p = f.replace(os.sep, "/").split("/")
        cfg = BEST if p[-2].startswith("ranknm") else LOGCPM
        t = pd.read_csv(f); t = t[t.method == "M4-E"]
        fl.append({"unit_id": p[-4], "config": cfg, "valid": str(t.calibration_m4e_inference_valid.iloc[0]).lower() == "true"})
    return g, c, sl, tr, cc, leaves, pd.DataFrame(fl)


def panel_a(sh, cc):
    sh.panel("a", 0.0, 3.15, 3.55, 6.00, "Design (schematic) and injury fibroblasts over time")
    ax = sh.ax(0.05, 4.62, 3.40, 1.00); ax.set_xlim(0, 3.4); ax.set_ylim(0, 1.0); fs.blank(ax); sch_frame(ax)
    xs = [0.45, 1.25, 2.05, 2.85]
    for x, lab, n in zip(xs, ["Ctrl", "3 dpi", "7 dpi", "30 dpi"], ["4 hearts", "4 hearts", "7 hearts", "3 hearts"]):
        gl.cell_cluster(ax, x, 0.62, fs.NEUTRAL, n=4, r=0.055, spread=0.10, seed=int(x * 10))
        gl.label(ax, x, 0.33, lab, size=fs.FS_ANNOT, weight="bold"); gl.label(ax, x, 0.14, n, size=fs.FS_SMALL)
    for x0, x1 in zip(xs[:-1], xs[1:]):
        gl.arrow(ax, x0 + 0.2, 0.62, x1 - 0.2, 0.62)
    gl.label(ax, 1.7, 0.90, "untreated cryoinjury: each arrow = one OT unit (Source → Target)", size=fs.FS_SMALL)
    a2 = sh.ax(0.55, 3.45, 2.85, 0.95); fs.tidy(a2)
    tps = ["Ctrl", "3dpi", "7dpi", "30dpi"]
    tot = {t: cc[(t, "Ctrl", "NULL")].sum() for t in tps}
    rows = []
    for ty in INJ:
        v = [cc.loc[ty, (t, "Ctrl", "NULL")] / tot[t] * 100 for t in tps]
        a2.plot(range(4), v, marker="o", ms=3.5, lw=1.0, color=ICOL[ty], label=ty.replace("Fibroblasts ", "").strip("()"))
        rows.append({"cell_type": ty, **{t: int(cc.loc[ty, (t, "Ctrl", "NULL")]) for t in tps}})
    rows.append({"cell_type": "ALL", **{t: int(tot[t]) for t in tps}})
    a2.set_xticks(range(4)); a2.set_xticklabels(["Ctrl", "3 dpi", "7 dpi", "30 dpi"]); a2.set_ylabel("% of all cells")
    a2.set_ylim(0, 3.2); a2.set_yticks([0, 1, 2, 3])
    a2.legend(loc="upper right", fontsize=fs.FS_SMALL, ncol=2, handlelength=1.0, columnspacing=0.6, borderaxespad=0.0, bbox_to_anchor=(1.02, 1.12))
    return pd.DataFrame(rows)


def panel_b(sh, g):
    sh.panel("b", 3.65, 3.15, 7.20, 6.00, "Rejected fraction by type (untreated)")
    ax = sh.ax(4.85, 3.30, 1.70, 2.05)
    cols = [(u, s) for u in UNT for s in ("source", "target")]
    d = g[(g.config == BEST)]
    M = np.full((len(ROWS), len(cols)), np.nan); N = np.zeros_like(M)
    for j, (u, s) in enumerate(cols):
        h = d[(d.unit_id == u) & (d.side == s)].set_index("label")
        for i, t in enumerate(ROWS):
            if t in h.index:
                M[i, j] = h.at[t, "rejected_share"]; N[i, j] = h.at[t, "cells"]
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("rej", ["#FFFFFF", fs.REJECT]); cmap.set_bad("#EEEEEE")
    im = ax.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(len(ROWS)):
        for j in range(len(cols)):
            if not np.isnan(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.2f}" if N[i, j] >= 20 else f"{M[i, j]:.2f}*", ha="center", va="center", fontsize=fs.FS_SMALL - 0.6,
                        color="white" if M[i, j] > 0.6 else fs.INK)
    ax.set_yticks(range(len(ROWS))); ax.set_yticklabels([SHORT[t] for t in ROWS], fontsize=fs.FS_SMALL)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(["S", "T"] * 3, fontsize=fs.FS_SMALL); ax.xaxis.tick_top()
    for k, u in enumerate(UNT):
        ax.text(2 * k + 0.5, -2.05, ULAB[u], ha="center", fontsize=fs.FS_SMALL)
        if k:
            ax.axvline(2 * k - 0.5, color="white", lw=1.5)
    for i, t in enumerate(ROWS):
        if t in INJ:
            ax.get_yticklabels()[i].set_color(ICOL[t])
    cax = sh.ax(6.68, 3.80, 0.08, 1.30); cb = sh.fig.colorbar(im, cax=cax); cb.set_ticks([0, 0.5, 1]); cb.outline.set_linewidth(0.5)
    cb.set_label("rejected fraction of\nthe type's cells", fontsize=fs.FS_SMALL)
    out = []
    for j, (u, s) in enumerate(cols):
        for i, t in enumerate(ROWS):
            out.append({"unit_id": u, "side": s, "cell_type": t, "cells": N[i, j], "rejected_share": M[i, j]})
    return pd.DataFrame(out)


def origin_table(c, g, cfg):
    rows = []
    for u in UNT[:2]:
        for tt in ("Fibroblasts (col12a1a)", "Fibroblasts (nppc)"):
            h = c[(c.config == cfg) & (c.unit_id == u) & (c.target_label == tt)]
            tot = h.mass.sum()
            gg = g[(g.config == cfg) & (g.unit_id == u) & (g.side == "target") & (g.label == tt)].iloc[0]
            rec = {"unit_id": u, "target_type": tt, "target_cells": int(gg.cells), "target_rejected": gg.rejected_share,
                   "retained_target_cells": int(round(gg.cells * (1 - gg.rejected_share)))}
            used = set()
            for name, members, _ in GROUPS:
                if members is None:
                    rec[name] = float(h[~h.source_label.isin(used)].mass.sum() / tot)
                else:
                    rec[name] = float(h[h.source_label.isin(members)].mass.sum() / tot); used |= set(members)
            rec["moslin_origin_set_share"] = float(h[h.source_label.isin(MOSLIN_SET[tt])].mass.sum() / tot)
            clusters = ["Epicardium (Atrium)", "Epicardium (Ventricle)"] if "col12" in tt else ["Endocardium (Atrium)", "Endocardium (Ventricle)"]
            rec["layer_clusters_only_share"] = float(h[h.source_label.isin(clusters)].mass.sum() / tot)
            rows.append(rec)
    return pd.DataFrame(rows)


def panel_c(sh, ot):
    sh.panel("c", 0.0, 0.0, 4.20, 3.05, "Where the retained coupling places the origins (untreated)")
    ax = sh.ax(0.55, 0.62, 2.20, 2.00); fs.tidy(ax)
    order = [("Fibroblasts (col12a1a)", "Zebrafish_untreated_Ctrl_to_3dpi"), ("Fibroblasts (col12a1a)", "Zebrafish_untreated_3dpi_to_7dpi"),
             ("Fibroblasts (nppc)", "Zebrafish_untreated_Ctrl_to_3dpi"), ("Fibroblasts (nppc)", "Zebrafish_untreated_3dpi_to_7dpi")]
    xs = [0, 1, 2.4, 3.4]
    for x, (tt, u) in zip(xs, order):
        r = ot[(ot.target_type == tt) & (ot.unit_id == u)].iloc[0]; bot = 0
        for name, _, col in GROUPS:
            ax.bar(x, r[name], 0.62, bottom=bot, color=col, lw=0); bot += r[name]
        ax.text(x, 1.03, f"n = {r.retained_target_cells}", ha="center", fontsize=fs.FS_SMALL)
        ax.scatter(x + 0.42, r.moslin_origin_set_share, marker="<", s=22, color=fs.INK, zorder=4)
        ax.scatter(x + 0.42, r.layer_clusters_only_share, marker="<", s=22, color="white", ec=fs.INK, lw=0.7, zorder=4)
    for x0, tt in ((0.5, "Fibroblasts (col12a1a)"), (2.9, "Fibroblasts (nppc)")):
        ax.plot([x0 - 0.75, x0 + 0.95], [MOSLIN_PUB[tt]] * 2, **fs.REF_KW)
        ax.text(x0, -0.17, tt.replace("Fibroblasts ", "").strip("()") + " (Target)", ha="center", fontsize=fs.FS_ANNOT, color=ICOL[tt], transform=ax.transData)
    ax.set_xticks(xs); ax.set_xticklabels(["Ctrl→3", "3→7"] * 2, fontsize=fs.FS_SMALL)
    ax.set_ylim(0, 1.1); ax.set_yticks([0, 0.5, 1]); ax.set_ylabel("share of incoming retained mass")
    ax.set_xlim(-0.55, 4.2)
    h = [Patch(color=col, label=name) for name, _, col in GROUPS]
    from matplotlib.lines import Line2D
    h += [Line2D([], [], **fs.REF_KW, label="moslin, published origin share"),
          Line2D([], [], marker="<", ls="", color=fs.INK, label="moslin-reported origin set (unverified)"),
          Line2D([], [], marker="<", ls="", mfc="white", mec=fs.INK, label="epi- / endocardium clusters only")]
    ax.legend(handles=h, loc="center left", bbox_to_anchor=(1.02, 0.50), fontsize=fs.FS_SMALL, handlelength=0.9, borderaxespad=0.0)


def panel_d(sh, sl, tr, fl):
    sh.panel("d", 4.30, 0.0, 7.20, 3.05, "Consistency checks")
    ax = sh.ax(4.80, 0.62, 0.95, 2.00); fs.tidy(ax)
    units = sorted(sl.unit_id.unique())
    for c, dx in ((BEST, -0.12), (LOGCPM, 0.12)):
        h = sl[sl.config == c]
        for _, r in h.iterrows():
            ok = fl[(fl.unit_id == r.unit_id) & (fl.config == c)].valid
            ok = bool(ok.iloc[0]) if len(ok) else True
            ax.scatter(0 + dx, r.same_label_mass, s=14, color=CFG_COL[c] if ok else "white", ec=CFG_COL[c], lw=0.7, zorder=3)
            ax.scatter(1 + dx, r.independent_expectation, s=14, color=fs.NEUTRAL, zorder=2)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["observed", "independent"], fontsize=fs.FS_SMALL)
    ax.set_xlim(-0.5, 1.5); ax.set_ylim(0, 0.8); ax.set_yticks([0, 0.4, 0.8]); ax.set_ylabel("retained mass between equal types\n(9 units)")
    a2 = sh.ax(6.20, 0.62, 0.92, 2.00); fs.tidy(a2)
    use = ["Zebrafish_untreated_Ctrl_to_3dpi", "Zebrafish_untreated_3dpi_to_7dpi", "Zebrafish_untreated_to_morphine_3dpi", "Zebrafish_morphine_Ctrl_to_3dpi", "Zebrafish_morphine_3dpi_to_7dpi"]
    lab = ["Ctrl→3", "3→7", "U→M 3", "M Ctrl→3", "M 3→7"]
    a2.axhline(0, color=fs.RULE, lw=0.5)
    for k, u in enumerate(use):
        for c, dx in ((BEST, -0.12), (LOGCPM, 0.12)):
            h = tr[(tr.config == c) & (tr.unit_id == u)].dropna(subset=["spearman_coupling_vs_relatedness"])
            for _, r in h.iterrows():
                a2.scatter(k + dx, r.spearman_coupling_vs_relatedness, s=12, color=ICOL[r.target_type], ec=CFG_COL[c], lw=0.6, zorder=3)
    a2.set_xticks(range(len(use))); a2.set_xticklabels(lab, rotation=90, fontsize=fs.FS_SMALL)
    a2.set_ylim(-0.3, 1.0); a2.set_yticks([0, 0.5, 1.0]); a2.set_ylabel("Spearman, coupling vs\nscar-tree relatedness")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=CFG_COL[BEST], label=CFG_NAME[BEST]),
                       Line2D([], [], marker="o", ls="", color=CFG_COL[LOGCPM], label=CFG_NAME[LOGCPM]),
                       Line2D([], [], marker="o", ls="", mfc="white", mec=fs.INK, label="calibration flag")],
              loc="lower left", bbox_to_anchor=(-0.05, 1.07), fontsize=fs.FS_SMALL, handletextpad=0.1, borderaxespad=0.0, ncol=3)
    return tr[tr.unit_id.isin(use)][["unit_id", "config", "target_type", "trees", "trees_with_type", "source_types", "spearman_coupling_vs_relatedness"]]


def main():
    fs.apply()
    g, c, sl, tr, cc, leaves, fl = load()
    sh = fs.Sheet(7.20, 6.00, NAME)
    a = panel_a(sh, cc); b = panel_b(sh, g)
    ot = origin_table(c, g, BEST); ot_l = origin_table(c, g, LOGCPM)
    panel_c(sh, ot); d = panel_d(sh, sl, tr, fl)
    sh.save(OUT)
    write_data(NAME, {"a_injury_fibroblast_counts": a, "b_rejected_by_type": b, "c_origin_best": ot, "c_origin_logcpm": ot_l,
                      "d_same_label": sl[["unit_id", "config", "same_label_mass", "independent_expectation"]], "d_tree_relatedness": d,
                      "calibration_flags": fl})
    print(ot.round(2).to_string()); print(ot_l[["unit_id", "target_type", "moslin_origin_set_share", "layer_clusters_only_share"]].round(2).to_string())
    texts(g, ot, ot_l, sl, tr, fl, b)


def texts(g, ot, ot_l, sl, tr, fl, b):
    def o(tt, u, col="moslin_origin_set_share", t=ot):
        return t[(t.target_type == f"Fibroblasts ({tt})") & (t.unit_id == f"Zebrafish_untreated_{u}")].iloc[0][col]
    bb = b.set_index(["unit_id", "side", "cell_type"])
    def r(u, s, t):
        return bb.loc[(f"Zebrafish_untreated_{u}", s, t), "rejected_share"]
    slb = sl[sl.config == BEST]
    tru = tr[(tr.config == BEST) & tr.unit_id.isin(["Zebrafish_untreated_Ctrl_to_3dpi", "Zebrafish_untreated_3dpi_to_7dpi"])].dropna(subset=["spearman_coupling_vs_relatedness"])
    nflag = int((~fl[fl.config == BEST].valid).sum())
    cap = f"""# Figure C | Zebrafish heart regeneration: injury fibroblasts lack a pre-injury counterpart, and the retained coupling of nppc fibroblasts points to the endocardium

Data: Hu et al. 2022 (GSE159032 / GSE158919), zebrafish hearts before and 3, 7 and 30 days after cryoinjury; the
authors' QC cells and cell types (moslin figshare metadata, from expression), raw counts from the GEO h5 matched by
barcode. Untreated hearts are shown (morphine and IWR-1 units in panel d only). Each OT unit pools the hearts of one
time point per side (Source = earlier, Target = later), at most 10,000 cells per side with LINNAEUS tree leaves first.
ConfidenceOT (unbalanced OT + per-cell gate, M4-E), best preprocessing `ranknm256-midrank|none|scale|cos|pca50`;
scar trees are never an OT input. Cells of different time points come from different animals, so no coupling entry is
an ancestor relation.

**a**, Top, schematic of the units. Bottom, the four injury fibroblast types as % of all cells per time point (all QC
cells of the untreated hearts; `prep/condition_celltype.tsv`): col11a1a, col12a1a and proliferating fibroblasts appear
at 3 dpi, nppc fibroblasts at 7 dpi; all fall by 30 dpi.

**b**, Rejected fraction per cell type, Source (S) and Target (T) side of each untreated unit. Denominator: that type's
cells on that side of the unit; grey = type absent; * fewer than 20 cells. The injury types are rejected as Targets when
they first appear at 3 dpi: col11a1a {r('Ctrl_to_3dpi','target','Fibroblasts (col11a1a)'):.2f}, proliferating
{r('Ctrl_to_3dpi','target','Fibroblasts (proliferating)'):.2f}, col12a1a {r('Ctrl_to_3dpi','target','Fibroblasts (col12a1a)'):.2f}. nppc fibroblasts, which
expand at 7 dpi, are rejected less as 3->7 dpi Targets ({r('3dpi_to_7dpi','target','Fibroblasts (nppc)'):.2f}). Mirror image on the Source side: types that shrink are rejected as Sources
(col11a1a {r('3dpi_to_7dpi','source','Fibroblasts (col11a1a)'):.2f} at 3->7 dpi; col12a1a {r('7dpi_to_30dpi','source','Fibroblasts (col12a1a)'):.2f} and nppc
{r('7dpi_to_30dpi','source','Fibroblasts (nppc)'):.2f} at 7->30 dpi). Cardiomyocytes are almost never rejected. Endocardium is rejected heavily as a
Source at Ctrl->3 dpi and 3->7 dpi (ventricle {r('Ctrl_to_3dpi','source','Endocardium (Ventricle)'):.2f} / {r('3dpi_to_7dpi','source','Endocardium (Ventricle)'):.2f},
atrium {r('Ctrl_to_3dpi','source','Endocardium (Atrium)'):.2f} / {r('3dpi_to_7dpi','source','Endocardium (Atrium)'):.2f}); so are 3-dpi macrophages
({r('3dpi_to_7dpi','source','Macrophages'):.2f}) and neutrophils ({r('3dpi_to_7dpi','source','Neutrophils'):.2f}) at 3->7 dpi. Stratified by sequencing depth (post hoc,
`results/app_search_20261117/posthoc_20261130/depth_stratified_contrasts.tsv`, Ctrl->3 dpi): the endocardial Source
rejection is largely a depth effect (atrium 0.93 / 0.93 / 0.70 / 0.30 from the shallowest to the deepest quartile),
col11a1a and proliferating fibroblasts are rejected as Targets in every quartile (0.83-1.00), and col12a1a Target
rejection rises with depth (0.00 / 0.36 / 0.40 / 0.92), which is unexplained. Rejection means no credible
counterpart on the other side; it is not proof of a new lineage, of cell death or of differentiation.

**c**, For the retained target cells of col12a1a and nppc fibroblasts, the share of their incoming retained mass that
comes from each group of source types (retained x retained block). Denominator: all transported mass arriving at the
retained target cells of that type; n = retained target cells (at Ctrl->3 dpi only {int(ot[(ot.target_type=='Fibroblasts (nppc)')&(ot.unit_id.str.contains('Ctrl'))].retained_target_cells.iloc[0])} nppc target cells are retained,
so that bar is not interpretable). Dashed lines: the origin shares published by moslin for these types (Lange et al.
2024, Fig. 4c: 77% of col12a1a mass from epicardial origins, 87% of nppc mass from endocardial origins; moslin fits with
lineage and growth priors, time pairs not stated in the text we could read). Triangles: our share under two origin
definitions. Filled: the candidate-origin set as moslin's Methods were summarised to us (col12a1a: epicardium plus
constitutive, cfd, cxcl12a and proliferating fibroblasts; nppc: endocardium plus spock3 fibroblasts), not verified
verbatim. Open: the epicardium / endocardium clusters only.
- nppc at 3->7 dpi: {o('nppc','3dpi_to_7dpi'):.2f} (set) / {o('nppc','3dpi_to_7dpi','layer_clusters_only_share'):.2f} (clusters); agrees with 0.87.
- col12a1a at 3->7 dpi: {o('col12a1a','3dpi_to_7dpi'):.2f} / {o('col12a1a','3dpi_to_7dpi','layer_clusters_only_share'):.2f}; at Ctrl->3 dpi:
  {o('col12a1a','Ctrl_to_3dpi'):.2f} / {o('col12a1a','Ctrl_to_3dpi','layer_clusters_only_share'):.2f}, with
  {r('Ctrl_to_3dpi','target','Fibroblasts (col12a1a)'):.0%} of col12a1a targets rejected.

  The col12a1a comparison depends on whether constitutive fibroblasts count as epicardial origin, and is unresolved.
  At 3->7 dpi much of the col12a1a mass comes from injury fibroblasts already present at 3 dpi.
- logCPM only gives nppc 3->7 dpi {o('nppc','3dpi_to_7dpi',t=ot_l):.2f} and col12a1a {o('col12a1a','Ctrl_to_3dpi',t=ot_l):.2f} (Ctrl->3, set)
  (`data/c_origin_logcpm.tsv`).

**d**, Left: share of retained mass between equal cell types against its expectation under independence, all 9 units
(untreated, morphine, IWR-1), both configurations (open: calibration flag; {nflag} of 9 flagged with best preprocessing):
{slb.same_label_mass.min():.2f}-{slb.same_label_mass.max():.2f} vs {slb.independent_expectation.min():.2f}-{slb.independent_expectation.max():.2f}. Right: per injury fibroblast type
(fill colour as in a; edge colour = configuration), Spearman correlation over source types between P(source type | that target type) and the scar-tree relatedness
of the two types within the hearts of the target condition (share of tree clades holding the target type that also hold
the source type, averaged over trees). Untreated units: {tru.spearman_coupling_vs_relatedness.min():.2f}-{tru.spearman_coupling_vs_relatedness.max():.2f}. Trees are within one heart,
so this is consistency with lineage structure, not lineage validation; IWR-1 hearts have no trees.
"""
    src = f"""# Figure C sources

| Panel | File (repo-relative) | Rows / metric |
|---|---|---|
| a | `results/app_search_20261117/tacc_ot_20261123/sz_20261130/zebrafish/prep/condition_celltype.tsv` | cells per type, untreated (morphine Ctrl, inhib NULL) columns |
| b | `.../zebrafish/ot_20261123/score/gates.tsv` | `rejected_share`, `cells`, M4-E, best, untreated units |
| c | `.../score/coupling.tsv` | `mass` of the retained x retained block, M4-E; shares of incoming mass per target type |
| c | `.../score/gates.tsv` | target `cells`, `rejected_share` -> retained target cells |
| c reference | Lange et al. 2024 (moslin), PMC11492637, Fig. 4c | 77% / 87% (verified 2026-11-30); origin sets from a summary of the Methods (not verified verbatim) |
| d | `.../score/same_label.tsv`, `.../score/tree_relatedness.tsv` | `same_label_mass`, `independent_expectation`; `spearman_coupling_vs_relatedness` |
| flags | `.../zebrafish/ot_20261123/rows/<unit>/<key>/<config>/pair_metrics.csv` | `calibration_m4e_inference_valid` |

OT: TACC job 1176238; scoring job 1176276 (`lineage_validation/app_search_20261117/09_score_apps.py`, definitions fixed
2026-11-27). Plotted values: `out/{NAME}/data/*.tsv`.
"""
    notes = {
        "a": {"title": "Design and injury fibroblasts", "compared": "Untreated hearts before and 3, 7, 30 days after cryoinjury.",
              "observe": "col11a1a / col12a1a / proliferating fibroblasts appear at 3 dpi, nppc at 7 dpi; all fall by 30 dpi.", "meaning": "A time series with emerging states."},
        "b": {"title": "Emerging states are rejected", "compared": "Rejected fraction per type and side.",
              "observe": "Injury fibroblasts are rejected as targets when they appear and as sources when they shrink; endocardium is rejected as a source after injury.",
              "meaning": "Rejection flags states without a counterpart on the other side (not proof of a new lineage)."},
        "c": {"title": "Origins: nppc agrees, col12a1a unresolved", "compared": "Incoming retained mass of col12a1a / nppc targets by source group vs moslin.",
              "observe": "nppc mass comes from the endocardium (0.8, as published 0.87); col12a1a depends on the origin definition.",
              "meaning": "Consistent with the published endocardial origin of nppc; col12a1a needs moslin's exact origin set."},
        "d": {"title": "Consistency checks", "compared": "Same-type mass vs independence; coupling vs scar-tree relatedness.",
              "observe": "Same-type mass 0.6-0.7 vs 0.1; positive correlation with tree relatedness in most cases.",
              "meaning": "The coupling respects identity and agrees in direction with lineage structure."},
    }
    write_text(NAME, cap, src, notes)


if __name__ == "__main__":
    main()

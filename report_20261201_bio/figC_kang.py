"""Figure C | Kang PBMC, IFN-beta 6 h, 8 donors: cell-type-specific interferon response, which stimulated / control cells lack a
counterpart, and how little that changes the correspondence itself.

    python figC_kang.py      (data: results/app_bio_20261201/analysis/figC_kang, from 14_kang_story.py + 16_local_gsea.py)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import AN, MCOL, METHODS, MSHORT, OUT, fs, gl, method_legend, nes_heatmap, sch_frame, tsv, write_data

NAME = "FigureC_Kang_IFNb"
D = AN / "figC_kang"
TYPES = ["CD4 T cells", "CD8 T cells", "NK cells", "B cells", "CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"]
SHORT = {"CD4 T cells": "CD4 T", "CD8 T cells": "CD8 T", "NK cells": "NK", "B cells": "B", "CD14+ Monocytes": "CD14+ mono",
         "FCGR3A+ Monocytes": "FCGR3A+ mono", "Dendritic cells": "DC"}
TCOL = dict(zip(TYPES, ["#5B8DB8", "#7A9E9F", "#6C6FA8", "#7FB07F", "#D08770", "#C9A54B", "#B07AA1"]))
ISG = ["ISG15", "IFI6", "IFIT1", "IFIT3", "MX1", "OAS1", "LY6E", "CXCL10", "CCL8", "CCL2"]


def panel_a(sh, des):
    sh.panel("a", 0.00, 7.15, 2.35, 9.50, "Design (schematic)")
    ax = sh.ax(0.05, 7.20, 2.25, 1.95); ax.set_xlim(0, 2.25); ax.set_ylim(0, 1.95); fs.blank(ax); sch_frame(ax)
    gl.label(ax, 1.12, 1.80, "PBMC of 8 lupus donors, IFN-β 6 h", size=fs.FS_ANNOT)
    gl.cell_cluster(ax, 0.42, 1.25, fs.SRC, n=6, r=0.06, spread=0.14, seed=3)
    gl.cell_cluster(ax, 1.70, 1.25, fs.TGT, n=6, r=0.06, spread=0.14, seed=4)
    gl.arrow(ax, 0.72, 1.25, 1.40, 1.25); gl.label(ax, 1.06, 1.36, "IFN-β", size=fs.FS_ANNOT)
    gl.label(ax, 0.42, 0.90, "control", color=fs.SRC, size=fs.FS_ANNOT); gl.label(ax, 1.70, 0.90, "stimulated", color=fs.TGT, size=fs.FS_ANNOT)
    n = des.groupby("side").cells.sum()
    gl.label(ax, 0.42, 0.70, f"{int(n['source']):,} cells", size=fs.FS_SMALL); gl.label(ax, 1.70, 0.70, f"{int(n['target']):,} cells", size=fs.FS_SMALL)
    gl.label(ax, 1.12, 0.30, "one OT unit per donor (same donor both sides)\npseudobulk DE paired by donor", size=fs.FS_SMALL)


def panel_b(sh, resp):
    sh.panel("b", 2.40, 7.15, 4.75, 9.50, "Interferon-α response score per donor")
    ax = sh.ax(2.90, 7.85, 1.75, 1.30); fs.tidy(ax)
    out = []
    for k, t in enumerate(TYPES):
        r = resp[resp.cell_type == t].pivot_table(index="donor", columns="side", values="isg_mean")
        for _, row in r.iterrows():
            ax.plot([k - 0.18, k + 0.18], [row.source, row.target], color=TCOL[t], lw=0.5, alpha=0.8)
        ax.scatter(np.full(len(r), k - 0.18), r.source, s=4, color=fs.SRC, lw=0, zorder=3)
        ax.scatter(np.full(len(r), k + 0.18), r.target, s=4, color=fs.TGT, lw=0, zorder=3)
        out.append(r.reset_index().assign(cell_type=t))
    ax.set_xticks(range(len(TYPES))); ax.set_xticklabels([SHORT[t] for t in TYPES], rotation=45, ha="right")
    ax.set_ylabel("mean log1p CP10k, hallmark IFN-α")
    ax.text(0.02, 0.98, "control", color=fs.SRC, transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL)
    ax.text(0.02, 0.88, "stimulated", color=fs.TGT, transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL)
    return pd.concat(out)


def panel_c(sh, resp):
    sh.panel("c", 4.80, 7.15, 7.20, 9.50, "Single ISGs, donor median (control | stimulated)")
    ax = sh.ax(5.50, 7.85, 1.40, 1.30)
    cols = [(t, s) for t in TYPES for s in ("source", "target")]
    M = np.array([[resp[(resp.cell_type == t) & (resp.side == s)][g].median() for (t, s) in cols] for g in ISG])
    im = ax.imshow(M, cmap="Reds", vmin=0, vmax=np.nanmax(M), aspect="auto")
    ax.set_yticks(range(len(ISG))); ax.set_yticklabels(ISG, style="italic", fontsize=5.3)
    ax.set_xticks([2 * k + 0.5 for k in range(len(TYPES))]); ax.set_xticklabels([SHORT[t] for t in TYPES], rotation=45, ha="right", fontsize=5.3)
    for k in range(1, len(TYPES)):
        ax.axvline(2 * k - 0.5, color="white", lw=0.8)
    cax = sh.ax(6.97, 8.10, 0.05, 0.70); cb = sh.fig.colorbar(im, cax=cax); cb.outline.set_linewidth(0.4); cb.ax.tick_params(labelsize=5.0)
    return pd.DataFrame(M, index=ISG, columns=[f"{t}|{s}" for t, s in cols]).reset_index()


def panel_d(sh, het):
    sh.panel("d", 0.00, 4.65, 3.55, 7.05, "Stimulated cells without a control counterpart are ISG-high in lymphocytes")
    ax = sh.ax(0.55, 5.00, 2.85, 1.55); fs.tidy(ax)
    h = het[het.side == "target"]; out = []
    for k, t in enumerate(TYPES):
        r = h[h.cell_type == t]
        for j, (col, mk, lab) in enumerate((("isg_auroc_orig", "o", "original"), ("isg_auroc_thin", "s", "depth-thinned"),
                                            ("isg_auroc_depth_quartile_median", "^", "within depth quartiles"),
                                            ("isg_auroc_ribo_tertile_median", "D", "within ribosomal tertiles"))):
            ax.scatter(np.full(len(r), k + (j - 1.5) * 0.17), r[col], s=6, marker=mk, color=TCOL[t], lw=0, zorder=3)
        ax.text(k, 1.04, f"{int(r.rejected.sum())}", ha="center", fontsize=4.9)
        out.append(r)
    ax.axhline(0.5, **fs.REF_KW); ax.set_ylim(0, 1.08); ax.set_yticks([0, 0.5, 1])
    ax.set_xticks(range(len(TYPES))); ax.set_xticklabels([SHORT[t].replace(" mono", "\nmono") for t in TYPES])
    ax.set_ylabel("AUROC, ISG score\nrejected vs retained")
    ax.text(-0.6, 1.04, "rejected:", ha="right", fontsize=4.9)
    for j, (mk, lab) in enumerate((("o", "original"), ("s", "depth-thinned"), ("^", "within depth quartiles"), ("D", "within ribosomal tertiles"))):
        ax.scatter([0.02 + (j % 2) * 0.32], [0.13 - (j // 2) * 0.08], s=6, marker=mk, color=fs.INK, transform=ax.transAxes, clip_on=False)
        ax.text(0.035 + (j % 2) * 0.32, 0.13 - (j // 2) * 0.08, lab, transform=ax.transAxes, va="center", fontsize=fs.FS_SMALL)
    return pd.concat(out)


def panel_e(sh, gs):
    sh.panel("e", 3.60, 2.45, 7.20, 7.05, "Donor-paired pseudobulk GSEA, rejected vs retained (all 50 sets)")
    gs = gs.copy(); gs["col"] = gs.side.map({"source": "ctrl", "target": "stim"}) + " " + gs.cell_type.map(SHORT) + " (" + gs.donors.astype(str) + ")"
    order = [c for s in ("target", "source") for t in ("CD4 T cells", "CD14+ Monocytes", "FCGR3A+ Monocytes")
             for c in gs[(gs.side == s) & (gs.cell_type == t)].col.unique()]
    M = gs.pivot_table(index="Term", columns="col", values="NES").reindex(columns=order)
    F = gs.pivot_table(index="Term", columns="col", values="fdr").reindex(columns=order)
    rows = M.iloc[:, 0].sort_values(ascending=False).index
    ax = sh.ax(5.40, 3.05, 1.30, 3.60); cax = sh.ax(6.85, 5.90, 0.06, 0.75)
    nes_heatmap(sh, ax, M.loc[rows], F.loc[rows], cax=cax)
    for lab in ax.get_yticklabels():
        if "interferon" in lab.get_text():
            lab.set_color(fs.REJECT)
    return M.reset_index().melt(id_vars="Term", var_name="contrast", value_name="NES").merge(F.reset_index().melt(id_vars="Term", var_name="contrast", value_name="fdr"))


def panel_f(sh, het):
    sh.panel("f", 0.00, 2.45, 3.55, 4.55, "Confounders: depth and ribosomal-protein fraction of rejected cells")
    out = []
    for k, (col, lab) in enumerate((("depth_auroc", "depth AUROC"), ("ribo_auroc", "ribosomal AUROC"))):
        ax = sh.ax(0.55 + k * 1.65, 3.05, 1.25, 1.05); fs.tidy(ax)
        for j, (side, mk, c) in enumerate((("source", "o", fs.SRC), ("target", "s", fs.TGT))):
            for i, t in enumerate(TYPES):
                r = het[(het.side == side) & (het.cell_type == t)]
                ax.scatter(np.full(len(r), i + (j - 0.5) * 0.3), r[col], s=5, marker=mk, color=c, lw=0)
        ax.axhline(0.5, **fs.REF_KW); ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1]); ax.set_ylabel(lab)
        ax.set_xticks(range(len(TYPES))); ax.set_xticklabels([SHORT[t] for t in TYPES], rotation=45, ha="right")
        if k == 0:
            ax.text(0.02, 0.98, "control", color=fs.SRC, transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL)
            ax.text(0.02, 0.88, "stimulated", color=fs.TGT, transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL)
    return het[["donor", "side", "cell_type", "rejected", "depth_auroc", "ribo_auroc", "rejected_ribo_fraction", "retained_ribo_fraction"]]


def panel_g(sh, tr):
    sh.panel("g", 0.00, 0.00, 7.20, 2.35, "The four methods per donor: correspondence barely changes")
    tr = tr[tr.method.isin(METHODS)]
    specs = [("same_type_share", "same-type share of\ntransported mass"), ("total_mass", "transported mass"),
             ("cd4_isghigh_retained", "ISG-high stim. CD4 T\nretained"), ("cd4_isghigh_from_cd4", "their incoming mass\nfrom control CD4 T"),
             ("isg_shift_CD4", "ISG shift of matched\ncontrol CD4 T")]
    for k, (col, lab) in enumerate(specs):
        ax = sh.ax(0.45 + k * 1.30, 0.40, 0.95, 1.45); fs.tidy(ax)
        for j, m in enumerate(METHODS):
            v = tr[tr.method == m][col]
            ax.scatter(np.full(len(v), j) + np.linspace(-0.12, 0.12, len(v)), v, s=5, color=MCOL[m], lw=0)
            ax.plot([j - 0.25, j + 0.25], [v.median()] * 2, color=fs.INK, lw=0.8)
        ax.set_xticks(range(4)); ax.set_xticklabels([MSHORT[m] for m in METHODS], rotation=45, ha="right")
        ax.set_title(lab, fontsize=fs.FS_SMALL); ax.set_ylim(0, 1.05) if col != "isg_shift_CD4" else None
    return tr


def main():
    fs.apply()
    des, resp, het, tr = (tsv(D / f"{k}.tsv", dtype={"donor": str}) for k in ("design", "response", "heterogeneity", "transport"))
    gs = tsv(D / "pseudobulk_gsea_hallmark.tsv")
    sh = fs.Sheet(7.20, 9.55, NAME)
    panel_a(sh, des); b = panel_b(sh, resp); c = panel_c(sh, resp); d = panel_d(sh, het); e = panel_e(sh, gs); f = panel_f(sh, het); g = panel_g(sh, tr)
    sh.save(OUT)
    write_data(NAME, {"a_design": des, "b_isg_score_per_donor": b, "c_isg_genes_donor_median": c, "d_isg_auroc_target": d,
                      "e_pseudobulk_gsea": e, "f_confounders": f, "g_four_methods_per_donor": g})


if __name__ == "__main__":
    main()

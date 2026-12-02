"""Figure D | LARRY in vitro haematopoiesis (Weinreb et al. 2020): how much later neutrophil vs monocyte fate is written in the
day-2 transcriptome, and how an RNA correspondence relates to clonal ancestry (barcodes never used in fitting).

    python figD_larry.py      (data: results/app_bio_20261201/analysis/figD_larry, from 15_larry_story.py + 16_local_gsea.py)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import AN, MCOL, METHODS, MSHORT, OUT, fs, gl, method_legend, nes_heatmap, sch_frame, tsv, write_data

NAME = "FigureD_LARRY_fate"
D = AN / "figD_larry"
UNITS = ["LARRY_LSK_d2_to_d4", "LARRY_LSK_d2_to_d6", "LARRY_LK_d2_to_d4", "LARRY_LK_d2_to_d6"]
USHORT = {u: u.replace("LARRY_", "").replace("_d2_to_", " d2→") for u in UNITS}
NEU = ["Elane", "Mpo", "Ctsg", "Prtn3", "Gfi1", "Cebpe", "Ms4a3"]
MONO = ["Irf8", "Ccr2", "Csf1r", "Mef2c", "Ly86", "Ctss", "Klf4"]


def panel_a(sh, des):
    sh.panel("a", 0.00, 6.65, 2.75, 9.00, "Design (schematic)")
    ax = sh.ax(0.05, 6.70, 2.65, 1.95); ax.set_xlim(0, 2.65); ax.set_ylim(0, 1.95); fs.blank(ax); sch_frame(ax)
    gl.label(ax, 1.32, 1.80, "barcoded mouse HSPC (LSK / LK), culture", size=fs.FS_ANNOT)
    gl.cell_cluster(ax, 0.45, 1.25, fs.SRC, n=5, r=0.06, spread=0.12, seed=1)
    gl.cell_cluster(ax, 2.05, 1.40, "#B07AA1", n=3, r=0.05, spread=0.08, seed=2)
    gl.cell_cluster(ax, 2.05, 1.05, "#D08770", n=3, r=0.05, spread=0.08, seed=3)
    gl.arrow(ax, 0.75, 1.25, 1.75, 1.25); gl.label(ax, 1.25, 1.36, "day 2 -> day 4 / 6", size=fs.FS_SMALL)
    gl.label(ax, 0.45, 0.90, "day-2 cell", color=fs.SRC, size=fs.FS_ANNOT)
    gl.label(ax, 2.35, 1.40, "Neu", color="#B07AA1", size=fs.FS_SMALL, ha="left"); gl.label(ax, 2.35, 1.05, "Mono", color="#D08770", size=fs.FS_SMALL, ha="left")
    tot = des.set_index("unit")
    gl.label(ax, 1.32, 0.55, "truth: fate share of the day-2 cell's barcode sisters\n(clones with >= 2 Neu + Mono sisters)", size=fs.FS_SMALL)
    gl.label(ax, 1.32, 0.20, "eligible day-2 cells: " + ", ".join(f"{int(tot.loc[u, 'eligible_day2_cells'])}" for u in UNITS) + " (units as in d)", size=fs.FS_SMALL)


def panel_b(sh, mk):
    sh.panel("b", 2.80, 6.65, 4.95, 9.00, "Early fate genes, Neu- vs Mono-fated")
    ax = sh.ax(3.45, 6.95, 1.20, 1.70)
    genes = NEU + MONO
    M = mk.pivot_table(index="gene", columns="unit", values="z").reindex(index=genes, columns=UNITS)
    im = ax.imshow(M.to_numpy(float), cmap="RdBu_r", vmin=-8, vmax=8, aspect="auto")
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, style="italic", fontsize=5.3)
    ax.set_xticks(range(len(UNITS))); ax.set_xticklabels([USHORT[u] for u in UNITS], rotation=90, fontsize=5.3)
    ax.axhline(len(NEU) - 0.5, color=fs.INK, lw=0.6)
    cax = sh.ax(4.70, 7.45, 0.05, 0.70); cb = sh.fig.colorbar(im, cax=cax); cb.set_ticks([-8, 0, 8]); cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=5.0); cb.set_label("Wilcoxon z (Neu > Mono)", fontsize=5.2)
    return M.reset_index()


def panel_c(sh, gs):
    sh.panel("c", 5.00, 4.10, 7.20, 9.00, "Hallmark GSEA of the fate programme (all 50)")
    M = gs.pivot_table(index="Term", columns="unit", values="NES").reindex(columns=UNITS)
    F = gs.pivot_table(index="Term", columns="unit", values="fdr").reindex(columns=UNITS)
    rows = M.mean(1).sort_values(ascending=False).index
    ax = sh.ax(6.25, 4.75, 0.55, 3.90); cax = sh.ax(6.90, 8.00, 0.05, 0.60)
    nes_heatmap(sh, ax, M.loc[rows], F.loc[rows], cax=cax, title_cols=[USHORT[u] for u in UNITS])
    cax.set_ylabel("NES, Neu- vs Mono-fated", fontsize=5.0)
    return M.reset_index().melt(id_vars="Term", var_name="unit", value_name="NES").merge(F.reset_index().melt(id_vars="Term", var_name="unit", value_name="fdr"))


def grouped(ax, df, col, ylim, ylab):
    for k, u in enumerate(UNITS):
        for j, m in enumerate(METHODS):
            r = df[(df.unit == u) & (df.method == m)]
            if r.empty or not np.isfinite(r[col].iloc[0]):
                continue
            ax.bar(k + (j - 1.5) * 0.2, r[col].iloc[0], 0.18, color=MCOL[m])
    ax.set_xticks(range(len(UNITS))); ax.set_xticklabels([USHORT[u] for u in UNITS], rotation=30, ha="right")
    ax.set_ylim(*ylim); ax.set_ylabel(ylab)


def panel_d(sh, fate):
    sh.panel("d", 0.00, 4.10, 4.95, 6.55, "Fate prediction from the coupling, and how many cells it covers")
    a1 = sh.ax(0.55, 4.55, 1.75, 1.55); fs.tidy(a1)
    grouped(a1, fate, "auroc_neu_vs_mono", (0.4, 1.0), "AUROC, Neu- vs Mono-fated\n(covered cells)")
    a1.axhline(0.5, **fs.REF_KW)
    a2 = sh.ax(2.95, 4.55, 1.75, 1.55); fs.tidy(a2)
    grouped(a2, fate, "coverage", (0, 1.05), "eligible day-2 cells covered")
    method_legend(a2, 1.02, 0.95, dy=0.12)
    return fate


def panel_e(sh, fate):
    sh.panel("e", 0.00, 1.95, 2.40, 4.00, "Clone level")
    ax = sh.ax(0.55, 2.40, 1.70, 1.25); fs.tidy(ax)
    grouped(ax, fate, "spearman_clone", (-0.5, 1.0), "Spearman, clone mean\npredicted vs observed")
    ax.axhline(0, **fs.REF_KW)
    return fate[["unit", "method", "clones_scored", "spearman_clone"]]


def panel_f(sh, rel):
    sh.panel("f", 2.45, 1.95, 4.95, 4.00, "Exact relatives: mass on own sisters / chance")
    ax = sh.ax(3.05, 2.40, 1.75, 1.25); fs.tidy(ax)
    for k, u in enumerate(UNITS):
        for j, m in enumerate(METHODS):
            r = rel[(rel.unit == u) & (rel.method == m)]
            if r.empty:
                continue
            ax.scatter(k + (j - 1.5) * 0.2, max(r.enrichment_median.iloc[0], 1e-3), s=10, color=MCOL[m], lw=0, zorder=3)
            ax.scatter(k + (j - 1.5) * 0.2, max(r.enrichment_mean.iloc[0], 1e-3), s=10, marker="_", color=MCOL[m], lw=1.0, zorder=3)
    ax.set_yscale("log"); ax.axhline(1, **fs.REF_KW); ax.set_ylim(1e-3, 30)
    ax.set_xticks(range(len(UNITS))); ax.set_xticklabels([USHORT[u] for u in UNITS], rotation=30, ha="right")
    ax.set_ylabel("sister enrichment"); ax.text(0.02, 0.98, "● median   – mean", transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL)
    return rel


def panel_g(sh, gate):
    sh.panel("g", 5.00, 1.95, 7.20, 4.00, "Does the gate select a fate?")
    ax = sh.ax(5.55, 2.40, 1.50, 1.25); fs.tidy(ax)
    for k, u in enumerate(UNITS):
        for j, m in enumerate(("ConfidenceOT-BOT", "ConfidenceOT-UOT")):
            r = gate[(gate.unit == u) & (gate.method == m)]
            x = k + (j - 0.5) * 0.3
            ax.plot([x, x], [r.rejected_share_neu_majority.iloc[0], r.rejected_share_mono_majority.iloc[0]], color=MCOL[m], lw=0.8)
            ax.scatter(x, r.rejected_share_neu_majority.iloc[0], s=10, color="#B07AA1", lw=0, zorder=3)
            ax.scatter(x, r.rejected_share_mono_majority.iloc[0], s=10, color="#D08770", lw=0, zorder=3)
    ax.set_xticks(range(len(UNITS))); ax.set_xticklabels([USHORT[u] for u in UNITS], rotation=30, ha="right")
    ax.set_ylim(0, 1.05); ax.set_ylabel("rejected share")
    ax.text(0.02, 0.98, "Neu-fated", color="#B07AA1", transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL)
    ax.text(0.02, 0.88, "Mono-fated", color="#D08770", transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL)
    return gate


def panel_h(sh, fate, rel):
    sh.panel("h", 0.00, 0.00, 7.20, 1.85, "Summary (LK d2→d4, the unit with the most eligible cells)")
    ax = sh.ax(0.10, 0.10, 7.00, 1.40); ax.set_xlim(0, 7); ax.set_ylim(0, 1.4); fs.blank(ax)
    f = fate[fate.unit == "LARRY_LK_d2_to_d4"].set_index("method"); r = rel[rel.unit == "LARRY_LK_d2_to_d4"].set_index("method")
    heads = ["method", "eligible cells covered", "fate AUROC", "clone Spearman", "sister enrichment (median)"]
    xs = [0.3, 1.7, 3.2, 4.4, 5.7]
    for x, h in zip(xs, heads):
        ax.text(x, 1.25, h, fontsize=fs.FS_ANNOT, va="center")
    for i, m in enumerate(METHODS):
        y = 0.95 - i * 0.25
        ax.text(xs[0], y, MSHORT[m], color=MCOL[m] if m != "BOT" else fs.INK, fontsize=fs.FS_ANNOT, va="center")
        ax.text(xs[1], y, f"{int(f.loc[m, 'covered'])} / {int(f.loc[m, 'eligible_day2_cells_in_fit'])} ({f.loc[m, 'coverage']:.0%})", fontsize=fs.FS_ANNOT, va="center")
        ax.text(xs[2], y, f"{f.loc[m, 'auroc_neu_vs_mono']:.2f}", fontsize=fs.FS_ANNOT, va="center")
        ax.text(xs[3], y, f"{f.loc[m, 'spearman_clone']:.2f} ({int(f.loc[m, 'clones_scored'])} clones)", fontsize=fs.FS_ANNOT, va="center")
        ax.text(xs[4], y, f"{r.loc[m, 'enrichment_median']:.2f}", fontsize=fs.FS_ANNOT, va="center")
    return f.reset_index()


def main():
    fs.apply()
    des, fate, rel, gate, mk = (tsv(D / f"{k}.tsv") for k in ("design", "fate", "relatives", "gate", "markers"))
    gs = tsv(D / "gsea_truth_hallmark.tsv")
    sh = fs.Sheet(7.20, 9.05, NAME)
    panel_a(sh, des); b = panel_b(sh, mk); c = panel_c(sh, gs); d = panel_d(sh, fate); e = panel_e(sh, fate); f = panel_f(sh, rel)
    g = panel_g(sh, gate); h = panel_h(sh, fate, rel)
    sh.save(OUT)
    write_data(NAME, {"a_design": des, "b_fate_genes_z": b, "c_gsea_fate_programme": c, "d_fate_auroc_coverage": d, "e_clone_spearman": e,
                      "f_sister_enrichment": f, "g_gate_vs_fate": g, "h_summary_LK_d4": h})


if __name__ == "__main__":
    main()

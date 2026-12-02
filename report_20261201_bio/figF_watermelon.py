"""Figure F | Watermelon PC9 + osimertinib (Oren et al. 2021): day-14 cycling persisters (mCherry-low, many divisions) lack a
day-7 transcriptional counterpart; the division-history label (FACS, never used in fitting) validates which cells are rejected.

    python figF_watermelon.py   (data: results/cancer_pilots_20261201/analysis)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import MCOL, METHODS, MSHORT, OUT, REPO, fs, gl, method_legend, nes_heatmap, sch_frame, tsv, write_data

NAME = "FigureF_Watermelon_PC9_persisters"
P = REPO / "results/cancer_pilots_20261201/analysis"
PAIRS = ["wm_d0_d3", "wm_d3_d7", "wm_d7_d14"]
GCOL = {"14_high": "#5B8DB8", "14_med": "#9DBBD6", "14_low": fs.REJECT}


def panel_a(sh):
    sh.panel("a", 0.00, 4.55, 2.45, 6.90, "Design (schematic)")
    ax = sh.ax(0.05, 4.60, 2.35, 1.95); ax.set_xlim(0, 2.35); ax.set_ylim(0, 1.95); fs.blank(ax); sch_frame(ax)
    gl.label(ax, 1.17, 1.82, "PC9 (EGFR-mutant LUAD), osimertinib 300 nM", size=fs.FS_ANNOT)
    for x, lab in zip((0.25, 0.85, 1.45, 2.05), ("day 0", "day 3", "day 7", "day 14")):
        gl.cell_cluster(ax, x, 1.35, fs.SRC if lab == "day 0" else fs.TGT, n=4, r=0.045, spread=0.09, seed=int(x * 10))
        gl.label(ax, x, 1.12, lab, size=fs.FS_SMALL)
    for a, b in ((0.40, 0.70), (1.00, 1.30), (1.60, 1.90)):
        gl.arrow(ax, a, 1.35, b, 1.35)
    gl.label(ax, 1.17, 0.78, "2 treated replicates; day 14 FACS-sorted by H2B-mCherry:\nhigh = few divisions (non-cycling persisters),\nlow = many divisions (cycling persisters)", size=fs.FS_SMALL)
    gl.label(ax, 1.17, 0.22, "expressed lineage barcodes; OT fitted on RNA only", size=fs.FS_SMALL)


def panel_b(sh, summ):
    sh.panel("b", 2.50, 4.55, 4.85, 6.90, "Cells retained per transition (each replicate)")
    ax = sh.ax(3.05, 4.95, 1.65, 1.50); fs.tidy(ax); out = []
    for k, pr in enumerate(PAIRS):
        for rep, mk in (("rep1", "o"), ("rep2", "s")):
            for j, m in enumerate(("ConfidenceOT-BOT", "ConfidenceOT-UOT")):
                r = summ[(summ.job == f"{pr}_{rep}") & (summ.method == m)]
                if r.empty:
                    continue
                ax.scatter(k + (j - 0.5) * 0.22, r.target_retained.iloc[0], s=12, marker=mk, color=MCOL[m], lw=0, zorder=3)
                ax.scatter(k + (j - 0.5) * 0.22 + 0.06, r.source_retained.iloc[0], s=12, marker=mk, facecolor="white", edgecolor=MCOL[m], lw=0.6, zorder=3)
                out.append(r)
    ax.set_xticks(range(3)); ax.set_xticklabels(["d0 > d3", "d3 > d7", "d7 > d14"]); ax.set_ylim(-0.02, 1.05); ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("share retained"); ax.text(0.40, 0.62, "filled: target, open: source\n● rep1  ■ rep2", transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL)
    return pd.concat(out)


def panel_c(sh, gate):
    sh.panel("c", 4.90, 4.55, 7.20, 6.90, "Day-14 cells retained by division history")
    ax = sh.ax(5.40, 4.95, 1.30, 1.50); fs.tidy(ax)
    for i, g in enumerate(("14_high", "14_med", "14_low")):
        for j, m in enumerate(METHODS):
            v = gate[(gate.gate == g) & (gate.method == m)]
            ax.scatter(np.full(len(v), i + (j - 1.5) * 0.17), v.retained, s=9, color=MCOL[m], lw=0, zorder=3)
    ax.set_xticks(range(3)); ax.set_xticklabels(["mCherry high\n(few div.)", "med", "low\n(many div.)"]); ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("target cells retained"); method_legend(ax, 1.03, 0.95, dy=0.12)
    return gate


def panel_d(sh, gate):
    sh.panel("d", 0.00, 2.25, 2.45, 4.45, "Share of transported mass reaching each gate")
    ax = sh.ax(0.55, 2.65, 1.75, 1.35); fs.tidy(ax)
    for k, rep in enumerate(("rep1", "rep2")):
        for j, m in enumerate(METHODS):
            v = gate[(gate.job == f"wm_d7_d14_{rep}") & (gate.method == m)].set_index("gate")
            x = k * 5 + j
            left = 0
            for g in ("14_high", "14_med", "14_low"):
                ax.bar(x, v.loc[g, "incoming_mass_share"], 0.75, bottom=left, color=GCOL[g]); left += v.loc[g, "incoming_mass_share"]
        cs = gate[(gate.job == f"wm_d7_d14_{rep}") & (gate.method == "BOT")].set_index("gate")
        ax.scatter([k * 5 + 4], [1 - cs.loc["14_low", "cell_share"]], marker="_", s=60, color=fs.INK)
    ax.set_xticks([0, 1, 2, 3, 5, 6, 7, 8]); ax.set_xticklabels([MSHORT[m] for m in METHODS] * 2, rotation=90, fontsize=5.0)
    ax.set_ylim(0, 1); ax.set_ylabel("share of incoming mass")
    ax.text(1.5, 1.03, "rep1", ha="center", fontsize=fs.FS_SMALL); ax.text(6.5, 1.03, "rep2", ha="center", fontsize=fs.FS_SMALL)
    ax.text(1.02, 0.95, "high", color=GCOL["14_high"], transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
    ax.text(1.02, 0.83, "med", color=fs.SRC, transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
    ax.text(1.02, 0.71, "low", color=GCOL["14_low"], transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
    return gate


def panel_e(sh, gs):
    sh.panel("e", 2.50, 0.00, 7.20, 4.45, "Hallmark GSEA, rejected vs retained (CoT-UOT; all 50; dot FDR < 0.05)")
    g = gs[gs.job.str.startswith("wm_")].copy()
    g["col"] = g.job.str.replace("wm_", "").str.replace("_rep", " rep") + " " + g.side.map({"source": "src", "target": "tgt"})
    order = [c for c in ["d0_d3 rep1 tgt", "d3_d7 rep1 src", "d3_d7 rep1 tgt", "d3_d7 rep2 src", "d3_d7 rep2 tgt", "d7_d14 rep1 src", "d7_d14 rep1 tgt",
                         "d7_d14 rep2 src", "d7_d14 rep2 tgt"] if c in set(g.col)]
    M = g.pivot_table(index="Term", columns="col", values="NES").reindex(columns=order)
    F = g.pivot_table(index="Term", columns="col", values="fdr").reindex(columns=order)
    rows = M[[c for c in order if c.endswith("tgt") and c.startswith("d7_d14")]].mean(1).sort_values(ascending=False).index
    ax = sh.ax(4.30, 0.75, 1.30, 3.30); cax = sh.ax(5.75, 3.35, 0.05, 0.70)
    nes_heatmap(sh, ax, M.loc[rows], F.loc[rows], cax=cax)
    for lab in ax.get_yticklabels():
        if any(k in lab.get_text() for k in ("e2f", "g2m", "myc")):
            lab.set_color(fs.REJECT)
    return M.reset_index().melt(id_vars="Term", var_name="contrast", value_name="NES").merge(F.reset_index().melt(id_vars="Term", var_name="contrast", value_name="fdr"))


def panel_f(sh, cl):
    sh.panel("f", 0.00, 0.00, 2.45, 2.15, "Lineage barcodes: sister enrichment (median)")
    ax = sh.ax(0.55, 0.45, 1.75, 1.30); fs.tidy(ax)
    for k, pr in enumerate(PAIRS):
        for rep, mk in (("rep1", "o"), ("rep2", "s")):
            for j, m in enumerate(METHODS):
                v = cl[(cl.job == f"{pr}_{rep}") & (cl.method == m)]
                if len(v) and np.isfinite(v.sister_enrichment_median.iloc[0]):
                    ax.scatter(k + (j - 1.5) * 0.17, max(v.sister_enrichment_median.iloc[0], 1e-3), s=8, marker=mk, color=MCOL[m], lw=0)
    ax.set_yscale("log"); ax.axhline(1, **fs.REF_KW); ax.set_ylim(5e-4, 5)
    ax.set_xticks(range(3)); ax.set_xticklabels(["d0 > d3", "d3 > d7", "d7 > d14"]); ax.set_ylabel("mass on sisters / chance")
    return cl


def main():
    fs.apply()
    summ, gate, gs, cl = (tsv(P / f"{k}.tsv") for k in ("summary", "d14_gates", "gsea_hallmark", "clones"))
    sh = fs.Sheet(7.20, 6.95, NAME)
    panel_a(sh); b = panel_b(sh, summ); c = panel_c(sh, gate); d = panel_d(sh, gate); e = panel_e(sh, gs); f = panel_f(sh, cl)
    sh.save(OUT)
    write_data(NAME, {"b_retained_per_transition": b, "c_d14_gate_retention": c, "e_gsea": e, "f_clones": f,
                      "summary_all_methods": summ[summ.job.str.startswith("wm_")]})


if __name__ == "__main__":
    main()

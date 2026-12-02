"""Figure A | sciPlex2 Nutlin-3a: proliferating and p53-arrested A549 states, and what each OT method makes of them.

    python figA_sciplex2.py        (data: results/app_bio_20261201/analysis/figA_sciplex2, from 11_sciplex2_story.py)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import AN, MCOL, METHODS, MSHORT, fs, gl, nes_heatmap, sch_frame, tsv, write_data, write_text

NAME = "FigureA_sciPlex2_Nutlin"
D = AN / "figA_sciplex2"
DOSES = [0.1, 0.5, 1, 5, 10, 50, 100]
NUT, DEX = fs.INK, fs.NEUTRAL
GENES = ["CDKN1A", "MDM2", "TP53I3", "FDXR", "BTG2", "SESN1", "MKI67", "TOP2A", "CCNB1", "CDK1", "PCNA", "MCM2"]
KEY_SETS = ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_P53_PATHWAY", "HALLMARK_APOPTOSIS"]


def xpos(d):
    return np.log10(np.asarray(d, float))


def panel_a(sh, des):
    sh.panel("a", 0.00, 7.65, 2.35, 10.00, "Design (schematic)")
    ax = sh.ax(0.05, 7.70, 2.25, 1.95); ax.set_xlim(0, 2.25); ax.set_ylim(0, 1.95); fs.blank(ax); sch_frame(ax)
    gl.label(ax, 1.12, 1.78, "A549 lung adenocarcinoma, 24 h, hashed wells", size=fs.FS_ANNOT)
    gl.cell_cluster(ax, 0.42, 1.25, fs.SRC, n=6, r=0.06, spread=0.14, seed=2)
    gl.cell_cluster(ax, 1.70, 1.25, fs.TGT, n=6, r=0.06, spread=0.14, seed=5)
    gl.arrow(ax, 0.72, 1.25, 1.40, 1.25)
    gl.label(ax, 1.06, 1.36, "Nutlin-3a", size=fs.FS_ANNOT)
    gl.label(ax, 1.06, 1.12, "0.1-100 µM", size=fs.FS_SMALL)
    gl.label(ax, 0.42, 0.90, "vehicle", color=fs.SRC, size=fs.FS_ANNOT)
    gl.label(ax, 1.70, 0.90, "treated", color=fs.TGT, size=fs.FS_ANNOT)
    n = des[des.drug == "Nutlin"]
    gl.label(ax, 0.42, 0.68, f"{int(n.vehicle_cells.iloc[0]):,} cells\n{int(n.vehicle_wells.iloc[0])} wells", size=fs.FS_SMALL)
    gl.label(ax, 1.70, 0.68, f"{int(n.treated_cells.min())}-{int(n.treated_cells.max()):,} cells\n{int(n.treated_wells.min())}-{int(n.treated_wells.max())} wells per dose",
             size=fs.FS_SMALL)
    gl.label(ax, 1.12, 0.28, "one OT unit per dose: vehicle -> dose\nDex (GR agonist) = control drug", size=fs.FS_SMALL)


def panel_b(sh, wells):
    sh.panel("b", 2.40, 7.65, 4.75, 10.00, "Cycling (S / G2M) share per well")
    ax = sh.ax(2.85, 8.05, 1.75, 1.55); fs.tidy(ax)
    rows = []
    for drug, col, dx in (("Nutlin", NUT, 0.0), ("Dex", DEX, 0.06)):
        w = wells[(wells.drug == drug)]
        veh = w[(w.side == "vehicle")].drop_duplicates("well")
        ax.scatter(np.full(len(veh), -1.6 + dx), veh.cycling_share, s=6, color=col, lw=0, zorder=3)
        med = [veh.cycling_share.median()]
        for d in DOSES:
            t = w[(w.side == "treated") & (w.dose == d)]
            if t.empty:
                med.append(np.nan); continue
            ax.scatter(np.full(len(t), xpos(d) + dx), t.cycling_share, s=6, color=col, lw=0, zorder=3)
            med.append(t.cycling_share.median())
            rows.append(t.assign(drug=drug))
        xs = np.r_[-1.6, xpos(DOSES)]; ok = np.isfinite(med)
        ax.plot(xs[ok] + dx, np.asarray(med)[ok], color=col, lw=0.9, zorder=2)
        rows.append(veh.assign(drug=drug))
    ax.set_xticks(np.r_[-1.6, xpos([0.1, 1, 10, 100])]); ax.set_xticklabels(["veh.", "0.1", "1", "10", "100"])
    ax.set_xlabel("dose (µM)"); ax.set_ylabel("cycling share of cells"); ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
    ax.text(0.98, 0.98, "Nutlin-3a", color=NUT, transform=ax.transAxes, ha="right", va="top", fontsize=fs.FS_ANNOT)
    ax.text(0.98, 0.88, "Dex", color=fs.RULE, transform=ax.transAxes, ha="right", va="top", fontsize=fs.FS_ANNOT)
    return pd.concat(rows)


def panel_c(sh, des):
    sh.panel("c", 4.80, 7.65, 7.20, 10.00, "Vehicle cells without a treated counterpart")
    ax = sh.ax(5.25, 8.05, 1.80, 1.55); fs.tidy(ax)
    n = des[des.drug == "Nutlin"].sort_values("dose")
    x = xpos(n.dose)
    ax.plot(x, n.source_rejected_cycling, color=fs.REJECT, lw=1.0, marker="o", ms=3)
    ax.plot(x, n.source_rejected_noncycling, color=fs.RETAIN, lw=1.0, marker="o", ms=3)
    dx = des[des.drug == "Dex"].sort_values("dose")
    ax.scatter(xpos(dx.dose), dx.source_rejected_cycling, s=10, marker="x", color=fs.REJECT, lw=0.7)
    ax.scatter(xpos(dx.dose), dx.source_rejected_noncycling, s=10, marker="x", color=fs.RETAIN, lw=0.7)
    ax.set_xticks(xpos([0.1, 1, 10, 100])); ax.set_xticklabels(["0.1", "1", "10", "100"]); ax.set_xlabel("dose (µM)")
    ax.set_ylabel("rejected share (CoT-UOT)"); ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
    ax.text(0.03, 0.98, "cycling vehicle cells", color=fs.REJECT, transform=ax.transAxes, va="top", fontsize=fs.FS_ANNOT)
    ax.text(0.03, 0.88, "non-cycling vehicle cells", color=fs.RETAIN, transform=ax.transAxes, va="top", fontsize=fs.FS_ANNOT)
    ax.text(0.03, 0.78, "x  Dex (same groups)", color=fs.INK, transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL)


def panel_d(sh, mk):
    sh.panel("d", 0.00, 4.95, 3.10, 7.55, "Marker genes, Nutlin-3a 5 / 10 µM (CoT-UOT gate)")
    ax = sh.ax(0.62, 5.55, 1.80, 1.62)
    cols = []
    for dose in (5.0, 10.0):
        for side, grp in (("vehicle", "retained"), ("vehicle", "rejected"), ("treated", "retained"), ("treated", "rejected")):
            cols.append((dose, side, grp))
    m = mk[(mk.drug == "Nutlin") & mk.dose.isin([5.0, 10.0])]
    vmax = m[m.gene.isin(GENES)].mean_log1p.max()
    for j, (dose, side, grp) in enumerate(cols):
        sub = m[(m.dose == dose) & (m.side == side) & (m.group == grp)].set_index("gene")
        for i, g in enumerate(GENES):
            if g not in sub.index:
                continue
            r = sub.loc[g]
            ax.scatter(j, i, s=2 + 34 * r.detected, c=[[r.mean_log1p]], cmap="Reds", vmin=0, vmax=vmax, lw=0.2, edgecolors=fs.INK)
    ax.set_xlim(-0.6, len(cols) - 0.4); ax.set_ylim(len(GENES) - 0.5, -0.5)
    ax.set_yticks(range(len(GENES))); ax.set_yticklabels(GENES, style="italic")
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([f"{'veh.' if s == 'vehicle' else 'treat.'} {'rej.' if g == 'rejected' else 'ret.'}" for _, s, g in cols], rotation=90)
    ax.axvline(3.5, **fs.REF_KW); ax.axhline(5.5, color=fs.GUIDE, lw=0.6)
    ax.text(1.5, -1.1, "5 µM", ha="center", fontsize=fs.FS_ANNOT); ax.text(5.5, -1.1, "10 µM", ha="center", fontsize=fs.FS_ANNOT)
    ax.text(len(cols) - 0.3, 2.5, "p53\ntargets", ha="left", va="center", fontsize=fs.FS_SMALL)
    ax.text(len(cols) - 0.3, 8.5, "cycling", ha="left", va="center", fontsize=fs.FS_SMALL)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    # size key
    for k, v in enumerate((0.25, 0.5, 1.0)):
        ax.scatter(len(cols) + 0.55, 10.4 + k * 0.85, s=2 + 34 * v, color="white", edgecolors=fs.INK, lw=0.3, clip_on=False)
        ax.text(len(cols) + 0.95, 10.4 + k * 0.85, f"{int(v * 100)}%", va="center", fontsize=fs.FS_SMALL)
    ax.text(len(cols) + 0.2, 9.6, "detected", va="center", ha="left", fontsize=fs.FS_SMALL)
    return m


def panel_e(sh, gs):
    sh.panel("e", 3.15, 2.45, 7.20, 7.55, "Hallmark GSEA, rejected vs retained, all 50 sets (dot: FDR < 0.05)")
    g = gs[gs.drug == "Nutlin"].copy()
    g["col"] = g.side.map({"source": "veh.", "target": "treat."}) + " " + g.dose.map(lambda d: f"{d:g}") + " µM" + g.expression.map({"original": "", "thinned": " thin"})
    order = []
    for side in ("source", "target"):
        for d in (5.0, 10.0, 50.0, 100.0):
            for e in ("original", "thinned"):
                h = g[(g.side == side) & (g.dose == d) & (g.expression == e)]
                if len(h):
                    order.append(h.col.iloc[0])
    M = g.pivot_table(index="Term", columns="col", values="NES").reindex(columns=order)
    F = g.pivot_table(index="Term", columns="col", values="fdr").reindex(columns=order)
    key = M.reindex(columns=[c for c in order if c.startswith("veh. 5 µM") and "thin" not in c]).iloc[:, 0] if any(c == "veh. 5 µM" for c in order) else M.mean(1)
    rows = M.mean(1).sort_values(ascending=False).index
    M, F = M.loc[rows], F.loc[rows]
    ax = sh.ax(4.55, 3.40, 2.20, 3.85); cax = sh.ax(6.85, 6.40, 0.06, 0.80)
    nes_heatmap(sh, ax, M, F, cax=cax)
    for i, t in enumerate(M.index):
        if t in KEY_SETS:
            ax.get_yticklabels()[i].set_fontweight("normal"); ax.get_yticklabels()[i].set_color(fs.REJECT)
    return M.reset_index().melt(id_vars="Term", var_name="contrast", value_name="NES").merge(
        F.reset_index().melt(id_vars="Term", var_name="contrast", value_name="fdr"))


def panel_f(sh, tr, des):
    sh.panel("f", 0.00, 2.45, 3.10, 4.85, "Cycling vehicle cells: mass to non-cycling (filled) / cycling (open)")
    rows = []
    for k, dose in enumerate((5.0, 10.0)):
        ax = sh.ax(0.62 + k * 1.30, 2.95, 1.00, 1.45); fs.tidy(ax)
        t = tr[(tr.drug == "Nutlin") & (tr.dose == dose)].set_index("method").reindex(METHODS)
        y = np.arange(len(METHODS))
        ax.barh(y, t.cyc_to_noncyc, 0.62, color=[MCOL[m] for m in METHODS])
        ax.barh(y, t.cyc_to_cyc, 0.62, left=t.cyc_to_noncyc, color="white", edgecolor=[MCOL[m] for m in METHODS], lw=0.6)
        treated_noncyc = 1 - des[(des.drug == "Nutlin") & (des.dose == dose)].treated_cycling.iloc[0]
        ax.axvline(treated_noncyc, **fs.REF_KW)
        for i, m in enumerate(METHODS):
            ax.text(1.02, i, f"{t.loc[m, 'cycling_vehicle_retained']:.0%}", va="center", fontsize=fs.FS_SMALL, color=fs.INK)
        ax.set_yticks(y); ax.set_yticklabels([MSHORT[m] for m in METHODS] if k == 0 else []); ax.invert_yaxis()
        ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_title(f"{dose:g} µM", fontsize=fs.FS_ANNOT)
        ax.set_xlabel("share of their transported mass")
        ax.text(1.02, -0.85, "retained", fontsize=fs.FS_SMALL, ha="left")
        rows.append(t.reset_index().assign(dose=dose, treated_noncycling_share=treated_noncyc))
    return pd.concat(rows)


def panel_g(sh, tr):
    sh.panel("g", 0.00, 0.00, 3.10, 2.35, "p53-high treated cells: share of incoming mass")
    ax = sh.ax(0.62, 0.45, 1.70, 1.45); fs.tidy(ax)
    rows = []
    for k, dose in enumerate((5.0, 10.0)):
        t = tr[(tr.drug == "Nutlin") & (tr.dose == dose)].set_index("method").reindex(METHODS)
        x = np.arange(len(METHODS)) + k * (len(METHODS) + 1)
        ax.bar(x, t.p53high_incoming_from_cycling, 0.75, color=[MCOL[m] for m in METHODS])
        for xi, m in zip(x, METHODS):
            ax.text(xi, t.loc[m, "p53high_incoming_from_cycling"] + 0.02, f"{t.loc[m, 'treated_p53high_retained']:.0%}", ha="center",
                    fontsize=4.8, rotation=90, va="bottom")
        ax.text(x.mean(), -0.13, f"{dose:g} µM", ha="center", va="top", fontsize=fs.FS_ANNOT, transform=ax.get_xaxis_transform())
        rows.append(t.reset_index().assign(dose=dose))
    ax.set_xticks([]); ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("from cycling vehicle cells")
    from common import method_legend
    method_legend(ax, 1.05, 0.95, dy=0.13)
    ax.text(1.05, 0.33, "on bar: p53-high\ncells retained", transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
    return pd.concat(rows)


def panel_h(sh, gs, depth):
    sh.panel("h", 3.15, 0.00, 7.20, 2.35, "Depth control: GSEA after thinning; depth AUROC of rejection")
    ax = sh.ax(3.75, 0.45, 1.45, 1.45); fs.tidy(ax)
    g = gs[(gs.drug == "Nutlin")].pivot_table(index=["Term", "side", "dose"], columns="expression", values="NES").dropna().reset_index()
    ax.scatter(g.original, g.thinned, s=3, color=fs.NEUTRAL, lw=0)
    k = g[g.Term.isin(KEY_SETS[:3])]
    ax.scatter(k.original, k.thinned, s=7, color=fs.REJECT, lw=0)
    ax.plot([-4, 4], [-4, 4], **fs.REF_KW); ax.set_xlim(-4, 4); ax.set_ylim(-4, 4); ax.set_xticks([-3, 0, 3]); ax.set_yticks([-3, 0, 3])
    ax.set_xlabel("NES, original counts"); ax.set_ylabel("NES, depth-thinned")
    r = np.corrcoef(g.original, g.thinned)[0, 1]
    ax.text(0.03, 0.97, f"r = {r:.2f}\nE2F / G2M / p53", transform=ax.transAxes, va="top", fontsize=fs.FS_SMALL, color=fs.INK)
    dd = depth[(depth.drug == "Nutlin")]
    a2 = sh.ax(5.70, 0.60, 1.40, 0.55); fs.tidy(a2)
    for side, col, dy in (("source", fs.SRC, 0.12), ("target", fs.TGT, -0.12)):
        s = dd[dd.side == side]
        a2.scatter(s.depth_auroc_rejected_deeper, np.full(len(s), dy), s=7, color=col, lw=0)
    a2.axvline(0.5, **fs.REF_KW); a2.set_xlim(0.2, 0.8); a2.set_xticks([0.2, 0.5, 0.8]); a2.set_yticks([]); a2.spines["left"].set_visible(False)
    a2.set_ylim(-0.3, 0.3); a2.set_xlabel("depth AUROC, rejected deeper", labelpad=1)
    a2.text(0.21, 0.27, "vehicle", color=fs.SRC, fontsize=fs.FS_SMALL, va="top"); a2.text(0.21, -0.02, "treated", color=fs.TGT, fontsize=fs.FS_SMALL, va="top")
    return g, dd


def main():
    fs.apply()
    des, wells, mk, gs, tr, depth = (tsv(D / f"{k}.tsv") for k in ("design", "wells", "markers", "gsea_hallmark", "transport", "depth"))
    sh = fs.Sheet(7.20, 10.05, NAME)
    panel_a(sh, des); b = panel_b(sh, wells); panel_c(sh, des); d = panel_d(sh, mk); e = panel_e(sh, gs)
    f = panel_f(sh, tr, des); g = panel_g(sh, tr); h1, h2 = panel_h(sh, gs, depth)
    sh.save(fs_out())
    write_data(NAME, {"a_design": des, "b_cycling_per_well": b, "c_rejection_by_phase": des, "d_markers": d, "e_gsea_nes_fdr": e,
                      "f_cycling_mass_by_method": f, "g_p53high_incoming": g, "h_nes_original_vs_thinned": h1, "h_depth_auroc": h2,
                      "transport_all_methods": tr})


def fs_out():
    from common import OUT
    return OUT


if __name__ == "__main__":
    main()

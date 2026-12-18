"""Framework figures, ConfidenceOT-UOT only: zebrafish, IWR-1 (supporting), Kang, LARRY, França escalation, França acute /
adapted, Watermelon.   python fw_apps.py <app> [...]   (sciPlex2: fw_sciplex2.py)"""
from __future__ import annotations

import sys

import numpy as np
import pandas as pd

import fw_common as fw
from common import AN, REPO, fs, sch_frame

PIL = REPO / "results/cancer_pilots_20261201/analysis"
COT = "ConfidenceOT-UOT"


def layout(sh, app, design_lines, genes, feats, score, vol, sets, contr, progs, K, L, programme_panel=None):
    import fw_design
    getattr(fw_design, app.name)(sh, app, (0.00, 9.25, 2.20, 11.65))   # schematic panel a (design_lines kept for the record)
    fw.umap_views(sh, app, (2.25, 9.25, 7.20, 11.65))
    fw.links_panel(sh, app, (0.00, 6.80, 2.40, 9.15))
    fw.composition(sh, app, (2.45, 6.80, 4.30, 9.15))
    fw.retain_reject(sh, app, (4.35, 6.80, 7.20, 9.15))
    fw.transition_heatmap(sh, app, (0.00, 4.40, 2.90, 6.70))
    fw.markers(sh, app, (2.95, 4.40, 7.20, 6.70), genes, feature_genes=feats, score=score)
    fw.volcano(sh, app, (0.00, 2.10, 2.40, 4.30), side=vol[0], within=vol[1], job=vol[2] if len(vol) > 2 else None)
    if programme_panel:
        programme_panel(sh, app, (2.45, 2.10, 4.75, 4.30))
    else:
        fw.gsea_dots(sh, app, (2.45, 2.10, 4.75, 4.30), sets, contr)
    fw.delta_panel(sh, app, (4.80, 2.10, 7.20, 4.30), progs)
    K(sh, app, (0.00, 0.00, 3.55, 2.00)); L(sh, app, (3.60, 0.00, 7.20, 2.00))


def programme_auroc(sh, app, box, letter="i", title="Programme scores, rejected vs retained (AUROC)"):
    """For applications without a hallmark collection (zebrafish): AUROC of each programme score, rejected vs retained, per state."""
    from sklearn.metrics import roc_auc_score
    x0, y0, x1, y1 = box
    sh.panel(letter, x0, y0, x1, y1, title)
    pc = app.cells[app.cells.job == app.primary]
    progs = [c for c in pc.columns if c.startswith("score_")]
    rows = []
    for side in ("source", "target"):
        for s in app.states:
            g = pc[(pc.side == side) & (pc.state == s)]
            y = ~g.cot_retained
            if y.sum() < 5 or (~y).sum() < 5:
                continue
            for p in progs:
                rows.append({"side": side, "state": s, "programme": p.replace("score_", ""), "auroc": roc_auc_score(y, g[p].fillna(0)),
                             "n_rejected": int(y.sum()), "n_retained": int((~y).sum())})
    R = pd.DataFrame(rows)
    if R.empty:
        return
    R["col"] = R.side.str[0].str.upper() + " " + R.state.map(lambda s: app.short(s, 12))
    M = R.pivot_table(index="programme", columns="col", values="auroc")
    ax = sh.ax(x0 + 0.85, y0 + 0.75, x1 - x0 - 1.05, y1 - y0 - 1.05)
    im = ax.imshow(M.to_numpy(float), cmap="RdBu_r", vmin=0, vmax=1, aspect="auto")
    ax.set_yticks(range(len(M.index))); ax.set_yticklabels([p.replace("_", " ") for p in M.index], fontsize=4.8)
    ax.set_xticks(range(len(M.columns))); ax.set_xticklabels(M.columns, rotation=70, ha="right", fontsize=4.6)
    cax = sh.ax(x1 - 0.15, y0 + 1.10, 0.05, 0.60); cb = sh.fig.colorbar(im, cax=cax); cb.set_ticks([0, 0.5, 1]); cb.ax.tick_params(labelsize=fw.KFS)
    cb.outline.set_linewidth(0.4); cb.set_label("AUROC (red: higher in rejected)", fontsize=fw.KFS)
    app.save_table("i_programme_auroc", R)


def temporal(sh, app, box, progs, order, letter="l", title="Programme scores across stages (mean, all cells)"):
    x0, y0, x1, y1 = box
    sh.panel(letter, x0, y0, x1, y1, title)
    c = app.cells.drop_duplicates("cell")
    ax = sh.ax(x0 + 0.45, y0 + 0.45, x1 - x0 - 1.60, y1 - y0 - 0.80); fs.tidy(ax); rows = []
    for k, p in enumerate(progs):
        m = c.groupby("condition")[f"score_{p}"].mean().reindex(order)
        z = (m - m.mean()) / (m.std() if m.std() > 0 else 1)
        ax.plot(range(len(order)), z, color=fw.PAL[k], lw=1.0, marker="o", ms=2.5)
        ax.text(1.02, 0.95 - k * 0.12, p.replace("_", " ").lower()[:26], color=fw.PAL[k], transform=ax.transAxes, fontsize=4.8, va="top")
        rows.append(m.rename(p))
    ax.set_xticks(range(len(order))); ax.set_xticklabels([str(o)[:14] for o in order], rotation=60, ha="right", fontsize=4.6)
    ax.set_ylabel("score (z across stages)"); ax.axhline(0, **fs.REF_KW)
    app.save_table("l_temporal_programmes", pd.concat(rows, axis=1).reset_index())


# --------------------------------------------------------------------------------------------------------- zebrafish
def zebrafish():
    Z = AN / "figB_zebrafish"
    st = ["Fibroblasts (nppc)", "Fibroblasts (col12a1a)", "Fibroblasts (col11a1a)", "Fibroblasts (proliferating)", "Fibroblasts (mpeg1.1)",
          "Fibroblasts (const.)", "Endocardium (Ventricle)", "Endocardium (Atrium)", "Epicardium (Ventricle)", "Cardiomyocytes (Ventricle)", "Macrophages"]
    app = fw.App("zebrafish", "zf_d3d7_s1", states=st, cond_order=["Ctrl", "3dpi", "7dpi"], cond_label="time after cryoinjury", state_label="cell type (authors)")

    def K(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("k", x0, y0, x1, y1, "nppc fibroblasts: RNA source (CoT-UOT) vs published lineage")
        o = fw.tsv(Z / "origins.tsv"); o = o[(o.unit == "d3d7") & (o.method == COT)]
        groups = ["endocardium", "endocardium frzb / fibroblasts spock3", "epicardium", "constitutive / cfd / cxcl12a fibroblasts", "injury fibroblasts", "other"]
        gc = ["#5B8DB8", "#9DBBD6", "#7FB07F", "#C9A54B", "#B07AA1", "#D9D9D9"]
        ax = sh.ax(x0 + 0.80, y0 + 0.45, 1.25, y1 - y0 - 1.00); fs.tidy(ax)
        for i, t in enumerate(["Fibroblasts (nppc)", "Fibroblasts (col12a1a)"]):
            r = o[o.target_type == t].mean(numeric_only=True); left = 0
            for g, c in zip(groups, gc):
                ax.barh(i, r[g], 0.6, left=left, color=c); left += r[g]
            ax.text(1.03, i, f"{r.retained_target_cells:.0%}", va="center", fontsize=4.8, transform=ax.get_yaxis_transform())
        ax.set_yticks([0, 1]); ax.set_yticklabels(["nppc fib.", "col12a1a fib."]); ax.invert_yaxis(); ax.set_xlim(0, 1)
        ax.set_xlabel("share of incoming mass (3 -> 7 dpi)")
        for k, (g, c) in enumerate(zip(groups, gc)):
            sh.text(x0 + 0.10 + (k % 3) * 0.80, y1 - 0.42 - (k // 3) * 0.10, "■ " + g.replace("endocardium frzb / fibroblasts spock3", "endoc. frzb / spock3").replace("constitutive / cfd / cxcl12a fibroblasts", "const. fib.")[:20], color=c, fontsize=4.5)
        a2 = sh.ax(x0 + 2.50, y0 + 0.30, 1.00, y1 - y0 - 0.80); a2.set_xlim(0, 1); a2.set_ylim(0, 1); fs.blank(a2); sch_frame(a2)
        a2.text(0.5, 0.92, "published lineage", ha="center", va="top", fontsize=4.9)
        a2.text(0.5, 0.72, "nppc: scar trees +\nfli1:CreER ->\nendocardial", ha="center", va="top", fontsize=4.6)
        a2.text(0.5, 0.32, "col12a1a: tcf21:CreER\n-> epicardial", ha="center", va="top", fontsize=4.6)
        app.save_table("k_origins_cot_uot", o)

    def L(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("l", x0, y0, x1, y1, "Depth control: rejected share within depth quartiles")
        d = fw.tsv(Z / "rejection_by_depth.tsv")
        sets = [("ctrl3", "target", "Fibroblasts (col11a1a)"), ("ctrl3", "target", "Fibroblasts (proliferating)"), ("d3d7", "target", "Fibroblasts (nppc)"),
                ("ctrl3", "source", "Endocardium (Ventricle)"), ("ctrl3", "source", "Endocardium (Atrium)")]
        ax = sh.ax(x0 + 0.45, y0 + 0.40, 1.45, y1 - y0 - 0.75); fs.tidy(ax); out = []
        for k, (u, side, t) in enumerate(sets):
            r = d[(d.unit == u) & (d.side == side) & (d.cell_type == t)].set_index("depth_quartile").reindex(["Q1", "Q2", "Q3", "Q4"])
            ax.plot(range(4), r.rejected_share, color=fw.PAL[k], lw=1.0, marker="o", ms=2.5)
            ax.text(1.03, 0.95 - k * 0.14, f"{app.short(t, 16)}, {'3 dpi' if (u, side) == ('ctrl3', 'target') else ('7 dpi' if u == 'd3d7' else 'uninj.')}",
                    color=fw.PAL[k], transform=ax.transAxes, fontsize=4.8, va="top")
            out.append(r.reset_index().assign(unit=u, side=side, cell_type=t))
        ax.set_xticks(range(4)); ax.set_xticklabels(["Q1 shallow", "Q2", "Q3", "Q4 deep"], fontsize=4.8); ax.set_ylim(0, 1.05); ax.set_ylabel("rejected share")
        app.save_table("l_depth_quartiles", pd.concat(out))

    sh = fs.Sheet(7.20, 11.65, "main_figure")
    layout(sh, app, [("adult zebrafish heart, ventricular cryoinjury (Hu 2022)", None), ("uninjured -> 3 dpi -> 7 dpi", None),
                     ("units: Ctrl -> 3 dpi and 3 -> 7 dpi", None), ("4,000 cells per side per unit (seeded,", None), ("every injury fibroblast kept)", None),
                     ("shown: 3 -> 7 dpi (panels c, e-j)", fs.TGT), ("lineage evidence = published (panel k)", None)],
           ["col11a1a", "col12a1a", "postnb", "nppc", "spock3", "vwf", "cdh5", "kdrl", "mki67", "top2a", "tcf21", "col1a2", "myl7"],
           ["nppc", "col12a1a", "cdh5"], "score_injury_fibroblast", ("target", "all"), None, None, ["injury_fibroblast", "endocardial", "nppc_program"],
           K, L, programme_panel=programme_auroc)
    fw.finish(sh, app, CAP["zebrafish"], INT["zebrafish"], {"units": ["zf_ctrl3_s1", "zf_d3d7_s1"], "gsea": "not applicable (no zebrafish hallmark collection); marker programmes instead"})
    fw.qc_figure(app)


def iwr1():
    I = AN / "figB_iwr1"
    st = ["Endocardium (Ventricle)", "Endocardium (Atrium)", "Fibroblasts (const.)", "Fibroblasts (col12a1a)", "Valve fibroblasts", "Fibroblasts (spock3)",
          "Perivascular cells", "Epicardium (Ventricle)", "Cardiomyocytes (Ventricle)", "Macrophages", "Smooth muscle cells"]
    app = fw.App("iwr1", "zf_iwr7_s1", states=st, cond_order=None, cond_label="treatment (NULL = morphine only)", state_label="cell type (authors)")

    def K(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("k", x0, y0, x1, y1, "Rejected share per source heart (production gate)")
        ph = fw.tsv(I / "rejection_per_heart.tsv"); ph = ph[ph.unit == "iwr7"]
        M = ph.pivot_table(index="cell_type", columns="heart", values="rejected_share")
        ax = sh.ax(x0 + 1.10, y0 + 0.45, 1.40, y1 - y0 - 0.80)
        im = ax.imshow(M.to_numpy(float), cmap="Reds", vmin=0, vmax=1, aspect="auto")
        ax.set_yticks(range(len(M))); ax.set_yticklabels([app.short(s) for s in M.index], fontsize=4.8)
        ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, fontsize=4.8)
        cax = sh.ax(x0 + 2.60, y0 + 0.70, 0.05, 0.70); cb = sh.fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=fw.KFS)
        cb.outline.set_linewidth(0.4); cb.set_label("rejected share", fontsize=fw.KFS)
        app.save_table("k_rejection_per_heart", ph)

    def L(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("l", x0, y0, x1, y1, "Depletion vs rejection over cell types (7 dpi)")
        ab = fw.tsv(I / "abundance.tsv"); ab = ab[(ab.unit == "iwr7") & (ab.source_cells >= 20)]
        ax = sh.ax(x0 + 0.45, y0 + 0.40, 1.50, y1 - y0 - 0.75); fs.tidy(ax)
        ax.scatter(ab.log2_depletion, ab.source_rejected, s=7, c=[app.scolor(s) for s in ab.cell_type], lw=0)
        from scipy.stats import spearmanr
        ax.text(0.97, 0.97, f"ρ = {spearmanr(ab.log2_depletion, ab.source_rejected).correlation:.2f}", transform=ax.transAxes, ha="right", va="top", fontsize=4.8)
        ax.axvline(0, **fs.REF_KW); ax.set_xlabel("log2 (target / source share)"); ax.set_ylabel("source rejected share")
        ax.text(0.97, 0.86, "one dot per cell type;\ncolour: cell type (b)", transform=ax.transAxes, va="top", ha="right", fontsize=fw.KFS)
        app.save_table("l_depletion_vs_rejection", ab)

    sh = fs.Sheet(7.20, 11.65, "main_figure")
    layout(sh, app, [("injured zebrafish hearts, 7 dpi (Hu 2022)", None), ("Source: morphine (3 hearts)", fs.SRC), ("Target: morphine + IWR-1 (3 hearts)", fs.TGT),
                     ("Wnt inhibition; not a time course", None), ("4,000 cells per side (seeded)", None), ("supporting analysis to the regeneration figure", None)],
           ["spock3", "pdgfrb", "nppc", "col12a1a", "col11a1a", "cdh5", "vwf", "mpeg1.1", "tcf21", "mki67"], ["spock3", "pdgfrb", "cdh5"], "score_endocardial",
           ("source", "all"), None, None, ["injury_fibroblast", "endocardial"], K, L, programme_panel=programme_auroc)
    fw.finish(sh, app, CAP["iwr1"], INT["iwr1"], {"units": ["zf_iwr7_s1"], "gsea": "not applicable (zebrafish)"})
    fw.qc_figure(app)


# ------------------------------------------------------------------------------------------------------------ Kang
def kang():
    Kd = AN / "figC_kang"
    st = ["CD4 T cells", "CD14+ Monocytes", "B cells", "CD8 T cells", "NK cells", "FCGR3A+ Monocytes", "Dendritic cells", "Megakaryocytes"]
    app = fw.App("kang", "kang_1488", states=st, cond_order=["ctrl", "stim"], cond_label="condition", state_label="cell type (authors)")
    app.ccol = {"ctrl": fs.SRC, "stim": fs.TGT}

    def K(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("k", x0, y0, x1, y1, "8 donors: ISG AUROC of rejected stimulated cells (CoT-UOT)")
        h = fw.tsv(Kd / "heterogeneity.tsv", dtype={"donor": str}); h = h[h.side == "target"]
        ax = sh.ax(x0 + 0.45, y0 + 0.45, x1 - x0 - 0.65, y1 - y0 - 0.80); fs.tidy(ax)
        types = [t for t in st if t in set(h.cell_type)]
        for k, t in enumerate(types):
            r = h[h.cell_type == t]
            ax.scatter(np.full(len(r), k - 0.12), r.isg_auroc_orig, s=6, color=app.scolor(t), lw=0)
            ax.scatter(np.full(len(r), k + 0.12), r.isg_auroc_depth_quartile_median, s=6, marker="^", color=app.scolor(t), lw=0)
        ax.axhline(0.5, **fs.REF_KW); ax.set_ylim(0, 1); ax.set_xticks(range(len(types))); ax.set_xticklabels([app.short(t, 10) for t in types], rotation=45, ha="right", fontsize=4.8)
        ax.set_ylabel("AUROC, ISG score")
        ax.legend(handles=[fw.dot_handle("all rejected vs retained", fs.RULE), fw.dot_handle("within depth quartiles", fs.RULE, "^")],
                  loc="lower left", ncol=2, frameon=False, fontsize=fw.KFS, handletextpad=0.1, columnspacing=0.6, borderaxespad=0.2,
                  handlelength=0.8, title="one dot per donor; colour: cell type (b)", title_fontsize=fw.KFS)
        app.save_table("k_donor_isg_auroc", h)

    def L(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("l", x0, y0, x1, y1, "Donor-paired pseudobulk GSEA (PyDESeq2 ~ donor + group)")
        g = fw.tsv(Kd / "pseudobulk_gsea_hallmark.tsv")
        sets = ["HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INFLAMMATORY_RESPONSE",
                "HALLMARK_MYC_TARGETS_V1", "HALLMARK_OXIDATIVE_PHOSPHORYLATION"]
        cols = [(s, t) for s in ("target", "source") for t in ("CD4 T cells", "CD14+ Monocytes", "FCGR3A+ Monocytes")]
        ax = sh.ax(x0 + 1.25, y0 + 0.55, 1.70, y1 - y0 - 0.85)
        for j, (s, t) in enumerate(cols):
            r = g[(g.side == s) & (g.cell_type == t)].set_index("Term")
            for i, term in enumerate(sets):
                if term in r.index:
                    ax.scatter(j, i, s=fw.gsea_dot_size(r.at[term, "fdr"]), c=[[r.at[term, "NES"]]], cmap="RdBu_r", vmin=-3, vmax=3,
                               lw=0.6 if r.at[term, "fdr"] < 0.05 else 0, edgecolors=fs.INK)
        ax.set_yticks(range(len(sets))); ax.set_yticklabels([s.replace("HALLMARK_", "").replace("_", " ").lower()[:24] for s in sets], fontsize=4.8)
        ax.set_xticks(range(len(cols))); ax.set_xticklabels([f"{'stim' if s == 'target' else 'ctrl'} {app.short(t, 10)}" for s, t in cols], rotation=60, ha="right", fontsize=4.6)
        ax.set_ylim(len(sets) - 0.5, -0.5); ax.set_xlim(-0.6, len(cols) - 0.4)
        sh.text(x0 + 0.08, y0 + 0.08, "NES colour, FDR dot size\nand ring as in i", fontsize=fw.KFS, color=fs.INK, va="bottom")
        app.save_table("l_pseudobulk_gsea", g)

    sh = fs.Sheet(7.20, 11.65, "main_figure")
    layout(sh, app, [("PBMC of 8 lupus donors (Kang 2018)", None), ("control vs IFN-β 6 h, same donor", None), ("one OT unit per donor", None),
                     ("shown: donor 1488 (2,031 / 2,549 cells)", fs.TGT), ("donor consistency: panels k, l", None), ("no cell-level origin truth", None)],
           ["ISG15", "IFI6", "IFIT1", "IFIT3", "MX1", "LY6E", "CXCL10", "CCL8", "CCL2", "CD14", "FCGR3A", "CD3E", "MS4A1", "NKG7"], ["ISG15", "CXCL10", "CCL8"],
           "score_INTERFERON_ALPHA_RESPONSE", ("target", "all"),
           ["INTERFERON_ALPHA_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "INFLAMMATORY_RESPONSE", "MYC_TARGETS_V1", "OXIDATIVE_PHOSPHORYLATION",
            "E2F_TARGETS", "P53_PATHWAY", "APOPTOSIS", "HYPOXIA"],
           [("kang_1488", "target", "all", "stim, all"), ("kang_1488", "target", "CD4_T_cells", "stim CD4 T"), ("kang_1488", "target", "CD14__Monocytes", "stim CD14+"),
            ("kang_1488", "source", "all", "ctrl, all"), ("kang_1488", "source", "CD14__Monocytes", "ctrl CD14+"), ("kang_1015", "target", "all", "stim, donor 1015")],
           ["INTERFERON_ALPHA_RESPONSE", "INFLAMMATORY_RESPONSE"], K, L)
    fw.finish(sh, app, CAP["kang"], INT["kang"], {"units": [f"kang_{d}" for d in ("101", "1015", "1016", "1039", "107", "1244", "1256", "1488")],
                                                 "replicates": "8 donors; pseudobulk PyDESeq2 ~ donor + group (panel l); framework DEG is cell-level"})
    fw.qc_figure(app)


# ----------------------------------------------------------------------------------------------------------- LARRY
def larry():
    Ld = AN / "figD_larry"
    st = ["Undifferentiated", "Neutrophil", "Monocyte", "Baso", "Mast", "Meg", "Erythroid", "Eos", "Lymphoid", "Ccr7_DC"]
    app = fw.App("larry", "larry_LK_d2_to_d4", states=st, cond_order=["2", "4", "6"], cond_label="day", state_label="cell type (authors)")

    def K(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("k", x0, y0, x1, y1, "Clonal validation: fate AUROC vs coverage (CoT-UOT)")
        f = fw.tsv(Ld / "fate.tsv"); f = f[f.method == COT]
        ax = sh.ax(x0 + 0.45, y0 + 0.45, 1.30, y1 - y0 - 0.80); fs.tidy(ax)
        for k, r in f.reset_index().iterrows():
            ax.scatter(r.coverage, r.auroc_neu_vs_mono, s=14, color=fw.PAL[k], lw=0)
            ax.text(r.coverage + 0.02, r.auroc_neu_vs_mono, r.unit.replace("LARRY_", "").replace("_d2_to_", " d2->"), fontsize=4.6, va="center")
        ax.axhline(0.5, **fs.REF_KW); ax.set_xlim(0, 1.05); ax.set_ylim(0.4, 1); ax.set_xlabel("eligible day-2 cells covered"); ax.set_ylabel("fate AUROC")
        rel = fw.tsv(Ld / "relatives.tsv"); rel = rel[rel.method == COT]
        a2 = sh.ax(x0 + 2.25, y0 + 0.45, 1.10, y1 - y0 - 0.80); fs.tidy(a2)
        a2.bar(range(len(rel)), np.maximum(rel.enrichment_median, 1e-3), 0.6, color=fs.REJECT); a2.set_yscale("log"); a2.axhline(1, **fs.REF_KW)
        a2.set_xticks(range(len(rel))); a2.set_xticklabels([u.replace("LARRY_", "").replace("_d2_to_", " ") for u in rel.unit], rotation=45, ha="right", fontsize=4.6)
        a2.set_ylabel("sister enrichment (median)"); a2.set_ylim(1e-3, 10)
        app.save_table("k_fate_cot_uot", f); app.save_table("k_relatives_cot_uot", rel)

    def L(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("l", x0, y0, x1, y1, "Early fate genes (truth: barcode sisters) and gate vs fate")
        mk = fw.tsv(Ld / "markers.tsv"); g = fw.tsv(Ld / "gate.tsv"); g = g[g.method == COT]
        genes = ["Elane", "Mpo", "Ctsg", "Gfi1", "Cebpe", "Irf8", "Ccr2", "Csf1r", "Mef2c"]
        M = mk.pivot_table(index="gene", columns="unit", values="z").reindex(genes)
        ax = sh.ax(x0 + 0.55, y0 + 0.45, 1.10, y1 - y0 - 0.95)
        im = ax.imshow(M.to_numpy(float), cmap="RdBu_r", vmin=-8, vmax=8, aspect="auto")
        ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, style="italic", fontsize=4.8)
        ax.set_xticks(range(M.shape[1])); ax.set_xticklabels([u.replace("LARRY_", "").replace("_d2_to_", " ") for u in M.columns], rotation=45, ha="right", fontsize=4.6)
        fw.hbar(sh, x0 + 0.55, y1 - 0.38, 0.80, "RdBu_r", -8, 8, "Wilcoxon z (red: Neu > Mono)", [-8, 0, 8], ["≤−8", "0", "≥8"], h=0.04)
        a2 = sh.ax(x0 + 2.25, y0 + 0.45, 1.10, y1 - y0 - 0.80); fs.tidy(a2)
        for k, r in g.reset_index().iterrows():
            a2.plot([k, k], [r.rejected_share_neu_majority, r.rejected_share_mono_majority], color=fs.INK, lw=0.6)
            a2.scatter(k, r.rejected_share_neu_majority, s=9, color="#B07AA1", lw=0); a2.scatter(k, r.rejected_share_mono_majority, s=9, color="#D08770", lw=0)
        a2.set_xticks(range(len(g))); a2.set_xticklabels([u.replace("LARRY_", "").replace("_d2_to_", " ") for u in g.unit], rotation=45, ha="right", fontsize=4.6)
        a2.set_ylim(0, 1.05); a2.set_ylabel("rejected share")
        a2.legend(handles=[fw.dot_handle("Neu-fated", "#B07AA1"), fw.dot_handle("Mono-fated", "#D08770")], loc="lower left", bbox_to_anchor=(0.0, 1.02),
                  ncol=2, frameon=False, fontsize=fw.KFS, handletextpad=0.1, borderaxespad=0, handlelength=0.8, columnspacing=0.6)
        app.save_table("l_truth_markers", M.reset_index()); app.save_table("l_gate_vs_fate", g)

    sh = fs.Sheet(7.20, 11.65, "main_figure")
    layout(sh, app, [("barcoded mouse LK progenitors (Weinreb 2020)", None), ("day 2 -> day 4 / day 6 in culture", None),
                     ("4,000 cells per side (all barcoded day-2 cells kept)", None), ("shown: LK d2 -> d4", fs.TGT),
                     ("truth: Neu / Mono share of barcode sisters", None), ("barcodes never used in fitting", None)],
           ["Elane", "Mpo", "Ctsg", "Gfi1", "Cebpe", "Irf8", "Ccr2", "Csf1r", "Mef2c", "Cd34", "Kit", "Ly6g", "Gata2"], ["Elane", "Irf8", "Mpo"], "score_E2F_TARGETS",
           ("source", "all"), ["E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS_V1", "OXIDATIVE_PHOSPHORYLATION", "INTERFERON_ALPHA_RESPONSE", "INFLAMMATORY_RESPONSE",
                               "TNFA_SIGNALING_VIA_NFKB", "P53_PATHWAY", "APOPTOSIS", "HYPOXIA"],
           [("larry_LK_d2_to_d4", "source", "all", "day 2 (d2->d4)"), ("larry_LK_d2_to_d4", "target", "all", "day 4"), ("larry_LK_d2_to_d6", "source", "all", "day 2 (d2->d6)"),
            ("larry_LK_d2_to_d6", "target", "all", "day 6")], ["E2F_TARGETS", "INFLAMMATORY_RESPONSE"], K, L)
    fw.finish(sh, app, CAP["larry"], INT["larry"], {"units": ["larry_LK_d2_to_d4", "larry_LK_d2_to_d6"]})
    fw.qc_figure(app)


# ----------------------------------------------------------------------------------------------------------- França
FK = ["C", "T1", "T2.5", "T5", "T10", "T20", "T40", "T80", "T160", "T320"]


def franca_escalation():
    st = ["C", "S1", "S2", "S3", "S4", "S5", "not G1"]
    app = fw.App("franca_escalation", "fk_T80_T160", states=st, cond_order=FK, cond_label="olaparib stage (µM; serial)", state_label="authors' continuum state (G1 cells)")
    app.scol.update({"C": "#D9D9D9", "S1": "#9DBBD6", "S2": "#5B8DB8", "S3": "#7FB07F", "S4": "#C9A54B", "S5": "#B07AA1", "not G1": "#EEE2CF"})
    app.ccol = {c: v for c, v in zip(FK, ["#2C6E9B", "#3F7FA8", "#5B8DB8", "#7FA3C6", "#A3BBD3", "#E0B98A", "#D29A5C", "#B4702A", "#8C5420", "#6B3D12"])}

    def K(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("k", x0, y0, x1, y1, "Adjacent vs distant stages: target cells retained (CoT-UOT)")
        s = fw.tsv(PIL / "summary.tsv"); s = s[s.method == COT]
        ax = sh.ax(x0 + 0.45, y0 + 0.50, x1 - x0 - 0.65, y1 - y0 - 0.85); fs.tidy(ax); out = []
        series = {"fk": (FK, "Kuramochi"), "fa": (["C", "T003", "T006", "T0125", "T0250", "T05", "T1", "T2", "T4"], "A375"),
                  "fp": (["C", "T0008", "T0016", "T0032", "T0075", "T0150", "T0300", "T0600", "T1.2"], "PC9")}
        for k, (tag, (stg, lab)) in enumerate(series.items()):
            v = [s[s.job == f"{tag}_{a}_{b}"].target_retained.iloc[0] for a, b in zip(stg[:-1], stg[1:])]   # summary.tsv: retained fraction
            ax.plot(np.arange(len(v)), v, color=fw.PAL[k], marker="o", ms=2.5, lw=1.0)
            ax.text(1.01, 0.95 - k * 0.13, lab, color=fw.PAL[k], transform=ax.transAxes, fontsize=4.8, va="top")
            out.append(pd.DataFrame({"series": lab, "step": range(len(v)), "target_retained_fraction": v}))
        for k, (job, lab) in enumerate((("fk_C_T10", "K C->10"), ("fk_C_T320", "K C->320"), ("fp_C_T1.2", "PC9 C->1.2"), ("fp_C_P1.2", "PC9 C->P1.2"))):
            r = s[s.job == job].iloc[0]
            ax.scatter(9.5 + k * 0.6, r.target_retained, s=14, marker="D", color=fs.INK)
            out.append(pd.DataFrame({"series": lab, "step": [99], "target_retained_fraction": [r.target_retained]}))
        ax.set_xticks(list(range(9)) + [9.5, 10.1, 10.7, 11.3]); ax.set_xticklabels([f"{k + 1}" for k in range(9)] + ["C>10", "C>320", "C>1.2", "C>P"], rotation=60, fontsize=4.6)
        ax.set_xlabel("adjacent step (1 = C>first) | naive -> distant (diamonds)"); ax.set_ylabel("target cells retained"); ax.set_ylim(0, 1.05)
        app.save_table("k_adjacent_vs_distant", pd.concat(out))

    def L(sh, app, box):
        temporal(sh, app, box, ["EPITHELIAL_MESENCHYMAL_TRANSITION", "E2F_TARGETS", "INTERFERON_ALPHA_RESPONSE", "P53_PATHWAY", "OXIDATIVE_PHOSPHORYLATION"], FK,
                 title="Programme scores across olaparib stages (stage order, not elapsed time)")

    sh = fs.Sheet(7.20, 11.65, "main_figure")
    layout(sh, app, [("Kuramochi (BRCA2-mut. HGSOC) + olaparib (França 2024)", None), ("10 serial stages, C -> 1 ... 320 µM", None),
                     ("each stage seeds the next; reported culture days 6-311", None), ("inDrop, one sample per stage (GSE206125)", None),
                     ("OT unit = adjacent stage pair; shown: 80 -> 160 µM", fs.TGT), ("A375 / PC9 series: panel k; acute vs adapted: separate figure", None)],
           ["MKI67", "TOP2A", "VIM", "FN1", "TGFBI", "CD44", "CD24", "IFI27", "ISG15", "CDKN1A", "GDF15", "ALDH1A1", "KRT8"], ["VIM", "IFI27", "MKI67"],
           "score_EPITHELIAL_MESENCHYMAL_TRANSITION", ("target", "all"),
           ["EPITHELIAL_MESENCHYMAL_TRANSITION", "E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS_V1", "INTERFERON_ALPHA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "P53_PATHWAY",
            "OXIDATIVE_PHOSPHORYLATION", "HYPOXIA", "UNFOLDED_PROTEIN_RESPONSE"],
           [(f"fk_{a}_{b}", sd, "all", f"{a}>{b} {sd[0].upper()}") for a, b in (("T5", "T10"), ("T10", "T20"), ("T80", "T160")) for sd in ("source", "target")],
           ["EPITHELIAL_MESENCHYMAL_TRANSITION", "INTERFERON_ALPHA_RESPONSE"], K, L)
    fw.finish(sh, app, CAP["franca_escalation"], INT["franca_escalation"], {"units": app.cells.job.unique().tolist()})
    fw.qc_figure(app)


def franca_acute():
    app = fw.App("franca_acute", "ku_C_T320.P_R1", states=["G1", "S", "G2M"], cond_order=["C", "T10.P", "T320.P", "T10.A", "T320.A"],
                 cond_label="naive / acute (P) / adapted (A)", state_label="cell-cycle phase")
    app.scol = {"G1": "#9DBBD6", "S": "#C9A54B", "G2M": fs.REJECT}
    app.ccol = {"C": fs.SRC, "T10.P": "#E0B98A", "T320.P": fs.TGT, "T10.A": "#B07AA1", "T320.A": "#6C3A6B"}

    def K(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("k", x0, y0, x1, y1, "Replicate pools R1 vs R2: target and naive cells retained")
        s = fw.tsv(PIL / "summary.tsv"); s = s[(s.method == COT) & s.job.str.startswith("ku_")]
        ax = sh.ax(x0 + 0.45, y0 + 0.45, 1.30, y1 - y0 - 0.80); fs.tidy(ax); rows = []
        for c, col in app.ccol.items():
            if c == "C":
                continue
            r1, r2 = s[s.job == f"ku_C_{c}_R1"].iloc[0], s[s.job == f"ku_C_{c}_R2"].iloc[0]
            ax.scatter(r1.target_retained, r2.target_retained, s=14, color=col, lw=0); ax.scatter(r1.source_retained, r2.source_retained, s=14, marker="s", facecolor="white", edgecolor=col, lw=0.7)
            ax.text(r1.target_retained + 0.02, r2.target_retained, c, fontsize=4.6, color=col)
            rows.append({"condition": c, "target_R1": r1.target_retained, "target_R2": r2.target_retained, "source_R1": r1.source_retained, "source_R2": r2.source_retained})
        ax.plot([0, 1], [0, 1], **fs.REF_KW); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xlabel("retained, pool R1"); ax.set_ylabel("retained, pool R2")
        ax.legend(handles=[fw.dot_handle("target cells", fs.RULE), fw.dot_handle("naive cells", "white", "s", mec=fs.RULE)], loc="upper left",
                  frameon=False, fontsize=fw.KFS, handletextpad=0.1, borderaxespad=0.1, handlelength=0.8, labelspacing=0.2,
                  title="colour: condition (b)", title_fontsize=fw.KFS, alignment="left")
        app.save_table("k_replicate_pools", pd.DataFrame(rows))

    def L(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("l", x0, y0, x1, y1, "Genes, rejected vs retained (Wilcoxon z; both pools)")
        cols = [("ku_C_T320.P", "source", "naive vs P320"), ("ku_C_T320.P", "target", "P320"), ("ku_C_T10.A", "target", "A10"), ("ku_C_T320.A", "target", "A320")]
        genes = ["MKI67", "TOP2A", "CCNB1", "ISG15", "IFI27", "IFITM1", "VIM", "FN1", "TGFBI", "COL1A1", "CDKN1A", "GDF15"]
        M = np.full((len(genes), 8), np.nan); labs = []
        for j, (job, side, lab) in enumerate(cols):
            for r_, rep in enumerate(("R1", "R2")):
                f = PIL / f"de_{job}_{rep}_{side}.tsv.gz"; labs.append(f"{lab} {rep}")
                if f.exists():
                    M[:, 2 * j + r_] = pd.read_csv(f, sep="\t", index_col=0).z.reindex(genes).to_numpy()
        ax = sh.ax(x0 + 0.65, y0 + 0.55, 2.10, y1 - y0 - 0.85)
        im = ax.imshow(M, cmap="RdBu_r", vmin=-10, vmax=10, aspect="auto")
        ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, style="italic", fontsize=4.6)
        ax.set_xticks(range(8)); ax.set_xticklabels(labs, rotation=60, ha="right", fontsize=4.6)
        cax = sh.ax(x1 - 0.62, y0 + 0.70, 0.05, 0.70); cb = sh.fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=fw.KFS)
        cb.set_ticks([-10, 0, 10]); cb.set_ticklabels(["≤−10", "0", "≥10"]); cb.outline.set_linewidth(0.4)
        cb.set_label("Wilcoxon z (red: higher in rejected)", fontsize=fw.KFS)
        app.save_table("l_gene_z_both_pools", pd.DataFrame(M, index=genes, columns=labs).reset_index())

    sh = fs.Sheet(7.20, 11.65, "main_figure")
    layout(sh, app, [("Kuramochi + olaparib, 10x (França 2024, GSE247688)", None), ("naive C -> acute 9 days (P) at 10 / 320 µM", None),
                     ("naive C -> adapted by escalation (A) at 10 / 320 µM", None), ("2 replicate pools (R1, R2); embedding: R1", None),
                     ("shown: C -> P320, pool R1", fs.TGT), ("P vs A = treatment history at matched dose", None)],
           ["MKI67", "TOP2A", "VIM", "FN1", "TGFBI", "COL1A1", "IFI27", "ISG15", "IFITM1", "CDKN1A", "GDF15", "CD44", "CD24"], ["IFI27", "VIM", "MKI67"],
           "score_INTERFERON_ALPHA_RESPONSE", ("source", "all"),
           ["E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS_V1", "INTERFERON_ALPHA_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB",
            "EPITHELIAL_MESENCHYMAL_TRANSITION", "HYPOXIA", "OXIDATIVE_PHOSPHORYLATION", "P53_PATHWAY"],
           [(f"ku_C_{c}_{r}", sd, "all", f"{c} {r} {'naive' if sd == 'source' else 'tgt'}") for c in ("T320.P", "T10.A") for r in ("R1", "R2") for sd in ("source", "target")],
           ["INTERFERON_ALPHA_RESPONSE", "E2F_TARGETS"], K, L)
    fw.finish(sh, app, CAP["franca_acute"], INT["franca_acute"], {"units": app.cells.job.unique().tolist()})
    fw.qc_figure(app)


# ------------------------------------------------------------------------------------------------------- Watermelon
def watermelon():
    order = ["0", "3_rep1", "7_rep1", "14_rep1_high", "14_rep1_med", "14_rep1_low", "3_rep2", "7_rep2", "14_rep2_high", "14_rep2_med", "14_rep2_low"]
    app = fw.App("watermelon", "wm_d7_d14_rep1", states=["G1", "S", "G2M"], cond_order=order, cond_label="sample (day, replicate, mCherry gate)", state_label="cell-cycle phase")
    app.scol = {"G1": "#9DBBD6", "S": "#C9A54B", "G2M": fs.REJECT}

    def K(sh, app, box):
        x0, y0, x1, y1 = box
        sh.panel("k", x0, y0, x1, y1, "Division history (FACS, not used in fitting): day-14 cells retained")
        g = fw.tsv(PIL / "d14_gates.tsv"); g = g[g.method == COT]
        ax = sh.ax(x0 + 0.45, y0 + 0.45, 1.30, y1 - y0 - 0.80); fs.tidy(ax)
        for k, rep in enumerate(("rep1", "rep2")):
            r = g[g.job == f"wm_d7_d14_{rep}"].set_index("gate").reindex(["14_high", "14_med", "14_low"])
            ax.plot(range(3), r.retained, color=fw.PAL[k], marker="o" if k == 0 else "s", ms=3, lw=1.0)
            ax.text(0.05, 0.30 - k * 0.12, rep, color=fw.PAL[k], transform=ax.transAxes, fontsize=4.8, va="top")
        ax.set_xticks(range(3)); ax.set_xticklabels(["high\n(few div.)", "med", "low\n(cycling)"], fontsize=4.8); ax.set_ylim(0, 1.05); ax.set_ylabel("retained")
        cl = fw.tsv(PIL / "clones.tsv"); cl = cl[cl.method == COT]
        a2 = sh.ax(x0 + 2.20, y0 + 0.45, 1.15, y1 - y0 - 0.80); fs.tidy(a2)
        a2.bar(range(len(cl)), np.maximum(cl.sister_enrichment_median.fillna(1e-3), 1e-3), 0.6, color=fs.REJECT); a2.set_yscale("log"); a2.axhline(1, **fs.REF_KW)
        a2.set_xticks(range(len(cl))); a2.set_xticklabels([j.replace("wm_", "") for j in cl.job], rotation=60, ha="right", fontsize=4.4)
        a2.set_ylabel("sister enrichment (median)"); a2.set_ylim(1e-3, 10)
        app.save_table("k_d14_gates", g); app.save_table("k_clones", cl)

    def L(sh, app, box):
        temporal(sh, app, box, ["E2F_TARGETS", "G2M_CHECKPOINT", "REACTIVE_OXYGEN_SPECIES_PATHWAY", "EPITHELIAL_MESENCHYMAL_TRANSITION", "INTERFERON_ALPHA_RESPONSE"],
                 order, title="Programme scores across samples (days 0 / 3 / 7 / 14; replicates; gates)")

    sh = fs.Sheet(7.20, 11.65, "main_figure")
    layout(sh, app, [("PC9 (EGFR-mut. LUAD) + osimertinib 300 nM (Oren 2021)", None), ("days 0 / 3 / 7 / 14; 2 treated replicates", None),
                     ("day 14 FACS-sorted by H2B-mCherry dilution", None), ("expressed lineage barcodes (63% of cells)", None),
                     ("shown: d7 -> d14, replicate 1", fs.TGT), ("barcodes / mCherry never used in fitting", None)],
           ["MKI67", "TOP2A", "CCNB1", "PCNA", "NQO1", "TXNRD1", "GPX2", "AKR1C1", "CDKN1A", "VIM", "SQSTM1", "EGFR"], ["MKI67", "NQO1", "VIM"], "score_E2F_TARGETS",
           ("target", "all"), ["E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS_V1", "REACTIVE_OXYGEN_SPECIES_PATHWAY", "OXIDATIVE_PHOSPHORYLATION", "HYPOXIA",
                               "EPITHELIAL_MESENCHYMAL_TRANSITION", "INTERFERON_ALPHA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "P53_PATHWAY"],
           [(f"wm_{p}_{r}", sd, "all", f"{p.replace('_', '>')} {r} {sd[0].upper()}") for p in ("d3_d7", "d7_d14") for r in ("rep1", "rep2") for sd in ("source", "target")],
           ["E2F_TARGETS", "REACTIVE_OXYGEN_SPECIES_PATHWAY"], K, L)
    fw.finish(sh, app, CAP["watermelon"], INT["watermelon"], {"units": app.cells.job.unique().tolist()})
    fw.qc_figure(app)


from fw_text import CAP, INT  # noqa: E402

if __name__ == "__main__":
    fs.apply()
    for a in sys.argv[1:]:
        globals()[a]()

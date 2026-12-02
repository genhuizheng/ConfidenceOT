"""Framework figure | sciPlex2 Nutlin-3a (ConfidenceOT-UOT only).   python fw_sciplex2.py"""
from __future__ import annotations

import numpy as np
import pandas as pd

import fw_common as fw
from common import AN, fs

A_ = AN / "figA_sciplex2"


def validation(sh, app, box):
    x0, y0, x1, y1 = box
    sh.panel("k", x0, y0, x1, y1, "Replicate wells: cycling and rejected share")
    w = fw.tsv(A_ / "wells.tsv"); out = []
    for k, (col, lab) in enumerate((("cycling_share", "cycling share per well"), ("rejected_share", "rejected share per well"))):
        ax = sh.ax(x0 + 0.45 + k * 1.70, y0 + 0.40, 1.30, y1 - y0 - 0.75); fs.tidy(ax)
        for drug, c in (("Nutlin", fs.INK), ("Dex", fs.NEUTRAL)):
            for side, mk in (("vehicle", "o"), ("treated", "s")):
                v = w[(w.drug == drug) & (w.side == side)]
                x = np.log10(v.dose)
                ax.scatter(x + (0.04 if side == "treated" else -0.04), v[col], s=5, marker=mk, color=c if side == "treated" else fs.SRC, lw=0)
            out.append(w[w.drug == drug])
        ax.set_xticks(np.log10([0.1, 1, 10, 100])); ax.set_xticklabels(["0.1", "1", "10", "100"]); ax.set_xlabel("dose (µM)")
        ax.set_ylabel(lab); ax.set_ylim(0, 1.02)
        if k == 0:
            ax.text(0.02, 0.98, "■ Nutlin treated  ■ Dex treated  ● vehicle", transform=ax.transAxes, va="top", fontsize=4.8)
    app.save_table("k_wells", pd.concat(out))


def contribution(sh, app, box):
    x0, y0, x1, y1 = box
    sh.panel("l", x0, y0, x1, y1, "Cross-phase mass vs coverage (CoT-UOT)")
    t = fw.tsv(A_ / "transport.tsv"); d = fw.tsv(A_ / "design.tsv")
    t = t[(t.drug == "Nutlin") & (t.method == "ConfidenceOT-UOT")].sort_values("dose")
    ax = sh.ax(x0 + 0.45, y0 + 0.40, 1.45, y1 - y0 - 0.75); fs.tidy(ax)
    x = np.log10(t.dose)
    ax.plot(x, t.cyc_to_noncyc, color=fs.REJECT, marker="o", ms=3, lw=1.0, label="cycling vehicle mass to non-cycling treated")
    nd = d[d.drug == "Nutlin"].set_index("dose").reindex(t.dose)
    ax.plot(x, 1 - nd.treated_cycling.to_numpy(), color=fs.RULE, ls="--", lw=0.8, label="non-cycling share of treated cells")
    ax.plot(x, t.cycling_vehicle_retained, color=fs.RETAIN, marker="s", ms=3, lw=1.0, label="cycling vehicle cells retained")
    ax.set_xticks(np.log10([0.1, 1, 10, 100])); ax.set_xticklabels(["0.1", "1", "10", "100"]); ax.set_xlabel("Nutlin-3a (µM)"); ax.set_ylim(0, 1.05)
    ax.legend(fontsize=4.6, loc="lower left", bbox_to_anchor=(1.02, 0.0), handlelength=1.2)
    app.save_table("l_cross_phase_coverage", t)


def main():
    fs.apply()
    app = fw.App("sciplex2", "sciplex2_Nutlin_10", states=["G1", "S", "G2M"], cond_order=["0", "5", "10", "50"],
                 cond_label="dose (µM; 0 = vehicle)", state_label="cell-cycle phase (Tirosh lists)")
    app.scol = {"G1": "#9DBBD6", "S": "#C9A54B", "G2M": fs.REJECT}
    app.ccol = {"0": fs.SRC, "5": "#E0B98A", "10": fs.TGT, "50": "#6B3D12"}
    sh = fs.Sheet(7.20, 11.65, "main_figure")
    fw.design(sh, app, (0.00, 9.25, 2.20, 11.65), [("A549 lung adenocarcinoma, 24 h (sci-Plex2)", None), ("vehicle: 1,002 cells, 6 wells", fs.SRC),
              ("Nutlin-3a 5 / 10 / 50 µM: 829 / 1,096 / 410 cells,", fs.TGT), ("6 wells each", fs.TGT), ("OT unit = vehicle -> one dose", None),
              ("dose is concentration, not time", None), ("control drug: Dex (panel k)", None)])
    fw.umap_views(sh, app, (2.25, 9.25, 7.20, 11.65))
    fw.links_panel(sh, app, (0.00, 6.80, 2.40, 9.15))
    fw.composition(sh, app, (2.45, 6.80, 4.30, 9.15), title="Phase composition by dose")
    fw.retain_reject(sh, app, (4.35, 6.80, 7.20, 9.15))
    fw.transition_heatmap(sh, app, (0.00, 4.40, 2.90, 6.70))
    fw.markers(sh, app, (2.95, 4.40, 7.20, 6.70), ["CDKN1A", "MDM2", "TP53I3", "FDXR", "GDF15", "MKI67", "TOP2A", "CCNB1", "PCNA", "MCM2"],
               feature_genes=["CDKN1A", "MKI67", "MDM2"], score="score_P53_PATHWAY")
    fw.volcano(sh, app, (0.00, 2.10, 2.40, 4.30), side="target")
    sets = ["E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS_V1", "P53_PATHWAY", "APOPTOSIS", "UNFOLDED_PROTEIN_RESPONSE", "REACTIVE_OXYGEN_SPECIES_PATHWAY",
            "HYPOXIA", "TNFA_SIGNALING_VIA_NFKB", "INTERFERON_ALPHA_RESPONSE", "OXIDATIVE_PHOSPHORYLATION", "MTORC1_SIGNALING"]
    contr = [(f"sciplex2_Nutlin_{d}", s, "all", f"{'veh.' if s == 'source' else 'treat.'} {d} µM") for s in ("source", "target") for d in (5, 10, 50)]
    fw.gsea_dots(sh, app, (2.45, 2.10, 4.75, 4.30), sets, contr)
    fw.delta_panel(sh, app, (4.80, 2.10, 7.20, 4.30), ["P53_PATHWAY", "E2F_TARGETS"])
    validation(sh, app, (0.00, 0.00, 3.55, 2.00)); contribution(sh, app, (3.60, 0.00, 7.20, 2.00))
    cap = (D / "captions.md") if False else None
    caption = """
**sciPlex2 Nutlin-3a, ConfidenceOT-UOT.**
- **a** Design. A549, 24 h, vehicle vs Nutlin-3a 5 / 10 / 50 µM, hashed wells. One OT unit per dose.
- **b** One fixed joint UMAP (log1p, 2,000 HVG, PCA 50, UMAP; display only) of vehicle and treated cells, coloured by:
  - cell-cycle phase;
  - dose;
  - the CoT-UOT gate of the 10 µM unit.
- **c** The 150 largest CoT-UOT couplings (10 µM) and the 8 largest phase-to-phase flows. Inferred correspondence, not ancestry.
- **d** Phase composition by dose.
- **e** Retained / rejected cells per phase, source and target. Shown: % rejected within the phase and E = P(reject | phase) / P(reject).
- **f** Phase transition matrix T_ab: retained-to-retained mass from phase a to b, over a's outgoing mass. Row labels give retained / all cells.
- **g** p53-target and cycling genes per phase and side; feature UMAPs for CDKN1A, MKI67, MDM2 and the hallmark p53 score.
- **h** Treated-side DEG, rejected vs retained (cell-level Wilcoxon, BH).
- **i** Hallmark GSEA of the rejected-vs-retained ranking on both sides and all three doses. Selected sets; all sets in source_data.
- **j** OT-weighted change of the p53 and E2F scores between each retained vehicle cell and its matched treated cells.
- **k** Replicate wells: cycling share and rejected share per well vs dose (Nutlin, Dex).
- **l** Mass of cycling vehicle cells sent to non-cycling treated cells (denominator: their transported mass), against coverage (cycling vehicle cells retained) and the non-cycling share of treated cells.
"""
    interp = """
**Question.** Does Nutlin-3a remove proliferating states and create p53-arrested states, and which correspondences are not supported?

- **Cell states.** Treated cells lose S / G2M phases and gain CDKN1A / MDM2 / TP53I3 expression with dose.
- **Retained / rejected.** Vehicle cells without a treated counterpart are the cycling ones (E2F / G2M up). Treated cells without a vehicle counterpart are p53-high and mostly G1.
- **Correspondence.** Retained vehicle cells map onto treated cells with higher p53 and lower E2F scores (j).
- **Coverage.** At 10 µM only 32% of cycling vehicle cells are retained. The cross-phase mass is 0.60, about the non-cycling share of the treated population.

**Validation.**
- Replicate wells and dose structure.
- Drug mechanism (MDM2 inhibition → p53 → p21).
- Dex control: the cycling share falls without rejection, so the gate is not a proliferation detector.
- No cell-level ground truth of origin exists.

**Limitations.**
- Phase is inferred from RNA, and a lower cycling share is not cell death.
- Many non-cycling vehicle cells are also rejected at 10 µM.
- The high doses have few cells.
"""
    from fw_text import COMMON
    fw.finish(sh, app, caption + COMMON, interp, {"units": ["sciplex2_Nutlin_5", "sciplex2_Nutlin_10", "sciplex2_Nutlin_50"],
                                         "replicates": "6 hashed wells per condition; cell-level DEG is exploratory (no pseudobulk)"})
    fw.qc_figure(app)


if __name__ == "__main__":
    main()

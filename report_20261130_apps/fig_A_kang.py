"""Figure A | Kang PBMC IFN-beta: does OT keep cell identity under stimulation, and where does it withhold matches?

    python -I fig_A_kang.py
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import APP, BEST, CFG_COL, CFG_NAME, LOGCPM, RES, fs, gl, sch_frame, tsv, write_data, write_text

NAME = "FigureA_Kang"
TYPES = ["CD4 T cells", "CD8 T cells", "NK cells", "B cells", "CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells", "Megakaryocytes"]
SHORT = {"CD4 T cells": "CD4 T", "CD8 T cells": "CD8 T", "NK cells": "NK", "B cells": "B", "CD14+ Monocytes": "CD14+ mono",
         "FCGR3A+ Monocytes": "FCGR3A+ mono", "Dendritic cells": "DC", "Megakaryocytes": "Mk"}
OFF = {"CD4 T cells": (-0.006, 0.004, "right"), "CD8 T cells": (-0.006, -0.009, "right"), "NK cells": (0.010, -0.004, "left")}
TCOL = dict(zip(TYPES, ["#5B8DB8", "#7A9E9F", "#6C6FA8", "#7FB07F", "#D08770", "#C9A54B", "#B07AA1", "#8F8F5A"]))


def load():
    g = tsv(RES / "kang/gates.tsv"); g = g[g.method == "M4-E"]
    gd = g[g.unit_id.str.contains("donor")].copy(); gd["donor"] = gd.unit_id.str.replace("Kang_ctrl_to_stim_donor", "")
    c = tsv(RES / "kang/coupling.tsv"); c = c[(c.method == "M4-E") & (c.config == BEST) & c.unit_id.str.contains("donor")]
    full = []
    for u, h in c.groupby("unit_id"):
        M = h.pivot_table(index="source_label", columns="target_label", values="p_target_given_source").reindex(index=TYPES, columns=TYPES).fillna(0.0)
        full.append(M.stack().rename("p").reset_index().assign(unit_id=u))
    cm = pd.concat(full).groupby(["source_label", "target_label"]).p.median().unstack().reindex(index=TYPES, columns=TYPES)
    ifn = tsv(RES / "kang/ifn_shift.tsv"); ifn = ifn[(ifn.method == "M4-E") & ifn.unit_id.str.contains("donor")]
    sl = tsv(RES / "kang/same_label.tsv"); sl = sl[(sl.method == "M4-E") & sl.unit_id.str.contains("donor")]
    tr = tsv(APP / "kang_pilot/score/truth.tsv"); tr = tr[tr.method == "M4-E"]
    fl = tsv(RES / "m4e_flags.tsv"); fl = fl[fl.dataset == "kang"]
    return gd, cm, ifn, sl, tr, fl


def panel_a(sh, gd):
    sh.panel("a", 0.0, 3.20, 3.45, 6.00, "Design (schematic) and cells per type")
    ax = sh.ax(0.05, 3.45, 1.55, 2.10); ax.set_xlim(0, 1.55); ax.set_ylim(0, 2.0); fs.blank(ax); sch_frame(ax)
    gl.label(ax, 0.78, 1.82, "PBMC, 8 donors", size=fs.FS_ANNOT)
    for x, col, lab in ((0.35, fs.SRC, "control"), (1.20, fs.TGT, "IFN-β 6 h")):
        gl.cell_cluster(ax, x, 1.25, col, n=6, r=0.075, spread=0.17, seed=3)
        gl.label(ax, x, 0.86, lab, color=col, size=fs.FS_ANNOT)
    gl.arrow(ax, 0.62, 1.25, 0.92, 1.25)
    gl.label(ax, 0.35, 0.62, "Source", color=fs.SRC, size=fs.FS_ANNOT, weight="bold")
    gl.label(ax, 1.20, 0.62, "Target", color=fs.TGT, size=fs.FS_ANNOT, weight="bold")
    gl.label(ax, 0.78, 0.30, "one OT unit per donor\nsame donor on both sides", size=fs.FS_SMALL)
    a2 = sh.ax(2.35, 3.75, 1.00, 1.85); fs.tidy(a2)
    n = gd[gd.label != "ALL"].groupby(["label", "side"]).cells.sum().unstack().reindex(TYPES)
    y = np.arange(len(TYPES))
    a2.barh(y + 0.19, n.source, 0.36, color=fs.SRC, label="control (Source)")
    a2.barh(y - 0.19, n.target, 0.36, color=fs.TGT, label="IFN-β (Target)")
    a2.set_yticks(y); a2.set_yticklabels([SHORT[t] for t in TYPES]); a2.invert_yaxis()
    a2.set_xlabel("cells (8 donors)"); a2.set_xticks([0, 2500, 5000]); a2.set_xticklabels(["0", "2.5k", "5k"])
    a2.legend(loc="lower right", fontsize=fs.FS_SMALL, handlelength=0.8, borderaxespad=0.1)
    return n


def panel_b(sh, cm):
    sh.panel("b", 3.50, 3.20, 7.20, 6.00, "Retained coupling, P(Target type | Source type), donor median")
    ax = sh.ax(4.55, 3.95, 1.70, 1.70)
    im = ax.imshow(cm.to_numpy(), cmap="Greys", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(TYPES))); ax.set_xticklabels([SHORT[t] for t in TYPES], rotation=45, ha="right")
    ax.set_yticks(range(len(TYPES))); ax.set_yticklabels([SHORT[t] for t in TYPES])
    ax.set_xlabel("Target type (IFN-β)"); ax.set_ylabel("Source type (control)")
    for i in range(len(TYPES)):
        v = cm.iat[i, i]
        ax.text(i, i, f"{v:.2f}", ha="center", va="center", fontsize=fs.FS_SMALL, color="white" if v > 0.55 else fs.INK)
    cax = sh.ax(6.40, 4.20, 0.08, 1.20); cb = sh.fig.colorbar(im, cax=cax); cb.set_ticks([0, 0.5, 1]); cb.outline.set_linewidth(0.5)
    cb.set_label("fraction of the source type's\nretained mass", fontsize=fs.FS_SMALL)


def panel_c(sh, gd):
    sh.panel("c", 0.0, 0.0, 2.95, 3.10, "Rejected fraction by cell type")
    ax = sh.ax(0.45, 0.62, 2.40, 2.05); fs.tidy(ax)
    d = gd[(gd.config == BEST) & (gd.label != "ALL")]
    for k, t in enumerate(TYPES):
        for side, dx, col in (("source", -0.17, fs.SRC), ("target", 0.17, fs.TGT)):
            v = d[(d.label == t) & (d.side == side)].rejected_share.to_numpy()
            ax.scatter(k + dx + np.linspace(-0.05, 0.05, len(v)), v, s=7, color=col, lw=0, alpha=0.85, zorder=3)
            ax.plot([k + dx - 0.12, k + dx + 0.12], [np.median(v)] * 2, color=fs.INK, lw=1.0, zorder=4)
    ax.set_xticks(range(len(TYPES))); ax.set_xticklabels([SHORT[t] for t in TYPES], rotation=45, ha="right")
    ax.set_ylabel("rejected fraction of the type's cells"); ax.set_ylim(-0.02, 0.62); ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.scatter([], [], s=7, color=fs.SRC, label="Source (control)"); ax.scatter([], [], s=7, color=fs.TGT, label="Target (IFN-β)")
    ax.legend(loc="upper left", fontsize=fs.FS_SMALL, handletextpad=0.2)


def panel_d(sh, gd, ifn):
    sh.panel("d", 3.00, 0.0, 5.20, 3.10, "Rejection vs IFN response (weak)")
    ax = sh.ax(3.45, 0.62, 1.65, 2.05); fs.tidy(ax)
    rej = gd[(gd.config == BEST) & (gd.side == "source") & (gd.label != "ALL")].groupby("label").rejected_share.median()
    sh_ = ifn[ifn.config == BEST].groupby("source_cell_type").mean_shift.median()
    t = pd.DataFrame({"rej": rej, "ifn": sh_}).reindex(TYPES)
    for ty, r in t.iterrows():
        ax.scatter(r.ifn, r.rej, s=26, color=TCOL[ty], lw=0.4, ec="white", zorder=3)
        dx, dy, ha = OFF.get(ty, (0.008, 0.002, "left"))
        ax.text(r.ifn + dx, r.rej + dy, SHORT[ty], fontsize=fs.FS_SMALL, va="bottom", ha=ha)
    rho = spearmanr(t.ifn, t.rej).correlation
    ax.set_xlabel("IFN-α/γ score shift of matched cells\n(donor median)"); ax.set_ylabel("Source rejected fraction (donor median)")
    ax.set_xlim(0.17, 0.62); ax.set_ylim(-0.005, 0.12)
    ax.text(0.03, 0.97, f"Spearman ρ = {rho:.2f}, 8 types", transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
    return t.reset_index().rename(columns={"index": "cell_type"}), rho


def panel_e(sh, tr):
    sh.panel("e", 5.25, 0.0, 7.20, 3.10, "Control: one type removed from one side")
    ax = sh.ax(5.72, 0.62, 1.40, 2.05); fs.tidy(ax)
    rows = [("B cells only in\ncontrol (Source)", tr[tr.unit == "K1_noB_in_stim"].iloc[0]),
            ("FCGR3A+ mono only\nin IFN-β (Target)", tr[tr.unit == "K2_noFCGR3A_in_ctrl"].iloc[0])]
    for k, (lab, r) in enumerate(rows):
        ax.bar(k - 0.18, r.rejected_share_one_sided, 0.34, color=fs.REJECT)
        ax.bar(k + 0.18, r.rejected_share_rest, 0.34, color=fs.NEUTRAL)
        ax.text(k, max(r.rejected_share_one_sided, r.rejected_share_rest) + 0.04, f"AUROC {r.auroc_rejection_score:.2f}", ha="center", fontsize=fs.FS_SMALL)
    ax.set_xticks([0, 1]); ax.set_xticklabels([x for x, _ in rows], fontsize=fs.FS_SMALL)
    ax.set_ylabel("rejected fraction"); ax.set_ylim(0, 0.75); ax.set_yticks([0, 0.25, 0.5, 0.75])
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=fs.REJECT, label="removed type (no counterpart)"), Patch(color=fs.NEUTRAL, label="all other cells, same side")],
              loc="upper right", fontsize=fs.FS_SMALL, bbox_to_anchor=(1.02, 1.10), handlelength=0.8)
    return pd.DataFrame([{"control": u.replace("\n", " "), "side": r.one_sided_side, "removed_type": r.one_sided_label, "removed_cells": int(r.cells),
                          "rejected_removed": r.rejected_share_one_sided, "rejected_rest": r.rejected_share_rest, "precision": r.precision,
                          "recall": r.recall, "auroc": r.auroc_rejection_score} for u, r in rows])


def main():
    fs.apply()
    gd, cm, ifn, sl, tr, fl = load()
    sh = fs.Sheet(7.20, 6.00, NAME)
    n = panel_a(sh, gd); panel_b(sh, cm); panel_c(sh, gd); t, rho = panel_d(sh, gd, ifn); e = panel_e(sh, tr)
    sh.save(fs_out())
    slb = sl[sl.config == BEST]
    write_data(NAME, {"a_cells_per_type": n.reset_index(), "b_coupling_donor_median": cm.reset_index(),
                      "c_rejected_by_type": gd[(gd.config == BEST)][["unit_id", "donor", "side", "label", "cells", "rejected_share"]],
                      "d_rejection_vs_ifn": t, "e_one_sided_controls": e, "same_label": sl[["unit_id", "config", "same_label_mass", "independent_expectation"]],
                      "calibration_flags": fl})
    allrej = gd[(gd.config == BEST) & (gd.label == "ALL")].groupby("side").rejected_share.median()
    print("same-type mass best", slb.same_label_mass.min(), slb.same_label_mass.max(), "expected", slb.independent_expectation.min(), slb.independent_expectation.max())
    print("diag", cm.values.diagonal().round(2), "rho", rho, "all rej median", allrej.to_dict())
    texts(cm, slb, rho, allrej, e, fl)


def fs_out():
    from common import OUT
    return OUT


def texts(cm, slb, rho, allrej, e, fl):
    nvalid = int((fl[fl.config.str.startswith("ranknm")].calibration_m4e_inference_valid.astype(str).str.lower() == "true").sum()) if "config" in fl else None
    diag = {SHORT[t]: cm.at[t, t] for t in TYPES}
    cap = f"""# Figure A | Kang PBMC: OT keeps cell identity under IFN-β stimulation, rejects few cells, and rejects cells whose counterpart was removed

Data: Kang et al. 2018 (GSE96583, batch 2), PBMCs of 8 donors, control and IFN-β 6 h, 12,315 / 12,358 singlets with
the authors' cell-type labels. Cell types are labels from expression and are never an OT input. ConfidenceOT: unbalanced
OT with a per-cell keep / reject gate (M4-E), best preprocessing `ranknm256-midrank|none|scale|cos|pca50`, frozen
calibration v3 (within-sample split null, acceptance 0.99). One OT unit per donor: Source = that donor's control cells,
Target = the same donor's IFN-β cells (all cells; no cap needed). The coupling is a correspondence between cells of two
samples; it is not ancestry.

**a**, Left, schematic of the design. Right, cells per type and condition, summed over the 8 donor units (data).

**b**, Coupling of the retained x retained block, row-normalised: for each control type, the fraction of its retained mass
that goes to each IFN-β type; median over the 8 donors. Diagonal values printed: CD4 T {diag['CD4 T']:.2f},
CD14+ monocytes {diag['CD14+ mono']:.2f}, NK {diag['NK']:.2f}, B {diag['B']:.2f}, FCGR3A+ monocytes {diag['FCGR3A+ mono']:.2f},
DC {diag['DC']:.2f}; CD8 T ({diag['CD8 T']:.2f}) and megakaryocytes ({diag['Mk']:.2f}) send most of their retained mass to CD4 T
cells, so for these two types the coupling does not resolve the labelled type. Over all types, the share of retained mass between
equal types is {slb.same_label_mass.min():.2f}-{slb.same_label_mass.max():.2f} per donor against
{slb.independent_expectation.min():.2f}-{slb.independent_expectation.max():.2f} expected under independence (`same_label.tsv`).
Independence is the weakest null. A plain 1-nearest-neighbour match in the OT's own coordinates (rebuilt exactly,
checked against each run's cost) keeps the type for 0.72-0.94 of retained control cells, above the coupling's
retained block in every unit (post hoc, `results/app_search_20261117/posthoc_20261130/knn_identity.tsv`). Identity
preservation is a property of the geometry, not evidence for OT.

**c**, Rejected fraction of each type's cells, per donor (dots) and median (bar), on the Source side (control cells with no
credible IFN-β counterpart) and the Target side (IFN-β cells with no credible control counterpart). Denominator: that
donor's cells of that type on that side. Overall donor median: Source {allrej['source']:.3f}, Target {allrej['target']:.3f}.
Rejection is low everywhere and highest in CD14+ monocytes on the Source side. Small types (DC, Mk: 203 / 122 control
cells over 8 donors) give noisy per-donor values. Within each quartile of sequencing depth the monocytes stay above the
lymphoid cells (CD14+ 0.08-0.17, FCGR3A+ 0.04-0.29, CD4 T 0.00-0.06; donor medians; post hoc,
`posthoc_20261130/depth_stratified_contrasts.tsv`), so the pattern is not a depth artefact.

**d**, Source rejected fraction (donor median) against the IFN-α/γ hallmark score shift of matched cells (coupling-weighted
mean over each control cell's retained IFN-β partners minus its own score; donor median of the type mean). The two
monocyte types have both the largest shifts and the most rejection, but the association across types is weak
(Spearman ρ = {rho:.2f}, 8 types): dendritic cells have a large shift and are not rejected, megakaryocytes are rejected
with a small shift. The shift is computed from the same RNA; this is an association, not a cause.

**e**, Known-truth control on the same data (local pilot, pooled donors, 3,000 cells per side, best preprocessing): one
type is removed from one side, so its cells on the other side have no counterpart. Bars: rejected fraction of the removed
type's cells and of all other cells on that side; AUROC of the gate's rejection score for the removed type.
B cells kept only in control: {e.rejected_removed[0]:.2f} vs {e.rejected_rest[0]:.2f}, AUROC {e.auroc[0]:.2f}
(precision {e.precision[0]:.2f}, recall {e.recall[0]:.2f}). FCGR3A+ monocytes kept only in IFN-β: {e.rejected_removed[1]:.2f} vs
{e.rejected_rest[1]:.2f}, AUROC {e.auroc[1]:.2f}. Constructed controls test the gate, not the biology.

Calibration: M4-E inference valid in 8 of 9 units with best preprocessing (the pooled unit is flagged; all 8 donor units
are valid); every fit converged. logCPM only is not shown: its rejection follows sequencing depth (Kang depth AUROC 0.82 vs
0.56) and its calibration is valid in 2 of 9 units (`tacc_ot_20261123/RESULTS_SUMMARY.md`).
What the figure cannot show: which cells are true IFN-β descendants of which control cells (cells are different
individuals); rejection is not cell death or loss of a population.
"""
    src = """# Figure A sources

| Panel | File (repo-relative) | Rows / metric |
|---|---|---|
| a | `results/app_search_20261117/tacc_ot_20261123/kang/gates.tsv` | `cells`, donor units, M4-E, best, label != ALL, summed over donors |
| b | `.../kang/coupling.tsv` | `p_target_given_source`, donor units, M4-E, best; missing pairs = 0; median over donors |
| b text | `.../kang/same_label.tsv` | `same_label_mass`, `independent_expectation` |
| c | `.../kang/gates.tsv` | `rejected_share` per donor x side x label |
| d | `.../kang/gates.tsv`, `.../kang/ifn_shift.tsv` | source `rejected_share` and `mean_shift`, donor medians |
| e | `results/app_search_20261117/kang_pilot/score/truth.tsv` | M4-E rows K1_noB_in_stim, K2_noFCGR3A_in_ctrl |
| flags | `.../tacc_ot_20261123/m4e_flags.tsv` | `calibration_m4e_inference_valid` |

Scoring code: `lineage_validation/app_search_20261117/09_score_apps.py` (TACC job 1164902); pilot `04_score_pilot.py`.
Plotted values: `out/FigureA_Kang/data/*.tsv`.
"""
    notes = {
        "a": {"title": "Design and cells per type", "compared": "Control (Source) and IFN-β (Target) cells of the same donor.",
              "observe": "Every type is present on both sides in similar numbers.", "meaning": "A natural negative control: no population is gained or lost."},
        "b": {"title": "Coupling keeps cell identity", "compared": "Where each control type's retained mass goes.",
              "observe": "Most types keep most of their mass on the diagonal; CD8 T and Mk go mostly to CD4 T.",
              "meaning": "OT matches control cells to IFN-β cells of the same type, except where types are close."},
        "c": {"title": "Rejection is low, highest in CD14+ monocytes", "compared": "Rejected fraction per type and side, 8 donors.",
              "observe": "Lymphoid cells are almost never rejected; monocytes most.", "meaning": "Rejection does not mark a missing population here."},
        "d": {"title": "Rejection vs IFN response: weak", "compared": "Source rejection vs IFN score shift of matched cells.",
              "observe": f"Monocytes lead on both; across types the association is weak (ρ = {rho:.2f}); DC and Mk do not fit.",
              "meaning": "Rejection is not a readout of IFN response strength."},
        "e": {"title": "Known-truth control", "compared": "Rejected fraction when one type is removed from one side.",
              "observe": "Cells without a counterpart are rejected 5-10x more often.", "meaning": "The gate detects missing counterparts when they exist."},
    }
    write_text(NAME, cap, src, notes)


if __name__ == "__main__":
    main()

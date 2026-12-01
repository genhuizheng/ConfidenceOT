"""Figure B | LARRY in vitro: does the day-2 OT coupling carry clonal fate, and does it find the actual relatives?

    python fig_B_larry.py
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib.patches import Patch

from common import BEST, CFG_COL, CFG_NAME, LARRY, LOGCPM, OUT, fs, gl, sch_frame, tsv, write_data, write_text

NAME = "FigureB_LARRY"
UNITS = ["LARRY_LSK_d2_to_d4", "LARRY_LSK_d2_to_d6", "LARRY_LK_d2_to_d4", "LARRY_LK_d2_to_d6"]
ONEU = ["LSK d4", "LSK d6", "LK d4", "LK d6"]
SHORTU = ["LSK\nd4", "LSK\nd6", "LK\nd4", "LK\nd6"]
ULAB = {"LARRY_LSK_d2_to_d4": "LSK\nd2→d4", "LARRY_LSK_d2_to_d6": "LSK\nd2→d6", "LARRY_LK_d2_to_d4": "LK\nd2→d4", "LARRY_LK_d2_to_d6": "LK\nd2→d6"}
TYPES = ["Undifferentiated", "Neutrophil", "Monocyte", "Baso", "Mast", "Meg", "Other"]
TCOL = dict(zip(TYPES, ["#C9CDD1", "#D08770", "#5B8DB8", "#B07AA1", "#C9A54B", "#7FB07F", "#8F8F5A"]))
NEU, MONO = "#D08770", "#5B8DB8"
# PRESCIENT (Yeo et al. 2021, Fig. 2f-g; PMC8163769): Neu vs Mono fate-bias AUROC on Weinreb in vitro, own clone split
PRESCIENT = (0.692, 0.725, 0.771)


def load():
    g = tsv(LARRY / "gates.tsv"); g = g[g.method == "M4-E"]
    gt = tsv(LARRY / "gates_by_type.tsv"); gt = gt[(gt.method == "M4-E") & (gt.config == BEST)]
    cm = tsv(LARRY / "clone_mass.tsv"); cm = cm[cm.method == "M4-E"]
    fa = tsv(LARRY / "fate.tsv"); fa = fa[fa.method == "M4-E"]
    pc = tsv(LARRY / "per_cell.tsv.gz"); pc = pc[pc.method == "M4-E"]
    import glob, os
    fl = []
    for f in glob.glob(str(LARRY / "pair_metrics/rows/*/*/*/pair_metrics.csv")):
        p = f.replace(os.sep, "/").split("/")
        cfg = {"ranknm256-midrank__none__scale__cos__pca50": BEST, "logcpm__none__noscale__sqeuc__pca30": LOGCPM}.get(p[-2])
        if cfg:
            t = pd.read_csv(f); t = t[t.method == "M4-E"]
            fl.append({"unit_id": p[-4], "config": cfg, "valid": str(t.calibration_m4e_inference_valid.iloc[0]).lower() == "true"})
    fl = pd.DataFrame(fl)
    return g, gt, cm, fa, pc, fl


def is_valid(fl, u, c):
    r = fl[(fl.unit_id == u) & (fl.config == c)]
    return bool(r.valid.iloc[0]) if len(r) else True


def panel_a(sh, gt):
    sh.panel("a", 0.0, 3.15, 4.30, 6.00, "Design (schematic) and cell types per side")
    ax = sh.ax(0.05, 3.25, 1.95, 2.40); ax.set_xlim(0, 1.95); ax.set_ylim(0, 2.4); fs.blank(ax); sch_frame(ax)
    gl.label(ax, 0.97, 2.22, "barcoded progenitors in culture", size=fs.FS_ANNOT)
    gl.cell_cluster(ax, 0.38, 1.55, fs.SRC, n=4, r=0.07, spread=0.14, seed=2)
    gl.label(ax, 0.38, 1.20, "day 2", color=fs.SRC, size=fs.FS_ANNOT)
    gl.label(ax, 0.38, 1.02, "Source", color=fs.SRC, size=fs.FS_ANNOT, weight="bold")
    for y, lab in ((1.80, "day 4"), (1.25, "day 6")):
        gl.arrow(ax, 0.62, 1.55, 1.10, y)
        gl.cell_cluster(ax, 1.42, y, fs.TGT, n=5, r=0.065, spread=0.15, seed=int(y * 10))
        gl.label(ax, 1.78, y, lab, color=fs.TGT, size=fs.FS_ANNOT)
    gl.label(ax, 1.42, 0.88, "Target", color=fs.TGT, size=fs.FS_ANNOT, weight="bold")
    gl.label(ax, 0.97, 0.52, "LSK and LK populations analysed apart\nclone barcodes never enter the OT", size=fs.FS_SMALL)
    gl.label(ax, 0.97, 0.18, "sister = day-2 cell's clone mate at the target day", size=fs.FS_SMALL)
    a2 = sh.ax(2.80, 3.95, 1.40, 1.70); fs.tidy(a2)
    bars = [("LSK d2", "LARRY_LSK_d2_to_d4", "source"), ("LSK d4", "LARRY_LSK_d2_to_d4", "target"), ("LSK d6", "LARRY_LSK_d2_to_d6", "target"),
            ("LK d2", "LARRY_LK_d2_to_d4", "source"), ("LK d4", "LARRY_LK_d2_to_d4", "target"), ("LK d6", "LARRY_LK_d2_to_d6", "target")]
    rows = []
    for k, (lab, u, side) in enumerate(bars):
        h = gt[(gt.unit_id == u) & (gt.side == side)].copy()
        h["t"] = np.where(h.cell_type.isin(TYPES[:-1]), h.cell_type, "Other")
        v = h.groupby("t").cells.sum().reindex(TYPES).fillna(0); n = v.sum(); left = 0
        for t in TYPES:
            a2.barh(k, v[t] / n, left=left, color=TCOL[t], height=0.72, lw=0); left += v[t] / n
        a2.text(1.02, k, f"{int(n):,}", va="center", fontsize=fs.FS_SMALL)
        rows.append({"bar": lab, "unit": u, "side": side, "cells": int(n), **{t: int(v[t]) for t in TYPES}})
    a2.set_yticks(range(len(bars))); a2.set_yticklabels([b[0] for b in bars]); a2.invert_yaxis()
    a2.set_xlim(0, 1); a2.set_xticks([0, 0.5, 1]); a2.set_xlabel("fraction of cells (n right)")
    a2.legend(handles=[Patch(color=TCOL[t], label=t) for t in TYPES], loc="upper left", bbox_to_anchor=(-0.30, -0.30), ncol=4,
              fontsize=fs.FS_SMALL, handlelength=0.8, columnspacing=0.6)
    return pd.DataFrame(rows)


def panel_b(sh, g, fl):
    sh.panel("b", 4.40, 3.15, 7.20, 6.00, "Rejected fraction (best preprocessing)")
    ax = sh.ax(4.85, 3.70, 2.25, 1.85); fs.tidy(ax)
    d = g[g.config == BEST]
    for k, u in enumerate(UNITS):
        s = d[(d.unit_id == u) & (d.side == "source")].iloc[0]; t = d[(d.unit_id == u) & (d.side == "target")].iloc[0]
        vals = [(s.rejected_with_sisters, fs.SRC, "o"), (s.rejected_without_sisters, fs.SRC, "s"), (t.rejected_share, fs.TGT, "D")]
        for j, (v, col, mk) in enumerate(vals):
            ax.scatter(k + (j - 1) * 0.22, v, s=22, color=col, marker=mk, zorder=3, lw=0.4, ec="white")
        ax.plot([k - 0.22, k], [s.rejected_with_sisters, s.rejected_without_sisters], color=fs.SRC, lw=0.6, zorder=2)
        if not is_valid(fl, u, BEST):
            ax.text(k, 0.98, "†", ha="center", fontsize=fs.FS_ANNOT)
    ax.set_xticks(range(4)); ax.set_xticklabels([ULAB[u] for u in UNITS], fontsize=fs.FS_SMALL)
    ax.set_ylim(0, 1.02); ax.set_yticks([0, 0.5, 1]); ax.set_ylabel("rejected fraction")
    ax.scatter([], [], s=22, color=fs.SRC, marker="o", label="day 2, has sisters"); ax.scatter([], [], s=22, color=fs.SRC, marker="s", label="day 2, no sister")
    ax.scatter([], [], s=22, color=fs.TGT, marker="D", label="target day, all cells")
    ax.legend(loc="lower right", fontsize=fs.FS_SMALL, handletextpad=0.2, borderaxespad=0.1)
    return d[["unit_id", "side", "cells", "rejected_share", "rejected_with_sisters", "rejected_without_sisters"]]


def panel_c(sh, pc, fa):
    u = "LARRY_LK_d2_to_d4"
    sh.panel("c", 0.0, 0.0, 2.55, 3.05, "Fate: predicted vs clonal (LK d2→d4)")
    ax = sh.ax(0.45, 0.48, 1.95, 2.05); fs.tidy(ax)
    h = pc[(pc.unit_id == u) & (pc.config == BEST)].dropna(subset=["true_neu_share", "pred_neu_share"])
    col = np.where(h.true_neu_share > 0.5, NEU, np.where(h.true_neu_share < 0.5, MONO, fs.NEUTRAL))
    ax.scatter(h.pred_neu_share, h.true_neu_share, s=6, c=col, lw=0, alpha=0.75)
    ax.axhline(0.5, **fs.REF_KW)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel("OT-predicted Neu share\n(day-2 cell's coupling to Neu + Mono)"); ax.set_ylabel("clone's Neu share at day 4\n(sisters, Neu + Mono)")
    f = fa[(fa.unit_id == u) & (fa.config == BEST)].iloc[0]
    ax.text(0.03, 0.97, f"{len(h)} day-2 cells, {h.clone.nunique()} clones\nAUROC {f.neumono_auroc:.2f}, Spearman {f.neumono_spearman:.2f}",
            transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
    ax.legend(handles=[Patch(color=NEU, label="Neu-majority clone"), Patch(color=MONO, label="Mono-majority clone")], loc="center left", bbox_to_anchor=(0.0, 0.68),
              fontsize=fs.FS_SMALL, handlelength=0.8, borderaxespad=0.1)
    return h[["cell", "clone", "sisters", "pred_neu_share", "true_neu_share"]]


def panel_d(sh, fa, fl):
    sh.panel("d", 2.65, 0.0, 5.00, 3.05, "Fate-level validation")
    ax = sh.ax(3.10, 0.92, 0.80, 1.65); fs.tidy(ax)
    ax.axhspan(PRESCIENT[0], PRESCIENT[1], color=fs.GUIDE, lw=0, zorder=0)
    ax.axhline(PRESCIENT[2], **fs.REF_KW); ax.axhline(0.5, color=fs.RULE, lw=0.5)
    for k, u in enumerate(UNITS):
        for c, dx in ((BEST, -0.13), (LOGCPM, 0.13)):
            v = fa[(fa.unit_id == u) & (fa.config == c)].neumono_auroc.iloc[0]
            ok = is_valid(fl, u, c)
            ax.scatter(k + dx, v, s=20, color=CFG_COL[c] if ok else "white", ec=CFG_COL[c], lw=0.8, zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels(SHORTU, fontsize=fs.FS_SMALL); ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(0.4, 0.9); ax.set_yticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9]); ax.set_ylabel("Neu vs Mono AUROC")
    a2 = sh.ax(4.35, 0.92, 0.60, 1.65); fs.tidy(a2)
    for k, u in enumerate(UNITS):
        f = fa[(fa.unit_id == u) & (fa.config == BEST)].iloc[0]
        a2.plot([k, k], [f.median_tv, f.null_median_tv_mean], color=fs.NEUTRAL, lw=0.8, zorder=1)
        a2.scatter(k, f.null_median_tv_mean, s=16, color=fs.NEUTRAL, zorder=2)
        a2.scatter(k, f.median_tv, s=20, color=fs.REJECT if is_valid(fl, u, BEST) else "white", ec=fs.REJECT, lw=0.8, zorder=3)
    a2.set_xticks(range(4)); a2.set_xticklabels(ONEU, fontsize=fs.FS_SMALL, rotation=90); a2.set_xlim(-0.5, 3.5)
    a2.set_ylim(0.3, 0.9); a2.set_yticks([0.3, 0.5, 0.7, 0.9]); a2.set_ylabel("fate distance (median TV)")
    a2.scatter([], [], s=16, color=fs.NEUTRAL, label="shuffled clones"); a2.scatter([], [], s=20, color=fs.REJECT, label="observed")
    a2.legend(loc="upper left", fontsize=fs.FS_SMALL, handletextpad=0.1, borderaxespad=0.0, bbox_to_anchor=(-0.05, 1.08))
    return fa[["unit_id", "config", "neumono_cells", "neumono_clones", "neumono_auroc", "neumono_spearman", "fate_cells", "median_tv", "null_median_tv_mean", "p_null_le_obs"]]


def panel_e(sh, cm, fl):
    sh.panel("e", 5.05, 0.0, 7.20, 3.05, "Exact relatives: weak at best")
    ax = sh.ax(5.50, 0.92, 0.92, 1.65); fs.tidy(ax)
    ax.axhline(1.0, **fs.REF_KW)
    for k, u in enumerate(UNITS):
        for c, dx in ((BEST, -0.13), (LOGCPM, 0.13)):
            v = cm[(cm.unit_id == u) & (cm.config == c)].median_m_over_uniform.iloc[0]
            ax.scatter(k + dx, v, s=20, color=CFG_COL[c] if is_valid(fl, u, c) else "white", ec=CFG_COL[c], lw=0.8, zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels(ONEU, fontsize=fs.FS_SMALL, rotation=90); ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(0, 1.4); ax.set_yticks([0, 0.5, 1.0]); ax.set_ylabel("mass on sisters / uniform\n(median over day-2 cells)")
    a2 = sh.ax(6.68, 0.92, 0.50, 1.65); fs.tidy(a2)
    for k, u in enumerate(UNITS):
        r = cm[(cm.unit_id == u) & (cm.config == BEST)].iloc[0]
        a2.scatter(k, r.top10_chance * 100, s=16, color=fs.NEUTRAL, zorder=2)
        a2.scatter(k, r.top10_hit_rate * 100, s=20, color=fs.REJECT if is_valid(fl, u, BEST) else "white", ec=fs.REJECT, lw=0.8, zorder=3)
    a2.set_xticks(range(4)); a2.set_xticklabels(ONEU, fontsize=fs.FS_SMALL, rotation=90); a2.set_xlim(-0.5, 3.5)
    a2.set_ylim(0, 2.2); a2.set_yticks([0, 1, 2]); a2.set_ylabel("top-10 hit (%)")
    a2.scatter([], [], s=16, color=fs.NEUTRAL, label="chance"); a2.scatter([], [], s=20, color=fs.REJECT, label="OT")
    a2.legend(loc="upper left", fontsize=fs.FS_SMALL, handletextpad=0.1, borderaxespad=0.0, bbox_to_anchor=(-0.1, 1.08))
    return cm[["unit_id", "config", "scored_cells", "scored_clones", "median_m_over_uniform", "median_m_over_independent", "top10_hit_rate", "top10_chance"]]


def main():
    fs.apply()
    g, gt, cm, fa, pc, fl = load()
    sh = fs.Sheet(7.20, 6.00, NAME)
    a = panel_a(sh, gt); b = panel_b(sh, g, fl); c = panel_c(sh, pc, fa); d = panel_d(sh, fa, fl); e = panel_e(sh, cm, fl)
    # shared configuration legend for d and e
    from matplotlib.lines import Line2D
    sh.fig.legend(handles=[Line2D([], [], marker="o", ls="", color=CFG_COL[BEST], label=CFG_NAME[BEST]),
                           Line2D([], [], marker="o", ls="", color=CFG_COL[LOGCPM], label=CFG_NAME[LOGCPM]),
                           Line2D([], [], marker="o", ls="", mfc="white", mec=fs.INK, label="calibration flag"),
                           Patch(color=fs.GUIDE, label="PRESCIENT (published)"), Line2D([], [], **fs.REF_KW, label="d: held-out-clone bound; e: uniform")],
                  loc="lower center", bbox_to_anchor=(4.95 / 7.2, -0.005), ncol=3, fontsize=fs.FS_SMALL, frameon=False, handletextpad=0.2)
    sh.save(OUT)
    write_data(NAME, {"a_cell_types": a, "b_rejection": b, "c_fate_scatter_LK_d2_d4": c, "d_fate": d, "e_clone_mass": e, "calibration_flags": fl})
    texts(g, cm, fa, fl, c)


def texts(g, cm, fa, fl, c):
    fb = fa[fa.config == BEST].set_index("unit_id"); cb = cm[cm.config == BEST].set_index("unit_id"); gb = g[g.config == BEST]
    sr = gb[gb.side == "source"].set_index("unit_id"); tr = gb[gb.side == "target"].set_index("unit_id")
    flagged = ", ".join(u.replace("LARRY_", "").replace("_to_", "->") for u in UNITS if not is_valid(fl, u, BEST))
    cap = f"""# Figure B | LARRY in vitro: the day-2 coupling carries clonal fate, but hardly identifies the actual relatives

Data: Weinreb et al. 2020 (GSE140802), haematopoietic progenitors barcoded with heritable DNA barcodes (LARRY), cultured
and sampled at day 2, 4 and 6; integer counts recovered as in `larry_20261112/01_audit.py`; the authors' cell-type labels
(from expression). Populations analysed separately: LSK (Lin- Sca1+ Kit+) and LK (Lin- Kit+). Four OT units: Source =
day-2 cells, Target = day-4 or day-6 cells of the same population; at most 10,000 cells per side (clonally informative
cells first; LK day 2 has 7,793 cells). ConfidenceOT (unbalanced OT + per-cell gate, M4-E), best preprocessing
`ranknm256-midrank|none|scale|cos|pca50`, comparison logCPM only `logcpm|none|noscale|sqeuc|pca30`. Clone barcodes are
never an OT input. A sister is a cell of the day-2 cell's clone on the target day; the clone is shared ancestry, the
coupling is not.

**a**, Left, schematic. Right, cell-type composition of each side (data; `gates_by_type.tsv`); n = cells per side.

**b**, Rejected fraction, best preprocessing. Day-2 cells with a sister on the target day vs without one (lines join
the pair), and all target-day cells. Denominators: day-2 cells with / without sisters among that unit's source cells; all
target cells. Rejection does not separate cells with and without relatives: e.g. LSK d2->d4
{sr.at['LARRY_LSK_d2_to_d4','rejected_with_sisters']:.2f} vs {sr.at['LARRY_LSK_d2_to_d4','rejected_without_sisters']:.2f}; in both LK units cells
with sisters are rejected more (d2->d4 {sr.at['LARRY_LK_d2_to_d4','rejected_with_sisters']:.2f} vs {sr.at['LARRY_LK_d2_to_d4','rejected_without_sisters']:.2f}; d2->d6
{sr.at['LARRY_LK_d2_to_d6','rejected_with_sisters']:.2f} vs {sr.at['LARRY_LK_d2_to_d6','rejected_without_sisters']:.2f}), the opposite of what a 'no descendant' reading would predict; this holds within every quartile of sequencing depth (post hoc,
`results/app_search_20261117/posthoc_20261130/depth_stratified_contrasts.tsv`), although overall rejection falls
steeply with depth (source 0.68 in the shallowest quartile vs 0.27 in the deepest, median over units).
Day-6 units reject most day-2 cells ({sr.at['LARRY_LSK_d2_to_d6','rejected_share']:.2f} LSK, {sr.at['LARRY_LK_d2_to_d6','rejected_share']:.2f} LK).
† M4-E calibration flag ({flagged}); shown, not removed.

**c**, Fate prediction for LK d2->d4 (calibration valid). Each dot is a retained day-2 cell whose clone has at least 2
neutrophil + monocyte sisters at day 4 ({len(c)} cells, {c.clone.nunique()} clones). x: share of the cell's coupling mass
to neutrophils among its mass to neutrophils + monocytes. y: the clone's neutrophil share among its neutrophil + monocyte
sisters. Colour: clone majority. AUROC {fb.at['LARRY_LK_d2_to_d4','neumono_auroc']:.2f} for Neu- vs Mono-majority clones (ties at 0.5
excluded), Spearman {fb.at['LARRY_LK_d2_to_d4','neumono_spearman']:.2f}. Most predicted shares lie above 0.75, so the
coupling ranks clones by fate rather than giving calibrated fate probabilities.

**d**, Left, Neu vs Mono AUROC for all four units and both configurations (open: calibration flag). Grey band: PRESCIENT
on the same Weinreb in vitro data, 0.692-0.725 (Yeo et al. 2021, Fig. 2f-g); dashed: its held-out-clone upper bound 0.771.
PRESCIENT used its own clone split and endpoint, so the comparison is approximate, not a ranking. Right, fate distance
(median total variation between predicted and clonal fate distribution over 10 mature types; lower is closer) for the
observed clone labels and for labels shuffled among scored cells (mean of 100 draws, seed 20261112). Observed is below
the shuffled mean in 4 of 4 units (p = 0.01 each).
Scored day-2 cells (Neu vs Mono): {', '.join(f"{u.replace('LARRY_','')} {int(fb.at[u,'neumono_cells'])}" for u in UNITS)}.

**e**, Exact relatives. Left: for each retained day-2 cell with at least 1 retained sister, the share of its coupling mass
on its sisters divided by the uniform expectation (sisters / retained target cells); median over cells; dashed line = 1.
Denominator: retained day-2 cells with at least 1 retained sister (scored cells per unit in `data/e_clone_mass.tsv`).
Median ratio {cb.median_m_over_uniform.min():.2f}-{cb.median_m_over_uniform.max():.2f} (best; the pre-specified readout): the typical
day-2 cell puts less mass on its relatives than uniform. The distribution is skewed: the mean ratio is 1.0-3.1 and
31-42% of cells are above uniform (post hoc, `per_cell.tsv.gz`), so a minority of cells concentrate mass on relatives.
In the OT's own coordinates (rebuilt exactly), plain kNN-10 finds a sister in its top 10 as rarely as the coupling
(0.4-2.9% vs 0.3-1.8% of cells), and kNN-50 predicts Neu vs Mono fate about as well (AUROC 0.62-0.89 vs 0.67-0.78;
post hoc, `results/app_search_20261117/posthoc_20261130/knn_fate_larry.tsv`, `knn_sisters.tsv`): fate-level
agreement is a property of the expression geometry, not specific to OT. Right: share of day-2 cells whose 10
highest-mass partners include a sister ("top-10 hit"), vs chance: {cb.top10_hit_rate.min()*100:.1f}-{cb.top10_hit_rate.max()*100:.1f}% vs
{cb.top10_chance.min()*100:.1f}-{cb.top10_chance.max()*100:.1f}%. In the two LK units the hit rate is about 3x chance
(LK d2->d4 {cb.at['LARRY_LK_d2_to_d4','top10_hit_rate']*100:.1f}% vs {cb.at['LARRY_LK_d2_to_d4','top10_chance']*100:.1f}%), but it concerns under 2% of cells;
in the LSK units it is at chance.

What the figure establishes: the coupling carries population-level fate information that agrees with independent clonal
barcodes at the level PRESCIENT reported. What it cannot establish: which target cells are a day-2 cell's relatives, or
that rejection marks cells without descendants (rejection is not death or commitment).
"""
    src = """# Figure B sources

| Panel | File (repo-relative) | Rows / metric |
|---|---|---|
| a | `results/larry_20261112/score_tacc_20261113/gates_by_type.tsv` | `cells` per unit x side x cell type, M4-E, best |
| b | `.../gates.tsv` | `rejected_share`, `rejected_with_sisters`, `rejected_without_sisters`, M4-E, best |
| c | `.../per_cell.tsv.gz` | `pred_neu_share`, `true_neu_share`, LK d2->d4, M4-E, best (rows with both values) |
| c, d | `.../fate.tsv` | `neumono_auroc`, `neumono_spearman`, `median_tv`, `null_median_tv_mean`, `p_null_le_obs` |
| e | `.../clone_mass.tsv` | `median_m_over_uniform`, `top10_hit_rate`, `top10_chance` |
| flags | `.../pair_metrics/rows/<unit>/<key>/<config>/pair_metrics.csv` | `calibration_m4e_inference_valid`, M4-E |
| d reference | Yeo et al. 2021, PMC8163769, Fig. 2f-g | AUROC 0.692 / 0.725, upper bound 0.771 (verified 2026-11-30) |

TACC origin: `/scratch/10119/ghzheng/OT_project/larry_20261112/score/` (scored 2026-11-13 by
`lineage_validation/larry_20261112/03_score.py`). Plotted values: `out/FigureB_LARRY/data/*.tsv`.
"""
    notes = {
        "a": {"title": "Design and cell types", "compared": "Day-2 progenitors (Source) and day-4 / day-6 cells (Target), LSK and LK.",
              "observe": "Day 2 is mostly undifferentiated; neutrophils and monocytes expand by day 4-6.", "meaning": "A fate decision with independent clonal truth."},
        "b": {"title": "Rejection ignores relatives", "compared": "Rejected fraction of day-2 cells with vs without sisters.",
              "observe": "LSK: rejected alike with or without relatives; LK: cells with relatives are rejected more; day-6 units reject most day-2 cells.",
              "meaning": "Rejection here is not a readout of clonal survival."},
        "c": {"title": "Fate is predicted", "compared": "OT-predicted vs clonal neutrophil share (LK d2->d4).",
              "observe": "Clones that become neutrophils get higher predicted neutrophil shares (AUROC 0.78).", "meaning": "The coupling carries fate information."},
        "d": {"title": "At the published level", "compared": "AUROC across units and configurations, PRESCIENT reference, shuffled-clone null.",
              "observe": "AUROC 0.65-0.81, overlapping PRESCIENT; fate distance below the null in 4/4 units.", "meaning": "Fate-level agreement with independent clones."},
        "e": {"title": "Exact relatives: weak at best", "compared": "Mass on actual sisters vs uniform; top-10 hit vs chance.",
              "observe": "Median mass on sisters is below uniform (mean above: skewed); top-10 hits are 3x chance in LK but under 2% of cells.",
              "meaning": "Fate-level information, not cell-level ancestry."},
    }
    write_text(NAME, cap, src, notes)


if __name__ == "__main__":
    main()

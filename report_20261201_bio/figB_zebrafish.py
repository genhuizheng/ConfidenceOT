"""Figure B | Zebrafish heart cryoinjury (Hu et al. 2022): injury fibroblast states without a pre-injury counterpart, and what
our four OT methods say about where they come from in RNA, set against the published lineage evidence.

    python figB_zebrafish.py      (data: results/app_bio_20261201/analysis/figB_zebrafish, from 12_zebrafish_story.py)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import AN, MCOL, METHODS, MSHORT, OUT, fs, gl, sch_frame, tsv, write_data

NAME = "FigureB_Zebrafish_cryoinjury"
D = AN / "figB_zebrafish"
INJ = ["Fibroblasts (col11a1a)", "Fibroblasts (proliferating)", "Fibroblasts (mpeg1.1)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)"]
SHORT = {"Fibroblasts (col11a1a)": "col11a1a fib.", "Fibroblasts (proliferating)": "prolif. fib.", "Fibroblasts (mpeg1.1)": "mpeg1.1 fib.",
         "Fibroblasts (col12a1a)": "col12a1a fib.", "Fibroblasts (nppc)": "nppc fib.", "Fibroblasts (const.)": "const. fib.",
         "Endocardium (Ventricle)": "endocard. V", "Endocardium (Atrium)": "endocard. A", "Epicardium (Ventricle)": "epicard. V",
         "Cardiomyocytes (Ventricle)": "CM V", "Cardiomyocytes (Atrium)": "CM A", "Macrophages": "macrophages", "Fibroblasts (spock3)": "spock3 fib.",
         "Valve fibroblasts": "valve fib.", "Smooth muscle cells": "SMC"}
TCOL = dict(zip(INJ, ["#B07AA1", "#D08770", "#8F8F5A", "#C9A54B", "#5B8DB8"]))
GROUPS = ["endocardium", "endocardium frzb / fibroblasts spock3", "epicardium", "constitutive / cfd / cxcl12a fibroblasts", "injury fibroblasts", "other"]
GNAME = {"endocardium": "endocardium", "endocardium frzb / fibroblasts spock3": "endoc. frzb / spock3 fib.", "epicardium": "epicardium",
         "constitutive / cfd / cxcl12a fibroblasts": "const. / cfd / cxcl12a fib.", "injury fibroblasts": "injury fibroblasts", "other": "other types"}
GCOL = dict(zip(GROUPS, ["#5B8DB8", "#9DBBD6", "#7FB07F", "#C9A54B", "#B07AA1", "#D9D9D9"]))


def panel_a(sh):
    sh.panel("a", 0.00, 7.35, 2.35, 9.70, "Design (schematic)")
    ax = sh.ax(0.05, 7.40, 2.25, 1.95); ax.set_xlim(0, 2.25); ax.set_ylim(0, 1.95); fs.blank(ax); sch_frame(ax)
    gl.label(ax, 1.12, 1.80, "adult heart, ventricular cryoinjury", size=fs.FS_ANNOT)
    xs = [0.30, 1.12, 1.94]
    for x, lab in zip(xs, ["uninjured", "3 dpi", "7 dpi"]):
        ax.add_patch(__import__("matplotlib.patches", fromlist=["Circle"]).Circle((x, 1.30), 0.17, fc="#F3E6E6", ec=fs.INK, lw=0.6))
        gl.label(ax, x, 1.03, lab, size=fs.FS_ANNOT)
    gl.arrow(ax, 0.50, 1.30, 0.92, 1.30); gl.arrow(ax, 1.32, 1.30, 1.74, 1.30)
    gl.label(ax, 0.71, 1.42, "unit 1", size=fs.FS_SMALL); gl.label(ax, 1.53, 1.42, "unit 2", size=fs.FS_SMALL)
    gl.label(ax, 1.12, 0.66, "10,000 cells per side, 4-8 hearts per time\nscRNA-seq + LINNAEUS scar lineage (Hu 2022)", size=fs.FS_SMALL)
    gl.label(ax, 1.12, 0.25, "OT fit on RNA only; lineage = published evidence", size=fs.FS_SMALL)


def panel_b(sh, comp):
    sh.panel("b", 2.40, 7.35, 4.75, 9.70, "Injury fibroblast states per heart")
    ax = sh.ax(2.95, 7.75, 1.70, 1.55); fs.tidy(ax)
    rows = []
    for k, (u, side, t_lab) in enumerate((("ctrl3", "source", "uninj."), ("ctrl3", "target", "3 dpi"), ("d3d7", "target", "7 dpi"))):
        for j, t in enumerate(INJ):
            v = comp[(comp.unit == u) & (comp.side == side) & (comp.cell_type == t)]
            x = k + (j - 2) * 0.15
            ax.scatter(np.full(len(v), x), v.share * 100, s=5, color=TCOL[t], lw=0, zorder=3)
            ax.plot([x - 0.06, x + 0.06], [v.share.median() * 100] * 2, color=TCOL[t], lw=1.0)
            rows.append(v.assign(time=t_lab))
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["uninjured", "3 dpi", "7 dpi"]); ax.set_ylabel("% of the heart's cells")
    ax.set_ylim(0, 7); ax.set_yticks([0, 2, 4, 6])
    for j, t in enumerate(INJ):
        ax.text(0.03, 0.97 - j * 0.09, SHORT[t], color=TCOL[t], transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
    return pd.concat(rows)


def panel_c(sh, mk):
    sh.panel("c", 4.80, 7.35, 7.20, 9.70, "Marker genes")
    types = ["Fibroblasts (const.)", "Fibroblasts (col11a1a)", "Fibroblasts (proliferating)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)",
             "Endocardium (Ventricle)", "Epicardium (Ventricle)", "Cardiomyocytes (Ventricle)"]
    genes = ["col11a1a", "col12a1a", "postnb", "mki67", "top2a", "nppc", "spock3", "vwf", "cdh5", "tcf21", "col1a2", "myl7"]
    src = {"Fibroblasts (const.)": ("ctrl3", "source"), "Fibroblasts (col11a1a)": ("ctrl3", "target"), "Fibroblasts (proliferating)": ("ctrl3", "target"),
           "Fibroblasts (col12a1a)": ("d3d7", "target"), "Fibroblasts (nppc)": ("d3d7", "target"), "Endocardium (Ventricle)": ("ctrl3", "source"),
           "Epicardium (Ventricle)": ("ctrl3", "source"), "Cardiomyocytes (Ventricle)": ("ctrl3", "source")}
    ax = sh.ax(5.55, 7.85, 1.55, 1.40)
    rows = []
    for i, t in enumerate(types):
        u, side = src[t]
        sub = mk[(mk.unit == u) & (mk.side == side) & (mk.cell_type == t)].set_index("gene")
        for j, g in enumerate(genes):
            if g not in sub.index:
                continue
            r = sub.loc[g]
            ax.scatter(j, i, s=1 + 22 * r.detected, c=[[r.mean_log1p]], cmap="Reds", vmin=0, vmax=3, lw=0.2, edgecolors=fs.INK)
        rows.append(sub.reset_index().assign(cell_type=t))
    ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=90, style="italic", fontsize=5.4)
    ax.set_yticks(range(len(types))); ax.set_yticklabels([SHORT[t] for t in types], fontsize=5.4)
    ax.set_xlim(-0.6, len(genes) - 0.4); ax.set_ylim(len(types) - 0.5, -0.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    return pd.concat(rows)


def panel_d(sh, rej):
    sh.panel("d", 0.00, 4.85, 3.55, 7.25, "Cells without a counterpart (CoT-UOT, all 10,000 cells)")
    types = ["Fibroblasts (col11a1a)", "Fibroblasts (proliferating)", "Fibroblasts (mpeg1.1)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)",
             "Fibroblasts (const.)", "Endocardium (Ventricle)", "Epicardium (Ventricle)", "Macrophages", "Cardiomyocytes (Ventricle)"]
    ax = sh.ax(0.95, 5.20, 2.45, 1.65); fs.tidy(ax)
    y = np.arange(len(types)); out = []
    for dy, u, col, lab in ((-0.19, "ctrl3", fs.TGT, "3 dpi cells vs uninjured"), (0.19, "d3d7", "#7A4A1E", "7 dpi cells vs 3 dpi")):
        r = rej[(rej.unit == u) & (rej.side == "target")].set_index("cell_type").reindex(types)
        ax.barh(y + dy, r.rejected_share, 0.36, color=col, label=lab)
        for yi, (t, rr) in zip(y, r.iterrows()):
            if np.isfinite(rr.cells):
                ax.text(1.01, yi + dy, f"{int(rr.cells)}", va="center", fontsize=4.8, transform=ax.get_yaxis_transform())
        out.append(r.reset_index().assign(unit=u))
    ax.set_yticks(y); ax.set_yticklabels([SHORT[t] for t in types]); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xlabel("rejected share of the target-side cells")
    ax.legend(loc="lower right", fontsize=fs.FS_SMALL, handlelength=0.8, bbox_to_anchor=(1.0, 0.02))
    ax.text(1.01, 1.02, "cells", transform=ax.transAxes, fontsize=4.8)
    return pd.concat(out)


def panel_e(sh, dq):
    sh.panel("e", 3.60, 4.85, 7.20, 7.25, "Depth control: rejected share within depth quartiles")
    sets = [("ctrl3", "target", "Fibroblasts (col11a1a)", "col11a1a fib., 3 dpi", "#B07AA1", "-"),
            ("ctrl3", "target", "Fibroblasts (proliferating)", "prolif. fib., 3 dpi", "#D08770", "-"),
            ("ctrl3", "target", "Fibroblasts (col12a1a)", "col12a1a fib., 3 dpi", "#C9A54B", "-"),
            ("d3d7", "target", "Fibroblasts (nppc)", "nppc fib., 7 dpi", "#5B8DB8", "-"),
            ("ctrl3", "source", "Endocardium (Atrium)", "endocard. A, uninjured", fs.RULE, "--"),
            ("ctrl3", "source", "Endocardium (Ventricle)", "endocard. V, uninjured", fs.INK, "--")]
    ax = sh.ax(4.15, 5.20, 1.55, 1.65); fs.tidy(ax); out = []
    for u, side, t, lab, col, ls in sets:
        r = dq[(dq.unit == u) & (dq.side == side) & (dq.cell_type == t)].set_index("depth_quartile").reindex(["Q1", "Q2", "Q3", "Q4"])
        ax.plot(range(4), r.rejected_share, color=col, ls=ls, lw=1.0, marker="o", ms=2.6)
        out.append(r.reset_index().assign(unit=u, side=side, cell_type=t))
    ax.set_xticks(range(4)); ax.set_xticklabels(["Q1\nshallow", "Q2", "Q3", "Q4\ndeep"]); ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("rejected share")
    for k, (u, side, t, lab, col, ls) in enumerate(sets):
        ax.text(1.05, 0.97 - k * 0.12, ("- - " if ls == "--" else "— ") + lab, color=col, transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
    return pd.concat(out)


def stacked(ax, rows, labels, ypos):
    for y, (lab, r) in zip(ypos, zip(labels, rows)):
        left = 0.0
        for g in GROUPS:
            v = r.get(g, np.nan)
            if not np.isfinite(v):
                continue
            ax.barh(y, v, 0.62, left=left, color=GCOL[g], edgecolor="white", lw=0.3)
            left += v


def panel_f(sh, org):
    sh.panel("f", 0.00, 2.45, 3.55, 4.75, "Uninjured -> 3 dpi: RNA source of col11a1a / prolif. fibroblasts")
    out = []
    for k, t in enumerate(("Fibroblasts (col11a1a)", "Fibroblasts (proliferating)")):
        ax = sh.ax(0.75 + k * 1.40, 2.85, 1.10, 1.35); fs.tidy(ax)
        o = org[(org.unit == "ctrl3") & (org.target_type == t)].groupby("method").mean(numeric_only=True).reindex(METHODS)
        stacked(ax, [o.loc[m] for m in METHODS], METHODS, range(len(METHODS)))
        for i, m in enumerate(METHODS):
            ax.text(1.03, i, f"{o.loc[m, 'retained_target_cells']:.0%}", va="center", fontsize=fs.FS_SMALL, transform=ax.get_yaxis_transform())
            if o.loc[m, "retained_target_cells"] < 0.01:
                ax.text(0.03, i, "no retained match", va="center", fontsize=fs.FS_SMALL, color=fs.INK)
        ax.set_yticks(range(len(METHODS))); ax.set_yticklabels([MSHORT[m] for m in METHODS] if k == 0 else []); ax.set_ylim(3.5, -0.5)
        ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_title(SHORT[t], fontsize=fs.FS_ANNOT)
        ax.set_xlabel("share of incoming mass")
        ax.text(1.03, -0.85, "matched", fontsize=fs.FS_SMALL, transform=ax.get_yaxis_transform())
        out.append(o.reset_index().assign(target_type=t))
    return pd.concat(out)


def panel_g(sh, org):
    sh.panel("g", 3.60, 2.45, 7.20, 4.75, "3 -> 7 dpi: RNA source of nppc fibroblasts vs published lineage")
    ax = sh.ax(4.35, 3.05, 1.45, 1.20); fs.tidy(ax)
    o = org[(org.unit == "d3d7") & (org.target_type == "Fibroblasts (nppc)")]
    m_ = o.groupby("method").mean(numeric_only=True).reindex(METHODS); lo = o.groupby("method").endocardium.min().reindex(METHODS); hi = o.groupby("method").endocardium.max().reindex(METHODS)
    stacked(ax, [m_.loc[m] for m in METHODS], METHODS, range(len(METHODS)))
    for i, m in enumerate(METHODS):
        ax.plot([lo[m], hi[m]], [i, i], color=fs.INK, lw=0.8)
        ax.text(1.03, i, f"{m_.loc[m, 'retained_target_cells']:.0%}", va="center", fontsize=fs.FS_SMALL, transform=ax.get_yaxis_transform())
    ax.text(1.03, -0.85, "nppc cells\nmatched", fontsize=fs.FS_SMALL, transform=ax.get_yaxis_transform(), va="bottom")
    ax.set_yticks(range(len(METHODS))); ax.set_yticklabels([MSHORT[m] for m in METHODS]); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xlabel("share of incoming mass")
    a2 = sh.ax(6.15, 2.95, 1.00, 1.35); a2.set_xlim(0, 1); a2.set_ylim(0, 1); fs.blank(a2); sch_frame(a2)
    a2.text(0.5, 0.93, "published evidence", ha="center", va="top", fontsize=fs.FS_ANNOT)
    a2.text(0.5, 0.74, "scar lineage trees:\nnppc fib. share nodes\nwith endocardium", ha="center", va="top", fontsize=fs.FS_SMALL)
    a2.text(0.5, 0.34, "fli1:CreER tracing:\nendothelial label\nin nppc cells, 7 dpi", ha="center", va="top", fontsize=fs.FS_SMALL)
    # group key
    for k, g in enumerate(GROUPS):
        sh.text(3.75 + (k % 3) * 1.15, 2.58 - (k // 3) * 0.13, "■ ", color=GCOL[g], fontsize=fs.FS_SMALL, va="center")
        sh.text(3.85 + (k % 3) * 1.15, 2.58 - (k // 3) * 0.13, GNAME[g], color=fs.INK, fontsize=fs.FS_SMALL, va="center")
    return o


def panel_h(sh, dec):
    sh.panel("h", 0.00, 0.00, 3.55, 2.35, "Why the methods differ: gates applied after the fit (nppc, 3 -> 7 dpi)")
    ax = sh.ax(1.85, 0.40, 1.55, 1.55); fs.tidy(ax)
    variants = ["gate-free fit", "+ source gate (after fit)", "+ target gate (after fit)", "+ both gates (after fit)"]
    out = []
    for k, (bb, col, refit) in enumerate((("BOT", MCOL["BOT"], "ConfidenceOT-BOT (refit with gate)"), ("UOT", MCOL["UOT"], "ConfidenceOT-UOT (refit with gate)"))):
        d = dec[dec.backbone == bb]
        g = d.groupby("variant", sort=False).agg(endo=("endocardium", "mean"), lo=("endocardium", "min"), hi=("endocardium", "max"),
                                                  cov=("retained_nppc_cells", "mean"))
        vv = variants + [refit]
        y = np.arange(len(vv)) + (k - 0.5) * 0.28
        ax.scatter(g.reindex(vv).endo, y, s=12, color=col if k == 0 else col, marker="o" if k == 0 else "s", lw=0, zorder=3)
        ax.hlines(y, g.reindex(vv).lo, g.reindex(vv).hi, color=col, lw=0.8)
        out.append(g.reset_index().assign(backbone=bb))
    labels = ["gate-free fit", "+ source gate", "+ target gate", "+ both gates", "ConfidenceOT refit"]
    ax.set_yticks(range(5)); ax.set_yticklabels(labels); ax.invert_yaxis(); ax.set_xlim(0.3, 1.0); ax.set_xticks([0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("endocardium share of nppc incoming mass")
    ax.text(0.02, 1.08, "● BOT backbone   ■ UOT backbone (2 subsamples)", transform=ax.transAxes, fontsize=fs.FS_SMALL)
    return pd.concat(out)


def panel_i(sh, org):
    sh.panel("i", 3.60, 0.00, 7.20, 2.35, "col12a1a fibroblasts, 3 -> 7 dpi: immediate RNA state vs ancestry")
    ax = sh.ax(4.35, 0.40, 1.45, 1.35); fs.tidy(ax)
    o = org[(org.unit == "d3d7") & (org.target_type == "Fibroblasts (col12a1a)")].groupby("method").mean(numeric_only=True).reindex(METHODS)
    stacked(ax, [o.loc[m] for m in METHODS], METHODS, range(len(METHODS)))
    for i, m in enumerate(METHODS):
        ax.text(1.03, i, f"{o.loc[m, 'retained_target_cells']:.0%}", va="center", fontsize=fs.FS_SMALL, transform=ax.get_yaxis_transform())
    ax.set_yticks(range(len(METHODS))); ax.set_yticklabels([MSHORT[m] for m in METHODS]); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xlabel("share of incoming mass")
    a2 = sh.ax(6.15, 0.35, 1.00, 1.50); a2.set_xlim(0, 1); a2.set_ylim(0, 1); fs.blank(a2); sch_frame(a2)
    a2.text(0.5, 0.93, "published evidence", ha="center", va="top", fontsize=fs.FS_ANNOT)
    a2.text(0.5, 0.75, "tcf21:CreER: col12a1a\ncells are epicardium-\nderived (ancestry)", ha="center", va="top", fontsize=fs.FS_SMALL)
    a2.text(0.5, 0.36, "RNA trajectories:\nconst. fib. -> col11a1a\n-> col12a1a (state)", ha="center", va="top", fontsize=fs.FS_SMALL)
    return o.reset_index()


def main():
    fs.apply()
    comp, rej, dq, mk, org, dec = (tsv(D / f"{k}.tsv") for k in ("composition", "rejection", "rejection_by_depth", "markers", "origins", "nppc_decomposition"))
    sh = fs.Sheet(7.20, 9.75, NAME)
    panel_a(sh); b = panel_b(sh, comp); c = panel_c(sh, mk); d = panel_d(sh, rej); e = panel_e(sh, dq)
    f = panel_f(sh, org); g = panel_g(sh, org); h = panel_h(sh, dec); i = panel_i(sh, org)
    sh.save(OUT)
    write_data(NAME, {"b_composition_per_heart": b, "c_markers": c, "d_rejected_share_by_type": d, "e_rejected_by_depth_quartile": e,
                      "f_origins_ctrl_to_3dpi": f, "g_nppc_origins_per_seed": g, "h_nppc_decomposition": h, "i_col12a1a_origins": i,
                      "origins_all": org, "decomposition_all": dec})


if __name__ == "__main__":
    main()

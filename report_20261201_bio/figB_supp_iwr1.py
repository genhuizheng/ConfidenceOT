"""Supporting panel set for Figure B | Wnt inhibition (IWR-1) in injured zebrafish hearts: morphine hearts (Source) vs morphine +
IWR-1 hearts (Target), same dpi. Kept apart from the untreated time course.

    python figB_supp_iwr1.py      (data: results/app_bio_20261201/analysis/figB_iwr1, from 13_iwr1_story.py)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import AN, MCOL, METHODS, MSHORT, OUT, fs, tsv, write_data

NAME = "FigureB_supp_IWR1"
D = AN / "figB_iwr1"
FOC = ["Valve fibroblasts", "Fibroblasts (spock3)", "Perivascular cells", "Fibroblasts (col12a1a)", "Fibroblasts (const.)", "Endocardium (Ventricle)"]
SHORT = {"Valve fibroblasts": "valve fib.", "Fibroblasts (spock3)": "spock3 fib.", "Perivascular cells": "perivascular", "Fibroblasts (col12a1a)": "col12a1a fib.",
         "Fibroblasts (const.)": "const. fib.", "Endocardium (Ventricle)": "endocard. V", "Fibroblasts (col11a1a)": "col11a1a fib.", "Macrophages": "macrophages",
         "Smooth muscle cells": "SMC", "Endocardium (Atrium)": "endocard. A"}
TCOL = dict(zip(FOC, ["#5B8DB8", "#7A9E9F", "#B07AA1", "#C9A54B", "#8F8F5A", fs.RULE]))


def panel_a(sh, hearts):
    sh.panel("a", 0.00, 3.05, 3.55, 5.40, "Share of each state per heart (morphine vs morphine + IWR-1)")
    out = []
    for k, (u, lab) in enumerate((("iwr7", "7 dpi"), ("iwr3", "3 dpi"))):
        ax = sh.ax(0.55 + k * 1.55, 3.45, 1.30, 1.50); fs.tidy(ax)
        for j, t in enumerate(FOC[:4]):
            for side, dx, mk in (("source", -0.17, "o"), ("target", 0.17, "s")):
                v = hearts[(hearts.unit == u) & (hearts.side == side) & (hearts.cell_type == t)]
                ax.scatter(np.full(len(v), j + dx), v.share * 100, s=7, marker=mk, color=TCOL[t] if side == "source" else "white",
                           edgecolors=TCOL[t], lw=0.6, zorder=3)
                out.append(v)
        ax.set_xticks(range(4)); ax.set_xticklabels([SHORT[t] for t in FOC[:4]], rotation=45, ha="right")
        for lab_, t in zip(ax.get_xticklabels(), FOC[:4]):
            lab_.set_color(TCOL[t])
        if k == 1:
            ax.text(0.98, 0.98, "● morphine\n□ + IWR-1", transform=ax.transAxes, ha="right", va="top", fontsize=fs.FS_SMALL)
        ax.set_title(lab, fontsize=fs.FS_ANNOT); ax.set_ylabel("% of the heart's cells" if k == 0 else "")
    return pd.concat(out)


def panel_b(sh, ab, ag):
    sh.panel("b", 3.60, 3.05, 7.20, 5.40, "Depletion vs rejection over cell types (production CoT-UOT gate)")
    out = []
    for k, (u, lab) in enumerate((("iwr7", "7 dpi"), ("iwr3", "3 dpi"))):
        ax = sh.ax(4.05 + k * 1.45, 3.45, 1.15, 1.50); fs.tidy(ax)
        a = ab[(ab.unit == u) & (ab.source_cells >= 20)]
        ax.scatter(a.log2_depletion, a.source_rejected, s=6, color=fs.NEUTRAL, lw=0)
        f = a[a.cell_type.isin(FOC)]
        ax.scatter(f.log2_depletion, f.source_rejected, s=10, color=[TCOL[t] for t in f.cell_type], lw=0)
        rho = ag[ag.unit == u].spearman.iloc[0]
        ax.text(0.97, 0.97, f"ρ = {rho:.2f}\n{len(a)} types", transform=ax.transAxes, ha="right", va="top", fontsize=fs.FS_SMALL)
        ax.axvline(0, **fs.REF_KW); ax.set_ylim(-0.03, 1.03); ax.set_yticks([0, 0.5, 1])
        ax.set_xlabel("log2 (target / source share)"); ax.set_ylabel("source rejected share" if k == 0 else ""); ax.set_title(lab, fontsize=fs.FS_ANNOT)
        if k == 1:
            for j, t in enumerate(FOC):
                ax.text(1.03, 0.97 - j * 0.12, SHORT[t], color=TCOL[t], transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
        out.append(a)
    return pd.concat(out)


def panel_c(sh, ph):
    sh.panel("c", 0.00, 0.00, 3.55, 2.95, "Rejected share per source heart: one heart dominates")
    ax = sh.ax(1.15, 0.55, 2.10, 1.95)
    cols = [("iwr7", h) for h in ("Hr14", "Hr15", "Hr30")] + [("iwr3", h) for h in ("Hr10", "Hr22", "Hr23", "Hr25", "Hr26", "Hr28")]
    types = ["Endocardium (Ventricle)", "Fibroblasts (const.)", "Fibroblasts (col12a1a)", "Fibroblasts (col11a1a)", "Valve fibroblasts",
             "Fibroblasts (spock3)", "Perivascular cells"]
    M = np.full((len(types), len(cols)), np.nan)
    for j, (u, h) in enumerate(cols):
        for i, t in enumerate(types):
            v = ph[(ph.unit == u) & (ph.heart == h) & (ph.cell_type == t)]
            if len(v):
                M[i, j] = v.rejected_share.iloc[0]
    im = ax.imshow(np.ma.masked_invalid(M), cmap="Reds", vmin=0, vmax=1, aspect="auto")
    ax.set_yticks(range(len(types))); ax.set_yticklabels([SHORT[t] for t in types])
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([h for _, h in cols], rotation=90)
    ax.axvline(2.5, color=fs.INK, lw=0.8)
    ax.text(1.0, -0.9, "7 dpi", ha="center", fontsize=fs.FS_ANNOT); ax.text(5.5, -0.9, "3 dpi", ha="center", fontsize=fs.FS_ANNOT)
    cax = sh.ax(3.30, 1.60, 0.06, 0.80); cb = sh.fig.colorbar(im, cax=cax); cb.set_ticks([0, 0.5, 1]); cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=5.2); ax.text(1.0, 1.02, "rejected share", transform=ax.transAxes, fontsize=fs.FS_SMALL, ha="left", va="bottom")
    return pd.DataFrame(M, index=types, columns=[f"{u}_{h}" for u, h in cols]).reset_index()


def panel_d(sh, tr):
    sh.panel("d", 3.60, 0.00, 7.20, 2.95, "Depleted states at 7 dpi: where each method sends their mass")
    ax = sh.ax(4.55, 0.55, 1.50, 1.95); fs.tidy(ax)
    types = ["Valve fibroblasts", "Fibroblasts (spock3)", "Perivascular cells"]
    t = tr[(tr.unit == "iwr7") & tr.source_type.isin(types)].groupby(["source_type", "method"]).agg(
        retained=("retained_share", "mean"), same=("to_same_type", "mean"), d1=("dest1_share", "mean"), dest=("dest1", "first")).reset_index()
    y = 0; ticks = []; out = []
    for st in types:
        for m in METHODS:
            r = t[(t.source_type == st) & (t.method == m)].iloc[0]
            ax.barh(y, r.retained, 0.7, color=MCOL[m])
            txt = f"{r.dest.replace('Fibroblasts ', '').replace('(', '').replace(')', '')} {r.d1:.0%}" if isinstance(r.dest, str) and r.dest not in ("", "None") else "none retained"
            ax.text(1.03, y, txt, va="center", fontsize=4.9, transform=ax.get_yaxis_transform())
            ticks.append((y, f"{SHORT[st]} · {MSHORT[m]}")); y += 1
        y += 0.6
        out.append(t[t.source_type == st])
    ax.set_yticks([a for a, _ in ticks]); ax.set_yticklabels([b for _, b in ticks], fontsize=5.0); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xlabel("source cells retained (matched)")
    ax.text(1.03, -1.2, "top destination of their mass", fontsize=fs.FS_SMALL, transform=ax.get_yaxis_transform())
    return pd.concat(out)


def main():
    fs.apply()
    hearts, ab, ph, tr, ag = (tsv(D / f"{k}.tsv") for k in ("hearts", "abundance", "rejection_per_heart", "transport", "agreement"))
    sh = fs.Sheet(7.20, 5.45, NAME)
    a = panel_a(sh, hearts); b = panel_b(sh, ab, ag); c = panel_c(sh, ph); d = panel_d(sh, tr)
    sh.save(OUT)
    write_data(NAME, {"a_share_per_heart": a, "b_depletion_vs_rejection": b, "c_rejected_share_per_source_heart": c,
                      "d_destinations_7dpi": d, "agreement": ag, "transport_all": tr})


if __name__ == "__main__":
    main()

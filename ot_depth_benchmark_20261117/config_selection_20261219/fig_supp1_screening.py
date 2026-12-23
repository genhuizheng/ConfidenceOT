"""Supplementary Figure 1: internal preprocessing screening (user 2026-12-23). Plotting only; read-only on the frozen
Step 1 selection tables (select_config.py, PLAN section 2 rule; 296 configurations x 144 units = 42,624 W_full + min
fits, selection replicates rep1-3, original ConfidenceOT parameters eps 0.1, lambda 1). Nothing is rerun or reselected.

    python ot_depth_benchmark_20261117/config_selection_20261219/fig_supp1_screening.py [--sel DIR] [--out DIR]

  a  Case 2a lost, Rejection F1 (source side), every configuration x level (mean over rep1-3) + mean over levels
  b  Case 2b emerged, Rejection F1 (target side), same rows
  c  Case 3, Rejection F1 (mean of the source and target sides = the rule's Q per level), same rows
     rows of a-c: all 296 configurations in the order of the rule's first criterion after the front (P = Case 2 F1,
     mean of a and b), the selected configuration marked
  d  screening and selection: the 50 Pareto-front configurations (ranked by P) and the production baseline, with the
     rule aggregates P (Case 2 F1), Q (Case 3 F1), R (Case 1 FRR) and the step at which each left the funnel; the
     selected ranknm512-expected|none|scale|cos|pca50 in red
Writes the composite and one file per panel, plus SuppFig1_values.tsv.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "report_20261118"))
import figstyle as fs  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--sel", default=str(ROOT / "results/ot_depth_benchmark_20261117/config_selection_20261219/out_full/selection"))
ap.add_argument("--out", default=str(ROOT / "figure2_splatter/out_set_20261223"))
a = ap.parse_args()
SEL, OUT = Path(a.sel), Path(a.out)

LEVELS = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"] + \
         [f"L6_cells{f}_{s}" for s in ("source", "target") for f in ("0p75", "0p5", "0p25")]
LEV_LAB = ["L0", "L1", "L2", "L3", "L4", "L5"] + [f"L6 {s}{f}" for s in ("S", "T") for f in ("75", "50", "25")]
BASELINE = "ranknm256-production|none|noscale|cos|pca30"
STAGE = {"SELECTED": "selected", "1 Pareto": "not on front", "2 Case 2 within 1 SD": "2: Case 2 F1",
         "3a Case 1 FRR within 1 SD": "3a: Case 1 FRR", "3b Case 3 F1 within 1 SD": "3b: Case 3 F1",
         "4-5 worst level / replicate SD": "4: worst level"}
F1_MAP = LinearSegmentedColormap.from_list("f1", ["#F6F7F8", "#1F4E79"])
FRR_MAP = LinearSegmentedColormap.from_list("frr", ["#F6F7F8", "#8E4A12"])


def matrices(v):
    def item(q, it):
        d = v[(v.q == q) & (v.item == it)].set_index(["config_id", "level"])["mean"].unstack()
        return d[LEVELS]
    lost = item("P", "population_lost:source")
    emer = item("P", "population_emerged:target")
    c3 = v[v.q == "Q"].groupby(["config_id", "level"])["mean"].mean().unstack()[LEVELS]
    return lost, emer, c3


def colorbar(sh, cmap, x, y, w, label, vmax=1.0):
    cb = sh.ax(x, y, w, 0.07)
    cb.imshow(np.linspace(0, vmax, 256)[None, :], cmap=cmap, vmin=0, vmax=vmax, aspect="auto", extent=(0, vmax, 0, 1))
    cb.set_yticks([]); cb.set_xticks([0, vmax / 2, vmax])
    cb.set_xticklabels([f"{t:g}" for t in (0, vmax / 2, vmax)], fontsize=fs.FS_SMALL)
    for s in cb.spines.values():
        s.set_visible(False)
    cb.tick_params(length=1.5, width=0.5)
    sh.text(x, y + 0.11, label, fontsize=fs.FS_SMALL, va="bottom", ha="left", color=fs.INK)


def heat(sh, M, order, sel, x, y, w, h, letter, title, rank_axis):
    img = np.column_stack([M.loc[order].to_numpy(), np.full(len(order), np.nan), M.loc[order].mean(1).to_numpy()])
    ax = sh.ax(x, y, w, h)
    cm = F1_MAP.copy(); cm.set_bad("white")
    ax.imshow(np.ma.masked_invalid(img), cmap=cm, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    ax.set_xticks(list(range(len(LEVELS))) + [img.shape[1] - 1])
    ax.set_xticklabels(LEV_LAB + ["mean"], fontsize=fs.FS_SMALL, rotation=90)
    ax.xaxis.tick_top()
    k = order.index(sel)
    ax.plot([-1.2], [k], marker=">", ms=3.5, color=fs.REJECT, clip_on=False)
    if rank_axis:
        ticks = [0, 49, 99, 149, 199, 249, len(order) - 1]
        ax.set_yticks(ticks); ax.set_yticklabels([str(t + 1) for t in ticks], fontsize=fs.FS_SMALL)
        ax.yaxis.set_ticks_position("left"); ax.tick_params(axis="y", pad=6)
        ax.set_ylabel("configuration rank by Case 2 F1 (P)", fontsize=fs.FS_SMALL)
    else:
        ax.set_yticks([])
    sh.panel(letter, x - (0.55 if rank_axis else 0.10), y, x + w, y + h + 0.62, title)


def selection_table(sh, s, rows, rank, stage, sel, x, y, rh):
    cols = [("rank", 0.25, "right"), ("encoding", 0.33, "left"), ("ties", 0.98, "left"), ("scaling", 1.46, "left"),
            ("cost", 1.86, "left"), ("PCA", 2.12, "left"), ("left the funnel at", 2.36, "left")]
    lab_w, cw = 3.30, 0.42
    n = len(rows)
    lx = sh.ax(x, y, lab_w, rh * n); lx.set_xlim(0, lab_w); lx.set_ylim(n - 0.5, -0.5); lx.axis("off")
    S = s.set_index("config_id")
    for i, cid in enumerate(rows):
        if cid is None:
            continue
        enc, _, scale, cost, pca = cid.split("|")
        key, _, ties = enc.partition("-")
        vals = [str(rank[cid]), key, ties or "-", scale, cost, pca.replace("pca", ""), stage[cid]]
        col = fs.REJECT if cid == sel else fs.INK
        for (_, xx, ha), t in zip(cols, vals):
            lx.text(xx, i, t, ha=ha, va="center", fontsize=fs.FS_SMALL, color=col)
    for name, xx, ha in cols:
        sh.text(x + xx, y + rh * n + 0.04, name, ha=ha, va="bottom", fontsize=fs.FS_SMALL, color=fs.INK)
    for j, (q, cmap, head) in enumerate((("P", F1_MAP, "P\nCase 2 F1"), ("Q", F1_MAP, "Q\nCase 3 F1"),
                                         ("R", FRR_MAP, "R\nCase 1 FRR"))):
        vals = np.array([S.loc[c, q] if c is not None else np.nan for c in rows], float)
        vmax = 1.0 if q != "R" else float(np.ceil(np.nanmax(vals) * 10) / 10)
        ax = sh.ax(x + lab_w + j * cw, y, cw - 0.02, rh * n)
        cm = cmap.copy(); cm.set_bad("white")
        ax.imshow(np.ma.masked_invalid(vals[:, None]), cmap=cm, vmin=0, vmax=vmax, aspect="auto",
                  interpolation="nearest")
        for i, v in enumerate(vals):
            if np.isfinite(v):
                ax.text(0, i, f"{v:.2f}", ha="center", va="center", fontsize=fs.FS_SMALL,
                        color="white" if v / vmax > 0.6 else fs.INK)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        sh.text(x + lab_w + j * cw + (cw - 0.02) / 2, y + rh * n + 0.04, head, ha="center", va="bottom",
                fontsize=fs.FS_SMALL, color=fs.INK)
    return lab_w + 3 * cw, vmax


def main():
    fs.apply()
    s = pd.read_csv(SEL / "SELECTION_per_config.tsv", sep="\t")
    v = pd.read_csv(SEL / "SELECTION_values_by_level.tsv", sep="\t")
    assert len(s) == 296 and s.front.sum() == 50
    sel = s.loc[s.dropped_at == "SELECTED", "config_id"].item()
    assert sel == "ranknm512-expected|none|scale|cos|pca50"
    lost, emer, c3 = matrices(v)
    S = s.set_index("config_id")
    # the per-level matrices reproduce the rule's aggregates: P = mean over levels of (lost + emerged) / 2, Q of c
    assert np.allclose(((lost + emer) / 2).mean(1).loc[S.index], S.P, atol=1e-12)
    assert np.allclose(c3.mean(1).loc[S.index], S.Q, atol=1e-12)
    order = list(s.sort_values("P", ascending=False).config_id)
    rank = {c: k + 1 for k, c in enumerate(order)}
    stage = {c: STAGE.get(d, d) for c, d in zip(s.config_id, s.dropped_at)}
    front = [c for c in order if S.front[c]]
    rows = front + ([None, BASELINE] if BASELINE not in front else [])

    hh, rh = 0.0148 * len(order), 0.098
    hw = 0.118 * (len(LEVELS) + 2)
    d_h = rh * len(rows)
    H = 0.30 + 0.62 + hh + 0.50 + 0.30 + 0.62 + d_h + 0.15
    sh = fs.Sheet(7.2, H, "SupplementaryFigure1_screening")
    ytop = H - 0.30 - 0.62
    ya = ytop - hh
    xs = (0.62, 0.62 + hw + 0.55, 0.62 + 2 * (hw + 0.55))
    for (M, letter, title), x, ra in zip(((lost, "a", "Case 2a lost: Rejection F1 (source)"),
                                          (emer, "b", "Case 2b emerged: Rejection F1 (target)"),
                                          (c3, "c", "Case 3: Rejection F1 (mean of both sides)")), xs, (True, False, False)):
        heat(sh, M, order, sel, x, ya, hw, hh, letter, title, ra)
    colorbar(sh, F1_MAP, xs[0], ya - 0.40, 1.2, "Rejection F1 (a-c, d: P and Q)")
    kx = xs[1]
    kax = sh.ax(kx, ya - 0.42, 3.4, 0.14); kax.set_xlim(0, 3.4); kax.set_ylim(0, 0.14); fs.blank(kax)
    kax.plot(0.05, 0.07, marker=">", ms=3.5, color=fs.REJECT, ls="none")
    kax.text(0.15, 0.07, f"selected {sel} (rank {rank[sel]} by P)", fontsize=fs.FS_SMALL, va="center",
             color=fs.INK)
    yd = 0.15
    used, rmax = selection_table(sh, s, rows, rank, stage, sel, 0.20, yd, rh)
    colorbar(sh, FRR_MAP, 0.20 + used + 0.25, yd + d_h - 0.30, 1.0, "Case 1 FRR (d: R)", vmax=rmax)
    sh.panel("d", 0.0, yd, 7.2, yd + d_h + 0.62, "Screening and selection: the 50 Pareto-front configurations "
             "(ranked by P) and the production baseline; frozen rule of PLAN section 2")
    sh.save(OUT)
    tab = pd.concat({"case2a_lost_F1": lost, "case2b_emerged_F1": emer, "case3_F1": c3}, axis=1)
    tab = S[["P", "Q", "R", "front", "dropped_at"]].join(tab.set_axis([f"{a}|{b}" for a, b in tab.columns], axis=1))
    tab.insert(0, "rank_by_P", [rank[c] for c in tab.index])
    tab.sort_values("rank_by_P").to_csv(OUT / "source_data" / "SuppFig1_values.tsv", sep="\t")
    print("selected", sel, "rank", rank[sel])


if __name__ == "__main__":
    main()

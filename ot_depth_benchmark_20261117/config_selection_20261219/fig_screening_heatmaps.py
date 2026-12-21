"""Internal screening heatmaps: Step 1 preprocessing selection under W_full + min (user 2026-12-21: separate from
Figure 2). Read-only on the selection tables; plotting only.

    python ot_depth_benchmark_20261117/config_selection_20261219/fig_screening_heatmaps.py [--sel DIR] [--out DIR]

Design: realdata_benchmark/v3_grid/figures/splatter_heatmaps.py (one quantity per heatmap, configurations as rows with
an aligned label table, levels as columns, the same three colour ramps, cell values written). Values: the selection
replicates rep1-3 only (SELECTION_values_by_level.tsv / SELECTION_per_config.tsv of select_config.py, the frozen rule of
PLAN section 2); nothing from the Phase 2 evaluation.
  P  Case 2 Rejection F1: per level the mean of the lost (source side) and emerged (target side) values
  Q  Case 3 Rejection F1: per level the mean of the source and target sides
  R  Case 1 false rejection rate: per level (lower is better)
  each per-level value is the mean over rep1-3; the last column is the aggregate the rule used (P, Q, R).
Panels (one PDF + PNG each):
  screening_P_front / screening_R_front / screening_Q_front   the 50 Pareto-front configurations ranked by P (the rule's
      first criterion after the front), the stage at which each left the funnel, then the production baseline
      (not on the front); the selected configuration in red
  screening_P_all296   P of every configuration ranked by P, with strips for the grid factors and front membership
Also writes screening_ranking.tsv.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "realdata_benchmark" / "v3_grid" / "figures"))
import nbt_style as st  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--sel", default=str(ROOT / "results/ot_depth_benchmark_20261117/config_selection_20261219/out_full/selection"))
ap.add_argument("--out", default=str(ROOT / "results/ot_depth_benchmark_20261117/config_selection_20261219/screening_heatmaps"))
a = ap.parse_args()
SEL, OUT = Path(a.sel), Path(a.out)

LEVELS = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"] + \
         [f"L6_cells{f}_{s}" for s in ("source", "target") for f in ("0p75", "0p5", "0p25")]
LEV_LAB = ["L0", "L1", "L2", "L3", "L4", "L5"] + [f"L6\n{s} {f}" for s in ("S", "T") for f in ("0.75", "0.5", "0.25")]
BASELINE = "ranknm256-production|none|noscale|cos|pca30"
Q = {  # quantity: title, ramp end, higher is better
    "P": ("Case 2 Rejection F1 (lost source side, emerged target side)", "#1F4E79", True),
    "R": ("Case 1 false rejection rate (lower is better)", "#8E4A12", False),
    "Q": ("Case 3 Rejection F1 (source and target sides)", "#2F6B4F", True),
}
STAGE = {"SELECTED": "selected", "1 Pareto": "not on front", "2 Case 2 within 1 SD": "2: Case 2",
         "3a Case 1 FRR within 1 SD": "3a: Case 1", "3b Case 3 F1 within 1 SD": "3b: Case 3",
         "4-5 worst level / replicate SD": "4: worst level"}
LABEL_COLS = [("rank", 0.30, "right"), ("encoding", 0.38, "left"), ("ties", 1.12, "left"), ("scaling", 1.62, "left"),
              ("cost", 2.04, "left"), ("PCA", 2.30, "left"), ("left at", 2.52, "left")]
LAB_W = 3.12


def ramp(end):
    return LinearSegmentedColormap.from_list("r", ["#F6F7F8", end])


def fields(cid, rank, stage):
    enc, _, scale, cost, pca = cid.split("|")
    key, _, ties = enc.partition("-")
    return [str(rank), key, ties or "-", scale, cost, pca.replace("pca", ""), stage]


def label_table(sh, y0, height, rows, top_y, selected):
    n = len(rows)
    lx = sh.ax(0, y0, LAB_W, height); lx.set_xlim(0, LAB_W); lx.set_ylim(n - 0.5, -0.5); lx.axis("off")
    for i, r in enumerate(rows):
        if r is None:
            continue
        cid, rank, stage = r
        colour = st.PAL["model"] if cid == selected else st.INK
        for (_, x, ha), s in zip(LABEL_COLS, fields(cid, rank, stage)):
            lx.text(x, i, s, ha=ha, va="center", fontsize=st.FS_MIN, color=colour)
    for name, x, ha in LABEL_COLS:
        sh.text(x, top_y, name, ha=ha, va="bottom", fontsize=st.FS_MIN, color=st.INK)


def colorbar(sh, cmap, vmax, x, y, title, w=1.3):
    cb = sh.ax(x, y, w, 0.07)
    cb.imshow(np.linspace(0, vmax, 256)[None, :], cmap=cmap, vmin=0, vmax=vmax, aspect="auto", extent=(0, vmax, 0, 1))
    cb.set_yticks([]); cb.set_xticks([0, vmax / 2, vmax]); cb.set_xticklabels([f"{v:g}" for v in (0, vmax / 2, vmax)],
                                                                             fontsize=st.FS_MIN)
    for s in cb.spines.values():
        s.set_visible(False)
    cb.tick_params(length=1.5, width=st.LW_AXIS)
    sh.text(x, y + 0.11, title, va="bottom", ha="left", fontsize=st.FS_MIN, color=st.INK)


def matrix(v, q):
    d = v[v.q == q].groupby(["config_id", "level"])["mean"].mean().unstack()[LEVELS]
    return d


def front_panel(v, s, q, rows, rank, stage, selected):
    title, end, hib = Q[q]
    M = matrix(v, q)
    agg = s.set_index("config_id")[q]
    body = [r for r in rows if r is not None]
    img = np.array([list(M.loc[c].values) + [np.nan, agg[c]] if c is not None else [np.nan] * (len(LEVELS) + 2)
                    for c in rows], dtype=float)
    vmax = 1.0 if hib else float(np.ceil(np.nanmax(img) * 10) / 10)
    rh, cw = 0.118, 0.33
    n, ncol = img.shape
    y0, top = 0.42, 0.62
    H, W = y0 + rh * n + top, LAB_W + cw * ncol + 0.10
    sh = st.Sheet(W, H)
    ax = sh.ax(LAB_W, y0, cw * ncol, rh * n)
    cm = ramp(end).copy(); cm.set_bad("white")
    ax.imshow(np.ma.masked_invalid(img), cmap=cm, vmin=0, vmax=vmax, aspect="auto", interpolation="nearest")
    for i in range(n):
        for j in range(ncol):
            x = img[i, j]
            if np.isfinite(x):
                ax.text(j, i, f"{x:.2f}", ha="center", va="center", fontsize=st.FS_MIN,
                        color="white" if x / vmax > 0.6 else st.INK)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0); ax.set_yticks([])
    ax.set_xticks(list(range(len(LEVELS))) + [ncol - 1])
    ax.set_xticklabels(LEV_LAB + [{"P": "P", "Q": "Q", "R": "R"}[q] + "\n(rule)"], fontsize=st.FS_MIN)
    ax.xaxis.tick_top()
    lab = [(c, rank[c], stage[c]) if c is not None else None for c in rows]
    label_table(sh, y0, rh * n, lab, y0 + rh * n + 0.30, selected)
    sh.text(LAB_W + cw * ncol / 2, H - 0.05, title, ha="center", va="top", fontsize=st.FS_TITLE)
    colorbar(sh, cm, vmax, LAB_W + cw * 2, 0.16, title)
    sh.save(OUT, f"screening_{q}_front")


def all_panel(v, s, order, selected):
    title, end, _ = Q["P"]
    M = matrix(v, "P").loc[order]
    agg = s.set_index("config_id").P.loc[order]
    img = np.column_stack([M.to_numpy(), np.full(len(order), np.nan), agg.to_numpy()])
    rh, cw = 0.016, 0.33
    x0, y0 = 2.05, 0.70
    W, H = x0 + cw * img.shape[1] + 0.75, y0 + rh * len(order) + 0.62
    sh = st.Sheet(W, H)
    ax = sh.ax(x0, y0, cw * img.shape[1], rh * len(order))
    cm = ramp(end).copy(); cm.set_bad("white")
    ax.imshow(np.ma.masked_invalid(img), cmap=cm, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    ax.set_xticks(list(range(len(LEVELS))) + [img.shape[1] - 1]); ax.set_xticklabels(LEV_LAB + ["P\n(rule)"], fontsize=st.FS_MIN)
    ax.xaxis.tick_top()
    ticks = [0, 49, 99, 149, 199, 249, len(order) - 1]
    ax.yaxis.tick_right(); ax.yaxis.set_label_position("right")
    ax.set_yticks(ticks); ax.set_yticklabels([str(k + 1) for k in ticks], fontsize=st.FS_TICK)
    ax.set_ylabel("rank by P", fontsize=st.FS_AXLAB)
    k = order.index(selected)
    ax.plot([-0.75], [k], marker=">", ms=4, color=st.PAL["model"], clip_on=False)
    colorbar(sh, cm, 1.0, x0 + cw * 3, 0.24, title)
    parts = [c.split("|") for c in order]
    fam = [x[0].split("-")[0].rstrip("0123456789") for x in parts]
    front = s.set_index("config_id").front.loc[order].map({True: "front", False: "off"}).tolist()
    strips = [("front", front, {"front": "#1F4E79", "off": "#D9DDE1"}),
              ("cost", [x[3] for x in parts], {"cos": "#4A6FA5", "sqeuc": "#D9DDE1"}),
              ("PCA", [x[4] for x in parts], {"pca30": "#4A6FA5", "pca50": "#D9DDE1"}),
              ("scaling", [x[2] for x in parts], {"noscale": "#4A6FA5", "scale": "#D9DDE1"}),
              ("encoding", fam, {"logcpm": "#2C6E9B", "ranknm": "#B4702A", "rank_value": "#4E8A6B", "rankhvg": "#7D3C98"})]
    for j, (name, vals, colours) in enumerate(strips):
        keys = [x for x in colours if x in set(vals)] or list(colours)
        sx = sh.ax(0.20 + j * 0.36, y0, 0.24, rh * len(order))
        sx.imshow(np.array([[keys.index(x)] for x in vals]), cmap=ListedColormap([colours[x] for x in keys]),
                  vmin=-0.5, vmax=len(keys) - 0.5, aspect="auto", interpolation="nearest")
        sx.set_xticks([0]); sx.set_xticklabels([name], rotation=90, fontsize=st.FS_MIN); sx.xaxis.tick_top()
        sx.set_yticks([])
        for sp in sx.spines.values():
            sp.set_visible(False)
        sx.tick_params(length=0)
    legend = ["front: dark on the Pareto front (50) / light off", "cost: dark cos / light sqeuc",
              "PCA: dark 30 / light 50", "scaling: dark noscale / light scale",
              "encoding: blue logcpm, orange ranknm,", "green rank_value, purple rankhvg",
              f"red triangle: selected (rank {k + 1} by P)"]
    for j, t in enumerate(legend):
        sh.text(0.20, y0 - 0.06 - j * st.leading(st.FS_MIN), t, fontsize=st.FS_MIN, color=st.INK, va="top")
    sh.text(x0 + cw * img.shape[1] / 2, H - 0.08, "Case 2 Rejection F1 (P), all 296 configurations, selection replicates "
            "rep1-3", ha="center", va="top", fontsize=st.FS_TITLE)
    sh.save(OUT, "screening_P_all296")


def main():
    st.apply()
    OUT.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(SEL / "SELECTION_per_config.tsv", sep="\t")
    v = pd.read_csv(SEL / "SELECTION_values_by_level.tsv", sep="\t")
    assert len(s) == 296 and s.front.sum() == 50
    selected = s.loc[s.dropped_at == "SELECTED", "config_id"].item()
    order = list(s.sort_values("P", ascending=False).config_id)
    rank = {c: k + 1 for k, c in enumerate(order)}
    stage = {c: STAGE.get(d, d) for c, d in zip(s.config_id, s.dropped_at)}
    # the matrices reproduce the rule's aggregates (mean over the 12 levels of the per-level values)
    for q in Q:
        m = matrix(v, q).mean(axis=1)
        assert np.allclose(m.loc[s.config_id].to_numpy(), s[q].to_numpy(), atol=1e-12), q
    out = s.assign(rank_by_P=s.config_id.map(rank), left_funnel_at=s.config_id.map(stage)).sort_values("rank_by_P")
    out.to_csv(OUT / "screening_ranking.tsv", sep="\t", index=False)
    front = [c for c in order if s.set_index("config_id").front[c]]
    rows = front + ([None, BASELINE] if BASELINE not in front else [])
    for q in ("P", "R", "Q"):
        front_panel(v, s, q, rows, rank, stage, selected)
    all_panel(v, s, order, selected)
    print("selected", selected, "rank by P", rank[selected], "->", OUT)


if __name__ == "__main__":
    main()

"""Figure 2 and Supplementary Figures 2-3 of the Splatter benchmark (user 2026-12-23; PLAN section 19e).
Plotting only; every value comes from saved Phase 2 results. Supplementary Figure 1 is
ot_depth_benchmark_20261117/config_selection_20261219/fig_screening_heatmaps.py.

    python figure2_splatter/fig2_set_20261223.py --eff DIR [--aligned DIR] [--out DIR]

Figure 2 (original ConfidenceOT parameters eps 0.1, lambda 1; N = 5000, replicates 101-103):
  a design (panel_a_design.draw_R2)
  b Case 1 FRR (pooled over both sides); c / d Case 2a lost (source) / 2b emerged (target) Rejection F1;
  e / f Case 3 source / target Rejection F1. L0-L5 + L6 source keeps 0.75 / 0.5 / 0.25; mean +- s.d. over replicates;
  flagged replicates kept (hatched).
  g representative cells, L5 replicate 101, Case 2a and Case 2b. Unit rule fixed before plotting (p2_cell_level.py):
    the ConfidenceOT-UOT replicate whose Case 2 F1 is the median of the three, in each direction (both rep 101).
    One UMAP per unit (cell_level_v2, layout min_dist 2 / spread 4 of the selected-configuration coordinates the
    ConfidenceOT gate was fitted on; display only), shared by every method and both sides; all cells, no subsampling.
    Colour: blue retained, red rejected (ground truth: should be retained / should be rejected). ConfidenceOT: the
    effective M4-E gates. Every other method: the benchmark's fixed mass cutoff r < 0.5 on its coupling (inferred, not
    a native label). Each map carries the side's Rejection F1 (side with ground-truth positives) or FRR (side without).
    The labels are checked to reproduce the benchmark's F1 / FRR of the same fit.
Supplementary Figure 2: Matching accuracy = TP_m / M_eval (the existing Mass precision, formula unchanged),
  TP_m = sum_{g shared} min(M_gg, A_g, B_g); ConfidenceOT: retained x retained coupling; other methods: original
  coupling, no mask; no renormalisation; M_eval = 0 -> N/A. Case 1, 2a, 2b; all 12 settings; dots = replicates.
Supplementary Figure 3 (only with --aligned, the p2_aligned.py output): ConfidenceOT-BOT / -UOT, original vs
  moscot-aligned parameters; a-e the Figure 2 b-f quantities, f-h Matching accuracy; all 12 settings.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ap = argparse.ArgumentParser()
ap.add_argument("--eff", required=True, help="p2_eff.py eval output (EFF_per_fit.tsv, EFF_summary_by_level.tsv)")
ap.add_argument("--rows", default=str(ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/out_v1/rows"))
ap.add_argument("--cells", default=str(ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/cell_level_v2"))
ap.add_argument("--aligned", default=None, help="p2_aligned output (rows/), for Supplementary Figure 3")
ap.add_argument("--out", default=str(HERE / "out_set_20261223"))
args = ap.parse_args()
_argv = sys.argv
sys.argv = [sys.argv[0], "--eff", args.eff, "--out", args.out]
sys.path.insert(0, str(HERE))
import fig2_eff as fe  # noqa: E402
sys.argv = _argv
f2, fs = fe.f2, fe.fs

EFF, OUT, ROWS, CELLS = Path(args.eff), Path(args.out), Path(args.rows), Path(args.cells)
SRC = OUT / "source_data"
MAIN = [("Case 1 FRR", "Case 1, fully shared populations: false rejection rate (both sides)", "FRR"),
        ("Case 2 lost Rejection F1", "Case 2a, population lost: Rejection F1 (source)", "Rejection F1"),
        ("Case 2 emerged Rejection F1", "Case 2b, population emerged: Rejection F1 (target)", "Rejection F1"),
        ("Case 3 source Rejection F1", "Case 3, completely disjoint populations: Rejection F1 (source)", "Rejection F1"),
        ("Case 3 target Rejection F1", "Case 3, completely disjoint populations: Rejection F1 (target)", "Rejection F1")]
assert [m[0] for m in MAIN] == [p[0] for p in fe.PANELS[:5]]
RETAINED, REJECTED = "#3A7DC1", fs.REJECT
UNITS = (("L5_batch_perturb_imbalance__rep101__population_lost", "population_lost", "2a"),
         ("L5_batch_perturb_imbalance__rep101__population_emerged", "population_emerged", "2b"))
G_METHODS = [("cot_uot", "ConfidenceOT-UOT"), ("cot_bot", "ConfidenceOT-BOT"), ("wot", "WOT"),
             ("moscot_bal", "moscot balanced"), ("moscot_temporal", "moscot temporal"),
             ("moscot_unbal", "moscot unbalanced"), ("cinemaot_tutorial", "CINEMA-OT tutorial"),
             ("cinemaot_default", "CINEMA-OT default")]
MA = [("all_shared", "Matching accuracy (mass-based, capacity-adjusted), Case 1 fully shared populations"),
      ("population_lost", "Matching accuracy (mass-based, capacity-adjusted), Case 2a population lost"),
      ("population_emerged", "Matching accuracy (mass-based, capacity-adjusted), Case 2b population emerged")]


# ---------------------------------------------------------------------------------------------------------- panel g
def cell_labels(unit: str) -> pd.DataFrame:
    c = pd.read_csv(CELLS / unit / "cells.tsv", sep="\t")
    assert all(json.loads((CELLS / unit / "summary.json").read_text())["coordinates_check"].values())
    c = c[["side", "observation_id", "umap1_md2_sp4", "umap2_md2_sp4", "group", "should_reject"]].rename(
        columns={"umap1_md2_sp4": "umap1", "umap2_md2_sp4": "umap2"})
    c["should_reject"] = c.should_reject.astype(bool)
    key = list(zip(c.side, c.observation_id))
    for kind, name in G_METHODS:
        d = ROWS / unit / kind
        if kind.startswith("cot"):
            t = pd.read_csv(d / "cell_confidence.csv.gz"); t = t[t.method == "M4-E"]
            ret = t.set_index(["side", "observation_id"]).retained.astype(bool)
            if not ret.xs("source").any() or not ret.xs("target").any():   # effective rule: either side empty
                ret[:] = False
            rej = ~ret
        else:
            t = pd.read_csv(d / "cell_mass.tsv.gz", sep="\t").set_index(["side", "observation_id"])
            assert (t.rejected.astype(bool) == (t.mass < 0.5)).all(), (unit, kind)
            rej = t.rejected.astype(bool)
        assert len(rej) == len(c) and rej.index.is_unique, (unit, kind)
        c[name] = rej.loc[key].to_numpy()
    return c


def side_scores(c: pd.DataFrame, name: str) -> dict:
    out = {}
    for s in ("source", "target"):
        d = c[c.side == s]
        rej, pos = d[name].to_numpy(bool), d.should_reject.to_numpy(bool)
        tp, fp, fn, tn = (rej & pos).sum(), (rej & ~pos).sum(), (~rej & pos).sum(), (~rej & ~pos).sum()
        out[s] = ("F1", 2 * tp / (2 * tp + fp + fn)) if pos.any() else ("FRR", fp / (fp + tn))
    return out


def check_scores(c, case, name, sc):
    E = pd.read_csv(EFF / "EFF_per_fit.tsv", sep="\t")
    r = E[(E.level == "L5_batch_perturb_imbalance") & (E.replicate == 101) & (E.case == case) & (E.method == name)]
    assert len(r) == 1, (case, name)
    r = r.iloc[0]
    for s, (kind, v) in sc.items():
        ref = r[f"rejection_f1_{s}"] if kind == "F1" else r[f"frr_{s}"]
        assert abs(v - ref) < 1e-12, (case, name, s, v, ref)


G_LAB_W, G_GAP, G_TITLE_H, G_KEY_H, G_HEAD_H, G_BLOCK_GAP = 0.92, 0.025, 0.20, 0.30, 0.24, 0.16
CASE_LABEL = {"2a": "Case 2a\nPopulation\nlost", "2b": "Case 2b\nPopulation\nemerged"}


def g_size() -> tuple[float, float]:
    """Map size and total height of g. Layout (user 2026-12-29): one block per case (one OT problem); the case name
    once, on the left, vertically centred, joined to its Source and Target rows by a bracket; a light grey rule and a
    gap between the two cases."""
    ncol = 1 + len(G_METHODS)
    sz = (7.16 - G_LAB_W - G_GAP * (ncol - 1)) / ncol
    row_h = sz + 0.14
    return sz, G_TITLE_H + G_KEY_H + G_HEAD_H + 2 * (2 * row_h) + G_BLOCK_GAP + 0.04


def panel_g(sh, y_top: float) -> float:
    """Draws g below y_top; returns the height used."""
    data = {u: cell_labels(u) for u, _, _ in UNITS}
    for (u, case, _), c in zip(UNITS, data.values()):
        c.to_csv(SRC / f"panel_g_cells_{u}.tsv", sep="\t", index=False)
    x0, lab_w, gap = 0.0, G_LAB_W, G_GAP
    sz, H = g_size()
    row_h = sz + 0.14
    yb = y_top - H
    sh.panel("g", x0, yb, 7.2, y_top, "Representative cells, L5 replicate 101: ground truth and each method's "
             "rejection (one UMAP per unit, shared by all methods)")
    # key: one key for every map of g; ground truth colours the truth, method columns colour the method's decision
    ky = y_top - G_TITLE_H
    kax = sh.ax(0, ky - G_KEY_H, 7.2, G_KEY_H); kax.set_xlim(0, 7.2); kax.set_ylim(0, G_KEY_H); fs.blank(kax)
    for xx, col, txt in ((0.55, RETAINED, ["Ground truth: should be retained", "Methods: retained by the method"]),
                         (3.10, REJECTED, ["Ground truth: should be rejected", "Methods: rejected by the method"])):
        kax.plot(xx, G_KEY_H * 0.5, marker="o", ms=3.2, mfc=col, mec="none", ls="none")
        for k, t in enumerate(txt):
            kax.text(xx + 0.10, G_KEY_H * (0.72 - 0.44 * k), t, fontsize=fs.FS_LEGEND, va="center", color=fs.INK)
    cols = [("Ground truth", None)] + [(n, n) for _, n in G_METHODS]
    yh = y_top - G_TITLE_H - G_KEY_H
    for j, (head, _) in enumerate(cols):
        xc = lab_w + j * (sz + gap) + sz / 2
        sh.text(xc, yh - 0.02, head.replace("ConfidenceOT-", "ConfidenceOT-\n").replace(" ", "\n", 1)
                if head != "Ground truth" else "Ground\ntruth", fontsize=fs.FS_SMALL, ha="center", va="top",
                color=fs.INK)
    x_end = lab_w + len(cols) * (sz + gap) - gap
    y = yh - G_HEAD_H
    for b, (u, case, tag) in enumerate(UNITS):
        if b:
            # light grey rule centred in the gap between the two cases
            rax = sh.ax(0.04, y - G_BLOCK_GAP / 2, x_end - 0.04, 0.001); fs.blank(rax)
            rax.set_xlim(0, 1); rax.set_ylim(0, 1); rax.axhline(0.5, color=fs.NEUTRAL, lw=0.6)
            y -= G_BLOCK_GAP
        # case name once, vertically centred on its two rows, joined to them by a bracket
        top, bot = y - row_h + 0.125 + sz, y - 2 * row_h + 0.125      # top edge of the Source maps, bottom of Target
        ymid = (top + bot) / 2
        sh.text(0.04, ymid, CASE_LABEL[tag], fontsize=fs.FS_TITLE, ha="left", va="center", color=fs.INK,
                linespacing=1.32)
        xb = 0.545
        bax = sh.ax(xb, bot, 0.05, top - bot); fs.blank(bax); bax.set_xlim(0, 1); bax.set_ylim(bot, top)
        bax.plot([1, 0, 0, 1], [top, top, bot, bot], color=fs.INK, lw=0.6, solid_capstyle="butt", clip_on=False)
        c = data[u]
        xl = (c.umap1.min(), c.umap1.max()); yl = (c.umap2.min(), c.umap2.max())
        pad = 0.03 * (xl[1] - xl[0]), 0.03 * (yl[1] - yl[0])
        for side in ("source", "target"):
            ylo = y - row_h + 0.125
            sh.text(lab_w - 0.05, ylo + sz / 2, side.capitalize(), fontsize=fs.FS_AXLAB, ha="right", va="center",
                    color=fs.INK)
            d = c[c.side == side]
            for j, (head, name) in enumerate(cols):
                ax = sh.ax(lab_w + j * (sz + gap), ylo, sz, sz); fs.blank(ax); ax.set_axis_on()
                ax.set_xticks([]); ax.set_yticks([])
                for sp in ax.spines.values():
                    sp.set_color(fs.GUIDE); sp.set_linewidth(0.5)
                ax.set_xlim(xl[0] - pad[0], xl[1] + pad[0]); ax.set_ylim(yl[0] - pad[1], yl[1] + pad[1])
                rej = d.should_reject.to_numpy(bool) if name is None else d[name].to_numpy(bool)
                for m, col, z in ((~rej, RETAINED, 1), (rej, REJECTED, 2)):     # rejected drawn on top, every map
                    ax.scatter(d.umap1[m], d.umap2[m], s=0.25, c=col, lw=0, alpha=0.8, rasterized=True, zorder=z)
                if name is not None:
                    sc = side_scores(c, name)
                    if side == "source":
                        check_scores(c, case, name, sc)
                    kind, v = sc[side]
                    ax.text(0.5, -0.03, f"{kind} {v:.2f}", transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top",
                            ha="center", color=fs.INK)
            y -= row_h
    return H


# --------------------------------------------------------------------------------------------- Supplementary 2 and 3
def matching_table() -> tuple[pd.DataFrame, pd.DataFrame]:
    E = pd.read_csv(EFF / "EFF_per_fit.tsv", sep="\t")
    E = E[E.method.isin(f2.METHODS) & E.case.isin([c for c, _ in MA])].copy()
    cot = E.method.isin(f2.COT)
    E["coupling_scored"] = np.where(cot, "ConfidenceOT M4-E retained x retained", "original coupling (no mask)")
    E["TP_m_scored"] = np.where(cot, E.TP_m, E.unmasked_TP_m)
    E["M_eval"] = np.where(cot, E.M_eff, E.unmasked_M_eff)
    E["matching_accuracy"] = np.where(E.M_eval > 0, E.TP_m_scored / E.M_eval, np.nan)
    stored = np.where(cot, E.mass_precision, E.unmasked_mass_precision)
    assert np.nanmax(np.abs(E.matching_accuracy.to_numpy() - stored)) < 1e-12
    assert (np.isnan(stored) == E.matching_accuracy.isna()).all()
    return E, summarise(E, "matching_accuracy")


def summarise(E: pd.DataFrame, col: str) -> pd.DataFrame:
    rows = []
    for (m, lv, case), g in E.groupby(["method", "level", "case"]):
        v = g.sort_values("replicate")[col].astype(float)
        ok = v.notna()
        rows.append({"method": m, "level": lv, "case": case, "replicates": len(g), "defined_replicates": int(ok.sum()),
                     "mean_defined": v[ok].mean() if ok.any() else np.nan,
                     "sd_defined": v[ok].std() if ok.sum() >= 2 else np.nan,
                     "flagged_replicates": int((g.flag.fillna("") != "").sum()) if "flag" in g else 0,
                     "pending_refit_replicates": 0, "values": list(v.to_numpy())})
    return pd.DataFrame(rows)


def dots(sh, d, levels, methods):
    ax = sh.fig.axes[-1]
    nm, gw = len(methods), 0.86
    w = gw / nm
    for i, lv in enumerate(levels):
        for j, mth in enumerate(methods):
            x = i + (j - (nm - 1) / 2) * w
            vals = [v for v in d.loc[(lv, mth)]["values"] if pd.notna(v)]
            ax.plot([x] * len(vals), vals, ls="none", marker="o", ms=1.1, mfc=fs.INK, mec="none", zorder=4,
                    clip_on=False)


def bar_sheet(name, levels, letters, panels, with_dots=False, keyfun=None):
    key_h = 0.86
    f2.PH = 1.08
    H = key_h + 0.10 + len(panels) * f2.PH + 0.10
    sh = fs.Sheet(7.2, H, name)
    (keyfun or fe.key)(sh, H - key_h - 0.05, key_h)
    if with_dots:
        kax = sh.fig.axes[-1]
        kax.plot(6.55, 0.12, marker="o", ms=1.6, mfc=fs.INK, mec="none", ls="none")
        kax.text(6.62, 0.12, "replicate", fontsize=fs.FS_LEGEND, va="center", color=fs.INK)
    y = H - key_h - 0.15
    for letter, (d, title, ylab, ymax) in zip(letters, panels):
        y -= f2.PH
        fe.bars(sh, d, letter, y, title, ylab, levels, ymax)
        if with_dots:
            dots(sh, d, levels, f2.METHODS)
    sh.save(OUT)


def figure2(s):
    key_h, a_h = 0.86, 3.00
    f2.PH = 0.98
    g_h = g_size()[1]
    top_h = a_h + 0.06 + key_h
    H = top_h + 0.10 + len(MAIN) * f2.PH + 0.18 + g_h + 0.05
    sh = fs.Sheet(7.2, H, "Figure2")
    import panel_a_design as pad
    ya = H - a_h
    ax = sh.ax(0, ya, 7.2, a_h); ax.set_xlim(0, 7.2); ax.set_ylim(0, a_h); ax.axis("off")
    pad.draw_R2(ax, 7.2, a_h)
    sh.panels["a"] = (0.0, ya, 7.2, H)
    fe.key(sh, H - top_h - 0.05, key_h)
    y = H - top_h - 0.15
    for letter, (ro, title, ylab) in zip("bcdef", MAIN):
        y -= f2.PH
        fe.bars(sh, fe.pick(s, readout=ro), letter, y, title, ylab, f2.LV9, 1.0)
    panel_g(sh, y - 0.18)
    sh.save(OUT)


def main():
    fs.apply()
    SRC.mkdir(parents=True, exist_ok=False)
    s = fe.table()
    s.to_csv(SRC / "EFF_summary_by_level.tsv", sep="\t", index=False)
    figure2(s)
    E, M = matching_table()
    E.to_csv(SRC / "SuppFig2_matching_accuracy_per_fit.tsv", sep="\t", index=False)
    M.drop(columns="values").assign(values_by_replicate=["; ".join("N/A" if pd.isna(v) else f"{v:.6f}" for v in x)
                                                         for x in M["values"]]).to_csv(
        SRC / "SuppFig2_matching_accuracy_summary.tsv", sep="\t", index=False)
    ma = [(M[M.case == c].set_index(["level", "method"]), t, "Accuracy", 1.0) for c, t in MA]
    bar_sheet("SupplementaryFigure2_matching_accuracy", f2.LV, "abc", ma, with_dots=True)
    if args.aligned:
        import supp3_aligned as s3
        s3.draw(fs, f2, OUT, SRC, EFF, ROWS, Path(args.aligned) / "rows")


if __name__ == "__main__":
    main()

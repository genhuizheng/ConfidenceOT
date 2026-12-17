"""Splatter N = 5,000 S1 / S2 / S2b (TACC jobs 1176013_[0-5], 2026-11-27) and the external methods on the v3 units
(splatter_ext, jobs 1164779 / 1164780 / 1176012): tables of the PLAN.md metrics, nothing else.

    python ot_depth_benchmark_20261117/summarize_n5000.py

Inputs (copied from TACC 2026-11-30, gitignored): results/ot_depth_benchmark_20261117/n5000_tacc_20261130/
{splatter_n5000,splatter_ext}/rows/*/{metrics,transitions}.tsv. Metrics are the PLAN's Splatter metrics (section
"Splatter metrics") and the external-method scoring (section "External OT methods", Scoring); the S2 readout is the
PLAN's key figure quantity (mass shares of Group1/2 source cells: correct, wrong similar-depth, wrong dissimilar-depth),
computed as in fig_splatter.s2_shares / fig_s2b.shares. Means over replicates 1-3 (N = 200: replicates 1-8). The N = 200
columns are the local results' means of the same metric on the same level x case (x arm x f) x cost x solver; the two
sizes are different simulations, so only means are set side by side. No selection, threshold or composite.
Writes n5000_tacc_20261130/tables/.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE.parent / "results" / "ot_depth_benchmark_20261117"
# results folder: the 2026-11-30 L0-L5 copy, or another (e.g. the L0-L6 folder) via OTDB_N5000_DIR
R = Path(os.environ.get("OTDB_N5000_DIR", str(RES / "n5000_tacc_20261130")))
TAB = R / "tables"
# the benchmark levels, L0 -> L6, each adding one factor (user 2026-12-16; no ablation arms in any readout)
LV_L0L5 = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"]
LV_L6 = [f"L6_cells{f}_{s}" for s in ("source", "target") for f in ("0p75", "0p5", "0p25")]
LV_ALL = LV_L0L5 + LV_L6
LV_LABEL = dict(zip(LV_L0L5, ["L0", "L1", "L2", "L3", "L4", "L5"])) | {
    v: f"L6 {v.split('_')[2][0].upper()}{v.split('_')[1][5:].replace('p', '.')}" for v in LV_L6}
THIN = ("Group1", "Group2")
S1_METRICS = ["correct_mass", "correct_mass_indep", "wrong_simdepth_mass", "depth_corr_count", "depth_corr_count_within",
              "depth_corr_feature", "depth_gap_ratio", "transported_share_unmatched_source", "transported_share_unmatched_target",
              "rejected_fraction_shared_source", "rejected_fraction_unmatched_source", "rejected_fraction_shared_target",
              "rejected_fraction_unmatched_target", "rejection_depth_corr_source", "rejection_depth_corr_target",
              "asserted_mass", "false_asserted_share", "asserted_depth_corr_count", "eta2_depth_group_source", "eta2_depth_group_target", "marginal_error"]


def concat(root: Path, fn: str) -> pd.DataFrame:
    return pd.concat([pd.read_csv(f, sep="\t") for f in sorted(root.glob(f"rows/*/{fn}"))], ignore_index=True)


def shares(t: pd.DataFrame, k: list[str]) -> pd.DataFrame:
    """Shares of the transported mass of Group1/2 source cells (fig_splatter.s2_shares without the marginal column)."""
    x = t[t.source_group.isin(THIN)].copy()
    x["cat"] = np.where(x.source_group == x.target_group, "correct",
                        np.where(x.target_group.isin(THIN), "wrong_dissimilar_depth", "wrong_similar_depth"))
    s = x.groupby(k + ["cat"]).mass.sum().unstack(fill_value=0.0)
    return s.div(s.sum(1), axis=0).reset_index()


def n200() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Local N = 200 metrics and S2 transitions, every cost x solver (C1/C2: splatter + splatter_s2b; C3/C4:
    splatter_best; confidenceot_bot: splatter_cotbot)."""
    m1 = [RES / "splatter/METRICS_s1.tsv", RES / "splatter_best/s1/METRICS_s1.tsv", RES / "splatter_cotbot/s1/METRICS_s1.tsv"]
    m2 = [RES / "splatter/METRICS_s2.tsv", RES / "splatter_s2b/METRICS_s2.tsv", RES / "splatter_best/s2/METRICS_s2.tsv",
          RES / "splatter_best/s2b/METRICS_s2.tsv", RES / "splatter_cotbot/s2/METRICS_s2.tsv", RES / "splatter_cotbot/s2b/METRICS_s2.tsv"]
    t2 = [p.with_name(p.name.replace("METRICS", "TRANSITIONS")) for p in m2]
    rd = lambda ps: pd.concat([pd.read_csv(p, sep="\t") for p in ps if p.exists()], ignore_index=True)
    m = pd.concat([rd(m1).assign(stage="s1"), rd(m2).assign(stage="s2")], ignore_index=True)
    t = rd(t2)
    if "level" not in t:  # S2 on L0 was written without a level column
        t["level"] = "L0_matched"
    t["level"] = t["level"].fillna("L0_matched")
    m.loc[(m.stage == "s2") & m.level.isna(), "level"] = "L0_matched"
    return m, t


def main():
    TAB.mkdir(parents=True, exist_ok=True)
    m = concat(R / "splatter_n5000", "metrics.tsv")
    t = concat(R / "splatter_n5000", "transitions.tsv")
    m.to_csv(R / "METRICS_n5000.tsv", sep="\t", index=False)
    t.to_csv(R / "TRANSITIONS_n5000.tsv", sep="\t", index=False)
    print("N=5000 fits", len(m), m.status.value_counts().to_dict(), "replicates", sorted(m.replicate.unique()))
    a, ta = n200()

    # S1: level x case x cost x solver
    k1 = ["level", "case", "cost", "solver"]
    s1 = m[m.stage == "s1"].groupby(k1)[S1_METRICS].mean()
    s1_200 = a[a.stage == "s1"].groupby(k1)[[c for c in S1_METRICS if c in a]].mean()
    s1.round(4).to_csv(TAB / "S1_metrics_mean_N5000.tsv", sep="\t")
    s1.join(s1_200, rsuffix="_N200").round(4).to_csv(TAB / "S1_metrics_mean_N5000_vs_N200.tsv", sep="\t")

    # S2 / S2b: level x arm x f x cost x solver
    k2 = ["level", "arm", "f", "cost", "solver"]
    s2m = m[m.stage == "s2"].groupby(k2)[["correct_mass", "correct_mass_indep", "wrong_simdepth_mass", "depth_corr_count",
                                          "depth_corr_count_within", "depth_gap_ratio", "rejected_fraction_shared_source",
                                          "rejected_fraction_shared_target", "asserted_mass",
                                          "false_asserted_share", "asserted_depth_corr_count"]].mean()
    s2m.round(4).to_csv(TAB / "S2_S2b_metrics_mean_N5000.tsv", sep="\t")
    sh = shares(t[t.stage == "s2"], ["replicate"] + k2).groupby(k2).mean(numeric_only=True).drop(columns="replicate")
    sh200 = shares(ta, ["replicate"] + k2).groupby(k2).mean(numeric_only=True).drop(columns="replicate")
    sh.round(4).to_csv(TAB / "S2_S2b_group12_mass_shares_N5000.tsv", sep="\t")
    sh.join(sh200, rsuffix="_N200").round(4).to_csv(TAB / "S2_S2b_group12_mass_shares_N5000_vs_N200.tsv", sep="\t")
    # ConfidenceOT's full coupling carries uniform mass on rejected rows (RESULTS_SPLATTER.md, "ConfidenceOT readout"):
    # its shares above are full-coupling values; read it by false_asserted_share and the rejected fractions.
    # Group1/2 source share of the transported mass relative to the independent coupling's (fig_splatter's
    # transported_fraction, with the independent coupling a x b as the marginal instead of the gate table)
    x = t[t.stage == "s2"]
    kk = ["replicate"] + k2[:-1]
    g12 = x[x.source_group.isin(THIN)].groupby(kk + ["solver"]).mass.sum().unstack()
    rel = g12 / x.groupby(kk + ["solver"]).mass.sum().unstack()
    rel.div(rel["independent"], axis=0).groupby(k2[:-1]).mean().round(4).to_csv(
        TAB / "S2_S2b_group12_transported_fraction_N5000.tsv", sep="\t")

    # External methods (60 v3 units): per method x solver x level x case, mean over replicates
    e = concat(R / "splatter_ext", "metrics.tsv")
    e.to_csv(R / "METRICS_ext.tsv", sep="\t", index=False)
    e["solver"] = e.solver.fillna(e.method)
    ecols = ["correct_mass", "correct_mass_indep", "wrong_simdepth_mass", "depth_corr_count", "depth_corr_count_within",
             "depth_corr_feature", "depth_gap_ratio", "rel_mass_unmatched_source", "rel_mass_shared_source",
             "rel_mass_unmatched_target", "rel_mass_shared_target", "unmatched_auroc_source", "unmatched_auroc_target",
             "nn_correct_share", "nn_depth_corr_count", "src_weight_zero_share", "weight_unmatched_source",
             "weight_shared_source", "solver_substitution"]
    e[ecols] = e[ecols].apply(pd.to_numeric, errors="coerce")
    ke = ["method", "solver", "level", "case"]
    g = e.groupby(ke)
    out = g[ecols].mean().join(g.size().rename("n_rows"))
    out.round(4).to_csv(TAB / "EXT_metrics_mean.tsv", sep="\t")
    cnt = e.groupby(["method", "solver"]).size().rename("rows")
    cnt.to_csv(TAB / "EXT_row_counts.tsv", sep="\t")
    print(cnt.to_string())
    method_tables(m, e)
    # five-way comparison (exact BOT, BOT, UOT, ConfidenceOT-BOT, ConfidenceOT-UOT) at both sizes
    five_way(m, t, "N5000")
    a2 = a.copy()
    if "case" in a2:
        a2["case"] = a2.case.fillna("all_shared")
    five_way(a2, ta.assign(stage="s2").pipe(lambda d: pd.concat([d, n200_s1_transitions()], ignore_index=True)), "N200")
    f1_tables()
    ext_by_level()


F1_CONFIGS = {"C1": "ranknm256-midrank|none|scale|cos|pca50", "C3": "ranknm512-expected|none|noscale|cos|pca30",
              "C4": "logcpm|none|noscale|cos|pca30"}


def f1_tables() -> pd.DataFrame:
    """The primary metric: Case 2 Rejection F1 (effective readout, summarize_local.py) of ConfidenceOT-UOT and
    ConfidenceOT-BOT on the 60 Splatter N = 5,000 units, from the two v3 grids, with the protocol's companions (Case 1
    FRR, Case 2 precision / recall, Case 3 recall and false asserted mass) and its reference value reject_all_f1 (F1 of
    rejecting every cell). Gate-free solvers output no rejection, so they have no F1. Writes F1_PRIMARY_C1C3C4.tsv."""
    g = RES / "bot_uot_grid"
    cols = ["case1_frr_eff", "case2_f1_eff", "case2_precision", "case2_recall", "case2_other_frr", "case3_recall_eff",
            "case3_false_asserted_mass", "reject_all_f1", "case2_f1_eff_rep_sd"]
    out = []
    for b, name in (("uot", "ConfidenceOT-UOT"), ("bot", "ConfidenceOT-BOT")):
        x = pd.read_csv(g / b / "GRID_SUMMARY_v3tacc.tsv", sep="\t")
        for k, cid in F1_CONFIGS.items():
            d = x[x.config_id == cid][["level"] + [c for c in cols if c in x]].copy()
            d.insert(0, "method", name); d.insert(0, "cost", k)
            out.append(d)
    out = pd.concat(out, ignore_index=True)
    out.round(4).to_csv(TAB / "F1_PRIMARY_C1C3C4.tsv", sep="\t", index=False)
    m = out.groupby(["cost", "method"])[["case2_f1_eff", "case1_frr_eff", "case3_recall_eff"]].mean()
    m["case2_f1_eff_worst_level"] = out.groupby(["cost", "method"]).case2_f1_eff.min()
    m.round(4).to_csv(TAB / "F1_PRIMARY_mean_L1L5.tsv", sep="\t")
    return out


def ext_by_level() -> None:
    """External methods and both ConfidenceOT variants (C1) on the 60 units, per level L1-L5, mean ± SD over replicates:
    matching accuracy (couplings: correct-group share of the coupling; ConfidenceOT: on retained x retained), within-group
    depth correlation, unmatched AUROC (threshold-free, low relative mass = unmatched), and the share of each method's
    own transported mass that links different groups in the disjoint case (ConfidenceOT: false asserted mass, absolute).
    No F1 here (F1_BY_SCENARIO.md). Writes EXT_BY_LEVEL.md / .tsv."""
    e = pd.read_csv(R / "METRICS_ext.tsv", sep="\t", low_memory=False)
    e = e[e.solver.isna() | (e.solver == e.method)].copy()
    f = R / "confidenceot_ext" / "CONFIDENCEOT_C1_EXT_METRICS.tsv"
    if f.exists():
        c = pd.read_csv(f, sep="\t")
        c["method"] = c.backbone.map({"uot": "ConfidenceOT-UOT (C1)", "balanced": "ConfidenceOT-BOT (C1)"})
        c = c.rename(columns={"retained_correct_share": "correct_mass", "retained_depth_corr_count_within": "depth_corr_count_within",
                              "mass_auroc_source": "unmatched_auroc_source", "mass_auroc_target": "unmatched_auroc_target"})
        c["disjoint_wrong"] = c.false_asserted_mass
        e = pd.concat([e, c], ignore_index=True)
    e.loc[~e.method.str.startswith("ConfidenceOT"), "disjoint_wrong"] = 1 - e.correct_mass
    # balanced plans move every cell's full mass: their relative row / column masses are equal in theory, so a mass
    # AUROC only ranks numerical residue (solver tolerance) and is not applicable (user 2026-11-30)
    bal = e.method.isin(["moscot_bal", "moscot_temporal", "cinemaot_tutorial", "cinemaot_default", "ConfidenceOT-BOT (C1)"])
    e.loc[bal, ["unmatched_auroc_source", "unmatched_auroc_target"]] = np.nan
    lv = ["L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"]
    meth = ["wot", "moscot_bal", "moscot_unbal", "moscot_temporal", "cinemaot_tutorial", "cinemaot_default", "cinemaotw",
            "ConfidenceOT-UOT (C1)", "ConfidenceOT-BOT (C1)"]
    spec = [("Case1_all_shared", "correct_mass", "All shared: matching accuracy"),
            ("Case2_source_unmatched", "correct_mass", "Source unmatched: matching accuracy"),
            ("Case2_target_unmatched", "correct_mass", "Target unmatched: matching accuracy"),
            ("Case1_all_shared", "depth_corr_count_within", "All shared: within-group depth correlation"),
            ("Case2_source_unmatched", "unmatched_auroc_source", "Source unmatched: unmatched AUROC (source)"),
            ("Case2_target_unmatched", "unmatched_auroc_target", "Target unmatched: unmatched AUROC (target)"),
            ("Case3_none_shared", "disjoint_wrong", "Both unmatched: wrong-group share of transported mass (ConfidenceOT: false asserted mass)")]
    rows, lines = [], ["# External methods vs ConfidenceOT-UOT / -BOT on the 60 units (mean ± SD over replicates 1-3)", ""]
    for case, col, title in spec:
        d = e[e.case == case].groupby(["method", "level"])[col].agg(["mean", "std"]).reset_index()
        d.insert(0, "readout", title); rows.append(d)
        lines += [f"**{title}**", "", "| Method | L1 | L2 | L3 | L4 | L5 |", "|---|---|---|---|---|---|"]
        for mth in meth:
            x = d[d.method == mth].set_index("level")
            if x.empty or x["mean"].isna().all():
                lines.append(f"| {mth} | " + " | ".join(["n/a"] * 5) + " |"); continue
            lines.append(f"| {mth} | " + " | ".join(
                (f"{x.loc[v, 'mean']:.3f} ± {x.loc[v, 'std']:.3f}" if v in x.index and pd.notna(x.loc[v, "mean"]) else "n/a") for v in lv) + " |")
        lines.append("")
    pd.concat(rows).round(4).to_csv(TAB / "EXT_BY_LEVEL.tsv", sep="\t", index=False)
    (TAB / "EXT_BY_LEVEL.md").write_text("\n".join(lines), encoding="utf-8")


def n200_s1_transitions() -> pd.DataFrame:
    ps = [RES / "splatter/TRANSITIONS_s1.tsv", RES / "splatter_best/s1/TRANSITIONS_s1.tsv"]
    t = pd.concat([pd.read_csv(p, sep="\t") for p in ps if p.exists()], ignore_index=True)
    t["stage"] = "s1"
    return t


FIVE = {"emd": "Exact BOT", "sinkhorn": "BOT (entropic)", "uot": "UOT (entropic)", "confidenceot_bot": "ConfidenceOT-BOT",
        "confidenceot": "ConfidenceOT-UOT"}
GATED = ("confidenceot", "confidenceot_bot")


def unmatched_share(t: pd.DataFrame) -> pd.DataFrame:
    """Per S1 unit: the share of each side's cells in populations absent from the other side (from the marginals of the
    independent coupling a x b, cost C1)."""
    x = t[(t.stage == "s1") & (t.solver == "independent") & (t.cost == "C1")]
    rows = []
    for (lv, case, rep), d in x.groupby(["level", "case", "replicate"]):
        a = d.groupby("source_group").mass.sum(); b = d.groupby("target_group").mass.sum()
        a, b = a / a.sum(), b.reindex(a.index.union(b.index), fill_value=0); b = b / b.sum(); a = a.reindex(b.index, fill_value=0)
        rows.append({"level": lv, "case": case, "replicate": rep, "unmatched_share_source": float(a[(a > 0) & (b == 0)].sum()),
                     "unmatched_share_target": float(b[(b > 0) & (a == 0)].sum())})
    return pd.DataFrame(rows)


def five_way(m: pd.DataFrame, t: pd.DataFrame, tag: str) -> pd.DataFrame:
    """Exact BOT, entropic BOT, entropic UOT, ConfidenceOT-BOT and ConfidenceOT-UOT side by side, one row per
    stage x level x case / arm x f x cost x method (mean over replicates). Denominators:
      matching_accuracy_retained   correct-group mass / mass on the retained support. Gate-free solvers retain every cell,
                                   so the support is the whole coupling (denominator = its transported mass); ConfidenceOT
                                   variants: retained x retained (denominator = asserted mass) = 1 - false_asserted_share.
                                   Undefined (NaN) on populations_disjoint, where no correct partner exists.
      false_asserted_mass          different-group mass on the retained support, unnormalised (the disjoint readout):
                                   ConfidenceOT on retained x retained (0 when nothing is asserted), gate-free solvers on
                                   the whole coupling
      retained_cell_fraction_{side} ConfidenceOT: cells kept by the gate / cells of the side (gate-free: 1 by construction)
      rejection_recall_{side}      ConfidenceOT: rejected cells of absent populations / cells of absent populations
      false_rejection_{side}       ConfidenceOT: rejected cells of shared populations / cells of shared populations
      transported_mass             total coupling mass; for UOT the mass coverage of its relaxed marginals (not a rejection);
                                   balanced plans 1
      mass_coverage_unmatched_{side} / mass_coverage_shared_{side}  gate-free solvers only: transported share of the
                                   population's marginal mass (UOT < 1; balanced 1 by construction). Not given for the
                                   ConfidenceOT variants, whose rejected rows carry uniform mass
      depth_corr_retained          coupling-weighted log nCount correlation over all pairs of the retained support
                                   (gate-free: depth_corr_count; ConfidenceOT: asserted_depth_corr_count)
      depth_corr_within            the same within correct-group pairs: gate-free solvers only (the ConfidenceOT
                                   retained-block value needs the coupling, not kept for these runs)
      rejection_depth_corr_{side}  ConfidenceOT: Spearman of log nCount with rejection among shared cells
    """
    x = m[m.solver.isin(list(FIVE))].copy()
    x["method"] = x.solver.map(FIVE)
    g = x.solver.isin(GATED)
    x["matching_accuracy_retained"] = np.where(g, 1 - x.false_asserted_share, x.correct_mass)
    x.loc[x.case == "populations_disjoint", "matching_accuracy_retained"] = np.nan
    x["depth_corr_retained"] = np.where(g, x.asserted_depth_corr_count, x.depth_corr_count)
    x["depth_corr_within"] = np.where(g, np.nan, x.depth_corr_count_within)
    us = unmatched_share(t)
    x = x.merge(us, on=["level", "case", "replicate"], how="left")
    for side in ("source", "target"):
        u = x[f"unmatched_share_{side}"].fillna(0)
        rej = (u * x[f"rejected_fraction_unmatched_{side}"].fillna(0) + (1 - u) * x[f"rejected_fraction_shared_{side}"].fillna(0))
        x[f"retained_cell_fraction_{side}"] = np.where(g, 1 - rej, 1.0)
        x[f"rejection_recall_{side}"] = np.where(g, x[f"rejected_fraction_unmatched_{side}"], np.nan)
        x[f"false_rejection_{side}"] = np.where(g, x[f"rejected_fraction_shared_{side}"], np.nan)
        x[f"mass_coverage_unmatched_{side}"] = np.where(g, np.nan, x[f"transported_share_unmatched_{side}"])
        x[f"mass_coverage_shared_{side}"] = np.where(g, np.nan, x[f"transported_share_shared_{side}"])
        x[f"rejection_depth_corr_{side}"] = np.where(g, x[f"rejection_depth_corr_{side}"], np.nan)
    # wrong-group mass on the retained support (unnormalised): ConfidenceOT on retained x retained (0 when nothing is
    # asserted); gate-free solvers on the whole coupling, (1 - correct_mass) x transported mass
    x["false_asserted_mass"] = np.where(g, np.where(x.asserted_mass > 0, x.asserted_mass * x.false_asserted_share, 0.0),
                                        (1 - x.correct_mass) * x.transported_mass)
    if "arm" not in x:
        x["arm"] = np.nan
    if "f" not in x:
        x["f"] = np.nan
    x["arm"] = x.arm.fillna("native"); x["f"] = x.f.fillna(1.0)
    cols = ["matching_accuracy_retained", "false_asserted_mass", "retained_cell_fraction_source", "retained_cell_fraction_target",
            "rejection_recall_source", "rejection_recall_target", "false_rejection_source", "false_rejection_target",
            "transported_mass", "mass_coverage_unmatched_source", "mass_coverage_unmatched_target", "mass_coverage_shared_source",
            "mass_coverage_shared_target", "depth_corr_retained", "depth_corr_within", "rejection_depth_corr_source",
            "rejection_depth_corr_target"]
    k = ["stage", "level", "case", "arm", "f", "cost", "method"]
    out = x.groupby(k, dropna=False)[cols].mean()
    out.insert(0, "n_replicates", x.groupby(k, dropna=False).size())
    out.round(4).to_csv(TAB / f"FIVE_WAY_{tag}.tsv", sep="\t")
    out = out.reset_index()
    five_way_compact(out, tag)
    return out


def five_way_compact(fw: pd.DataFrame, tag: str) -> pd.DataFrame:
    """Per cost x method x scenario: mean, min and max over levels of the level means (one metric per column; each
    metric keeps its own denominator, see five_way). Side-specific rejection metrics are read on the side that holds the
    absent population (lost: source, emerged: target); false rejection also on the other side."""
    sc = {"native all_shared": (fw.stage == "s1") & (fw.case == "all_shared"),
          "native population_lost": (fw.stage == "s1") & (fw.case == "population_lost"),
          "native population_emerged": (fw.stage == "s1") & (fw.case == "population_emerged"),
          "native populations_disjoint": (fw.stage == "s1") & (fw.case == "populations_disjoint"),
          "S2 conflict f0.1": (fw.stage == "s2") & (fw.arm == "conflict") & (fw.f == 0.1),
          "S2 aligned f0.1": (fw.stage == "s2") & (fw.arm == "aligned") & (fw.f == 0.1),
          "S2 global f0.1": (fw.stage == "s2") & (fw.arm == "global") & (fw.f == 0.1)}
    col = {"native all_shared": ["matching_accuracy_retained", "retained_cell_fraction_source", "retained_cell_fraction_target",
                                 "false_rejection_source", "false_rejection_target", "transported_mass", "depth_corr_retained",
                                 "depth_corr_within", "rejection_depth_corr_target"],
           "native population_lost": ["matching_accuracy_retained", "rejection_recall_source", "false_rejection_source",
                                      "false_rejection_target", "mass_coverage_unmatched_source", "mass_coverage_shared_source",
                                      "transported_mass", "depth_corr_retained"],
           "native population_emerged": ["matching_accuracy_retained", "rejection_recall_target", "false_rejection_target",
                                         "false_rejection_source", "mass_coverage_unmatched_target", "mass_coverage_shared_target",
                                         "transported_mass", "depth_corr_retained"],
           "native populations_disjoint": ["false_asserted_mass", "retained_cell_fraction_source", "retained_cell_fraction_target",
                                           "rejection_recall_source", "rejection_recall_target", "transported_mass"],
           # all-pair depth correlation is not read in S2: depth tracks the thinned groups there, so it follows matching
           "S2 conflict f0.1": ["matching_accuracy_retained", "false_rejection_source", "false_rejection_target", "depth_corr_within"],
           "S2 aligned f0.1": ["matching_accuracy_retained", "false_rejection_source", "false_rejection_target", "depth_corr_within"],
           "S2 global f0.1": ["matching_accuracy_retained", "false_rejection_source", "false_rejection_target", "retained_cell_fraction_source"]}
    rows = []
    for s, msk in sc.items():
        d = fw[msk]
        for (cost, meth), e in d.groupby(["cost", "method"]):
            for c in col[s]:
                v = e[c].dropna()
                rows.append({"scenario": s, "cost": cost, "method": meth, "metric": c, "levels": int(v.size),
                             "mean": v.mean() if v.size else np.nan, "min": v.min() if v.size else np.nan,
                             "max": v.max() if v.size else np.nan})
    out = pd.DataFrame(rows)
    order = list(FIVE.values())
    out["method"] = pd.Categorical(out.method, order)
    out = out.sort_values(["scenario", "metric", "cost", "method"])
    out.round(4).to_csv(TAB / f"FIVE_WAY_COMPACT_{tag}.tsv", sep="\t", index=False)
    return out


def span(g, col):
    """mean and min-max over levels of one metric (no aggregation across metrics)."""
    v = g[col]
    return pd.DataFrame({f"{col}_mean": v.mean(), f"{col}_min": v.min(), f"{col}_max": v.max()})


def method_tables(m: pd.DataFrame, e: pd.DataFrame) -> None:
    """Compact comparison tables, one metric per column group (mean and range over levels of the per-level means).
    COMPARISON_solvers_N5000.tsv: the seven solvers x four cost families on the N = 5,000 S1 / S2 / S2b units.
    COMPARISON_external_methods.tsv: the external methods and ConfidenceOT C1 on the 60 v3 units."""
    s1 = m[m.stage == "s1"].copy()
    s1["matching"] = np.where(s1.solver.isin(["confidenceot", "confidenceot_bot"]), 1 - s1.false_asserted_share, s1.correct_mass)
    lv = lambda d, col: d.groupby(["cost", "solver", "level"])[[col]].mean().groupby(level=["cost", "solver"])
    sh = s1[s1.case == "all_shared"]
    parts = [span(lv(sh, "matching"), "matching").add_prefix("allshared_"),
             span(lv(sh, "depth_corr_count_within"), "depth_corr_count_within").add_prefix("allshared_")]
    for case, side in (("population_lost", "source"), ("population_emerged", "target")):
        d = s1[s1.case == case]
        for col in (f"transported_share_unmatched_{side}", f"rejected_fraction_unmatched_{side}", f"rejected_fraction_shared_{side}"):
            parts.append(span(lv(d, col), col).add_prefix(f"{case}_"))
    dj = s1[s1.case == "populations_disjoint"]
    parts.append(span(lv(dj, "asserted_mass"), "asserted_mass").add_prefix("disjoint_"))
    t = pd.read_csv(R / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False)
    k2 = ["replicate", "level", "arm", "f", "cost", "solver"]
    s2 = shares(t[t.stage == "s2"], k2)
    for arm in ("conflict", "aligned", "global"):
        d = s2[(s2.arm == arm) & (s2.f == 0.1)]
        g = d.groupby(["cost", "solver", "level"]).correct.mean().to_frame().groupby(["cost", "solver"])
        parts.append(span(g, "correct").add_prefix(f"s2_{arm}_f0.1_group12_"))
    out = pd.concat(parts, axis=1)
    out = out.rename(index=FIVE | {"partial": "Partial OT (m 0.8)", "independent": "Independent"}, level="solver")
    out.round(4).to_csv(TAB / "COMPARISON_solvers_N5000.tsv", sep="\t")
    # external methods + ConfidenceOT C1 on the 60 units
    x = e[e.solver == e.method].copy()
    f = R / "confidenceot_ext" / "CONFIDENCEOT_C1_EXT_METRICS.tsv"
    if f.exists():
        c = pd.read_csv(f, sep="\t")
        c["method"] = c.backbone.map({"uot": "ConfidenceOT-UOT (C1)", "balanced": "ConfidenceOT-BOT (C1)"})
        c = c.rename(columns={"retained_correct_share": "correct_mass", "retained_depth_corr_count_within": "depth_corr_count_within",
                              "mass_auroc_source": "unmatched_auroc_source", "mass_auroc_target": "unmatched_auroc_target"})
        x = pd.concat([x, c], ignore_index=True)
    # mass AUROC is not applicable to balanced plans (equal row / column masses in theory)
    bal = x.method.isin(["moscot_bal", "moscot_temporal", "cinemaot_tutorial", "cinemaot_default", "ConfidenceOT-BOT (C1)"])
    x.loc[bal, ["unmatched_auroc_source", "unmatched_auroc_target"]] = np.nan
    lv2 = lambda d, col: d.groupby(["method", "level"])[[col]].mean().groupby(level="method")
    c1, ss, st, c3 = (x[x.case == k] for k in ("Case1_all_shared", "Case2_source_unmatched", "Case2_target_unmatched", "Case3_none_shared"))
    parts = [span(lv2(c1, "correct_mass"), "correct_mass").add_prefix("case1_"),
             span(lv2(c1, "depth_corr_count_within"), "depth_corr_count_within").add_prefix("case1_"),
             span(lv2(ss, "unmatched_auroc_source"), "unmatched_auroc_source").add_prefix("case2src_"),
             span(lv2(st, "unmatched_auroc_target"), "unmatched_auroc_target").add_prefix("case2tgt_"),
             span(lv2(c1, "nn_correct_share"), "nn_correct_share").add_prefix("case1_")]
    for col, d, pre in (("total_transported_mass", c1, "case1_"), ("retained_fraction_source", c1, "case1_"),
                        ("retained_fraction_target", c1, "case1_"), ("rejection_recall_source", ss, "case2src_"),
                        ("false_rejection_source", ss, "case2src_"), ("rejection_recall_target", st, "case2tgt_"),
                        ("false_rejection_target", st, "case2tgt_"), ("false_asserted_mass", c3, "case3_"),
                        ("false_asserted_share", c1, "case1_")):
        if col in d:
            parts.append(span(lv2(d, col), col).add_prefix(pre))
    pd.concat(parts, axis=1).round(4).to_csv(TAB / "COMPARISON_external_methods.tsv", sep="\t")
    # map methods with their baselines (nearest-target readout)
    mp = e[e.method.isin(["cellot", "otcfm", "sbcfm"]) & (e.case == "Case1_all_shared")]
    mp.groupby(["method", "solver", "level"])[["nn_correct_share", "nn_depth_corr_count"]].mean().round(4).to_csv(
        TAB / "COMPARISON_map_methods_with_baselines.tsv", sep="\t")


if __name__ == "__main__":
    main()

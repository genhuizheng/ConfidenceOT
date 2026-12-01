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

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE.parent / "results" / "ot_depth_benchmark_20261117"
R = RES / "n5000_tacc_20261130"
TAB = R / "tables"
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


if __name__ == "__main__":
    main()

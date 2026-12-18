"""Summarise emerged_decomp.py (L4 vs L5 gate-decision decomposition) per replicate. Read-only, local.

    python decomp_analysis.py --rows RESULTS/out_decomp/rows --pert RESULTS/perturbation_genes --out RESULTS

Writes
  decomp_units.tsv   per unit: c, cost scale, eps check (rank-1 residual), gate reproduction, HVG Jaccard L4 vs L5,
                     perturbed genes among the HVGs, source / target potentials by group
  decomp_groups.tsv  per unit x side x group x (retained / rejected): cells, actual terminal-coupling decomposition
                     (same / cross partner mass share, mass-weighted same / cross cost, coefficient parts K_same / K_cross
                     scaled by the cell's initial mass), proximity form at the terminal potentials (same share, Cs', Cx',
                     L), marginal ratios, and the attribution of L > c (same-group cost alone > c; cross-group transport
                     flips it; L <= c, i.e. retained under the proximity form at the terminal potentials), plus the
                     threshold check (L between this level's c and the other level's c)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

LEV = {"L4_batch_perturb": "L4", "L5_batch_perturb_imbalance": "L5"}
CFG = {"ranknm256-midrank|none|scale|cos|pca50": "C1", "ranknm256-production|none|noscale|cos|pca30": "base"}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--rows", type=Path, required=True)
    p.add_argument("--pert", type=Path, default=None, help="dir with <level>__rep<r>.txt perturbed gene ids")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    U, Gr = [], []
    recs = {}
    for f in sorted(a.rows.glob("*/*/record.json")):
        r = json.loads(f.read_text()); key = (LEV[r["level"]], int(r["replicate"]), r["bc"].replace("population_", ""), CFG[r["config_id"]])
        recs[key] = (r, f.parent)
    for key, (r, d) in recs.items():
        lv, rep, bc, cfg = key
        other = recs.get(("L5" if lv == "L4" else "L4", rep, bc, cfg))
        c_other = other[0]["rejection_cost"] if other else np.nan
        u = dict(level=lv, rep=rep, bc=bc, config=cfg, c=r["rejection_cost"], c_other_level=c_other, cost_scale=r["cost_scale"],
                 mnn_weight=r["mnn_weight"], rank1_resid_max=r["rank1_resid_max"], rank1_resid_q99=r["rank1_resid_q99"],
                 target_gate_reproduced=r["target_gate_reproduced"] / r["n_target"], source_gate_reproduced=r["source_gate_reproduced"] / r["n_source"],
                 target_ties=r["target_gate_tie"], cost_median_rel_err=abs(r["cost_median_recomputed"] - r["cost_median_recorded"]) / r["cost_median_recorded"],
                 cost_max_rel_err=abs(r["cost_max_recomputed"] - r["cost_max_recorded"]) / r["cost_max_recorded"],
                 transported_mass=r["transported_mass"], block_mass=r["block_mass"],
                 prox_vs_actual_retained_maxdiff=r["target_prox_vs_actual_samefrac_maxdiff_retained"])
        if other:
            h1, h2 = set(r["hvg"]), set(other[0]["hvg"]); u["hvg_jaccard_L4_L5"] = len(h1 & h2) / len(h1 | h2)
        if a.pert is not None and (a.pert / f"{r['level']}__rep{rep}.txt").exists():
            pg = set((a.pert / f"{r['level']}__rep{rep}.txt").read_text().split())
            u["hvg_perturbed_genes"] = len(set(r["hvg"]) & pg); u["n_hvg"] = len(r["hvg"])
        for side, dd in (("source", r["source_logA_by_group"]), ("target", r["target_logB_by_group"])):
            for g, v in dd.items():
                u[f"{side}_logpot_{g}"] = v
        U.append(u)
        c = r["rejection_cost"]
        for side in ("target", "source"):
            t = pd.read_csv(d / f"{side}_cells.tsv.gz", sep="\t")
            n = len(t)
            for (g, ret), h in t.groupby(["group", "retained"]):
                L = h.prox_L
                row = dict(level=lv, rep=rep, bc=bc, config=cfg, side=side, group=g, retained=bool(ret), cells=len(h), c=c,
                           share_of_group=len(h) / int((t.group == g).sum()),
                           same_frac=h.same_frac.mean(), cross_frac=1 - h.same_frac.mean(), Cs=h.Cs.mean(), Cx=h.Cx.mean(),
                           K_same=(h.K_same * n).mean(), K_cross=(h.K_cross * n).mean(), K=(h.K * n).mean(),
                           col_over_initial=h.col_over_initial.mean(), block_over_initial=h.block_over_initial.mean(),
                           prox_same_frac=h.prox_same_frac.mean(), prox_Cs=h.prox_Cs.mean(), prox_Cx=h.prox_Cx.mean(), prox_L=L.mean(),
                           attr_same_alone_gt_c=float((h.prox_Cs > c).mean()),
                           attr_cross_flips=float(((h.prox_Cs <= c) & (L > c)).mean()),
                           attr_L_le_c=float((L <= c).mean()),
                           L_between_c_and_other_c=float(((L > min(c, c_other)) & (L <= max(c, c_other))).mean()) if np.isfinite(c_other) else np.nan)
                Gr.append(row)
    pd.DataFrame(U).sort_values(["bc", "config", "level", "rep"]).to_csv(a.out / "decomp_units.tsv", sep="\t", index=False)
    pd.DataFrame(Gr).sort_values(["bc", "config", "side", "group", "retained", "level", "rep"]).to_csv(a.out / "decomp_groups.tsv", sep="\t", index=False)
    print(len(U), "units;", len(Gr), "group rows")


if __name__ == "__main__":
    main()

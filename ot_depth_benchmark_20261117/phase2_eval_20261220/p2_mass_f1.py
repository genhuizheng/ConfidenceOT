"""Mass-F1 for every Phase 2 fit (user 2026-12-21: Mass-F1 replaces CMR; nothing else changes). Read-only on the Phase 2
rows; no OT is refitted.

    python p2_mass_f1.py --out P2/out_v1 --dest P2/out_v1/massf1

Definition (user 2026-12-21), over the shared populations S of the unit, with A_g / B_g the group masses of the
independent coupling (a_i = 1/n, b_j = 1/m; the A_g, B_g of unified_metrics.py) and m_g the mass the coupling puts
between group g on the source and group g on the target:
    M*    = sum_{g in S} min(A_g, B_g)
    TP_m  = sum_{g in S} min(m_g, A_g, B_g)
    M_eff = total mass of the effective coupling
    FP_m  = M_eff - TP_m,   FN_m = M* - TP_m
    Mass-F1 = 2 TP_m / (2 TP_m + FP_m + FN_m) = 2 TP_m / (M_eff + M*)
Effective coupling: ConfidenceOT (M4-E) the retained x retained block (group_mass_m4e_block.tsv); every other method its
whole coupling (classical group_mass_{emd,sinkhorn,uot}.tsv, natives group_mass_common.tsv on the common scale, WOT as
pi / n). No 0.5 cutoff is involved. TP_m and M* are exactly the CMR numerator and denominator already stored
(unified_groups.tsv: credited, capacity); M_eff is the sum of the stored group x group mass matrix, whose diagonal is
checked against the stored m_g. Readouts: Case 1, Case 2 lost, Case 2 emerged (the cases CMR was read on; Case 3 has
no shared population). Exclusions: the same fits as CMR (the Figure 2 flags; a flag belongs to the fit).
Writes MASSF1_per_fit.tsv (every fit: TP_m, FP_m, FN_m, M_eff, M*, Mass-F1, the stored CMR for reference),
PRIMARY_massf1.tsv (PRIMARY_per_fit layout) and SUMMARY_massf1_by_level.tsv (SUMMARY_by_level layout).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

KIND_FILES = {"cot_uot": {"ConfidenceOT-UOT": "group_mass_m4e_block.tsv"},
              "cot_bot": {"ConfidenceOT-BOT": "group_mass_m4e_block.tsv"},
              "classical": {"Exact BOT": "group_mass_emd.tsv", "Entropic BOT": "group_mass_sinkhorn.tsv",
                            "Entropic UOT": "group_mass_uot.tsv"},
              "moscot_bal": {"moscot balanced": "group_mass_common.tsv"},
              "moscot_temporal": {"moscot temporal": "group_mass_common.tsv"},
              "moscot_unbal": {"moscot unbalanced": "group_mass_common.tsv"},
              "cinemaot_tutorial": {"CINEMA-OT tutorial": "group_mass_common.tsv"},
              "cinemaot_default": {"CINEMA-OT default": "group_mass_common.tsv"},
              "wot": {"WOT": "group_mass_common.tsv"}}
READOUT = {"all_shared": "Case 1 Mass-F1", "population_lost": "Case 2 lost Mass-F1",
           "population_emerged": "Case 2 emerged Mass-F1"}
CMR_READOUT = {"all_shared": "Case 1 CMR", "population_lost": "Case 2 lost CMR", "population_emerged": "Case 2 emerged CMR"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--dest", type=Path, required=True)
    a = ap.parse_args()
    wl = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t")
    pr = pd.read_csv(a.out / "PRIMARY_per_fit.tsv", sep="\t")
    rows, worst_diag = [], 0.0
    for r in wl[wl.biological_case.isin(READOUT)].itertuples():
        d = a.out / "rows" / f"{r.level}__rep{int(r.replicate)}__{r.biological_case}" / r.kind
        ug = pd.read_csv(d / "unified_groups.tsv", sep="\t")
        uf = pd.read_csv(d / "unified_per_fit.tsv", sep="\t")
        for method, fname in KIND_FILES[r.kind].items():
            g = ug[ug.method == method]
            assert len(g) and (g.source_group == g.target_group).all(), (d, method)
            M = pd.read_csv(d / fname, sep="\t", index_col=0)
            diag = np.array([M.loc[x, x] if x in M.index and x in M.columns else 0.0 for x in g.source_group])
            worst_diag = max(worst_diag, float(np.max(np.abs(diag - g.correct_mass.to_numpy()))))
            m_eff = float(M.to_numpy().sum())
            mstar = float(np.minimum(g.A_g, g.B_g).sum())
            tp = float(np.minimum(np.minimum(g.correct_mass, g.A_g), g.B_g).sum())
            assert abs(tp - g.credited.sum()) < 1e-12 and abs(mstar - g.capacity.sum()) < 1e-12
            den = m_eff + mstar
            c = uf[(uf.method == method) & (uf.metric == "CMR")]
            rows.append({"kind": r.kind, "method": method, "level": r.level, "replicate": int(r.replicate),
                         "case": r.biological_case, "pair_id": r.pair_id, "mass_support":
                         "retained x retained block" if r.kind.startswith("cot") else "whole coupling",
                         "M_eff": m_eff, "M_star": mstar, "TP_m": tp, "FP_m": m_eff - tp, "FN_m": mstar - tp,
                         "mass_f1": 2 * tp / den if den > 0 else np.nan,
                         "cmr_stored": float(c.cmr.iloc[0]) if len(c) else np.nan,
                         "cmr_check": tp / mstar if mstar > 0 else np.nan})
    t = pd.DataFrame(rows)
    assert np.allclose(t.cmr_stored.fillna(-9), t.cmr_check.fillna(-9), atol=1e-12), "TP_m / M* differs from stored CMR"
    assert (t.FP_m > -1e-9).all() and (t.FN_m > -1e-12).all()
    # primary layout, with the exclusion of the same fit's CMR readout
    cm = pr[pr.readout.isin(CMR_READOUT.values())][["method", "level", "replicate", "case", "readout", "excluded", "flag",
                                                     "row_status"]]
    cm = cm.assign(case_key=cm.case)
    p = t.assign(readout=t.case.map(READOUT), cmr_readout=t.case.map(CMR_READOUT))
    p = p.merge(cm.rename(columns={"readout": "cmr_readout"}), on=["method", "level", "replicate", "case", "cmr_readout"],
                how="left", validate="one_to_one")
    assert p.excluded.notna().all()
    prim = p[["kind", "method", "level", "replicate", "case", "readout", "mass_f1", "flag", "row_status", "excluded"]].rename(
        columns={"mass_f1": "value"})
    prim["status"] = np.where(prim.value.notna(), "ok", "undefined")
    a.dest.mkdir(parents=True, exist_ok=False)
    t.to_csv(a.dest / "MASSF1_per_fit.tsv", sep="\t", index=False)
    prim.to_csv(a.dest / "PRIMARY_massf1.tsv", sep="\t", index=False)
    srows = []
    for (m, lv, ro), d in prim.groupby(["method", "level", "readout"], sort=False):
        ok = d[~d.excluded & d.value.notna()]
        srows.append({"method": m, "level": lv, "readout": ro, "mean": ok.value.mean() if len(ok) else np.nan,
                      "sd": ok.value.std() if len(ok) >= 2 else np.nan, "n": len(ok), "n_flagged_excluded": int(d.excluded.sum()),
                      "n_no_value": int(d.value.isna().sum()), "mean_all": d.value.mean(), "sd_all": d.value.std(),
                      "n_all": int(d.value.notna().sum()),
                      "values_by_replicate": "; ".join(f"{int(r_)}:{v:.4f}" for r_, v in zip(d.replicate, d.value))})
    pd.DataFrame(srows).to_csv(a.dest / "SUMMARY_massf1_by_level.tsv", sep="\t", index=False)
    print(f"{len(t)} fits; max |diag - stored m_g| {worst_diag:.2e}; excluded {int(prim.excluded.sum())}; "
          f"no value {int(prim.value.isna().sum())} -> {a.dest}")


if __name__ == "__main__":
    main()

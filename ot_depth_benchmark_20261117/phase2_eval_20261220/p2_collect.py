"""Collect Phase 2 rows (p2_run.py) and write the result tables.

    python p2_collect.py --out OUT

OUT/STATUS.tsv          one row per worklist row: DONE / FAILED / TIMEOUT / ERROR / missing, seconds, last error line
OUT/UNIFIED_per_fit.tsv every unified row (metric x side) of every method, with the row's flag
OUT/UNIFIED_groups.tsv  per-group CMR contributions (numerator / capacity per shared group)
OUT/RECORDS.tsv         per-row diagnostics (ConfidenceOT gate statistics and decision, solver marginal errors, native
                        convergence / substitution / timing)
OUT/CELLS_<kind>.tsv.gz per-cell table (ConfidenceOT: M4-E / M4-R gates; others: relative mass r and r < 0.5)
OUT/PRIMARY_per_fit.tsv the primary readouts only (Case 1 CMR; Case 2 lost source F1 + CMR; Case 2 emerged target F1 +
                        CMR; Case 3 source and target F1), one row per method x unit x readout, with flag and status
OUT/SUMMARY_by_level.tsv  mean and SD over eval1-3 per method x level x readout:
                        main = rows without a "not converged" / "marginals not met" flag (the Figure 2 rule), with the
                        number of flagged and missing fits beside it; all = every row with a value
OUT/ISSUES.tsv          every failed, timed-out, missing or flagged fit
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

EXCLUDE = ("not converged", "marginals not met")
READOUTS = {("all_shared", "CMR", "coupling"): "Case 1 CMR",
            ("population_lost", "F1", "source"): "Case 2 lost F1 (source)",
            ("population_lost", "CMR", "coupling"): "Case 2 lost CMR",
            ("population_emerged", "F1", "target"): "Case 2 emerged F1 (target)",
            ("population_emerged", "CMR", "coupling"): "Case 2 emerged CMR",
            ("populations_disjoint", "F1", "source"): "Case 3 F1 (source)",
            ("populations_disjoint", "F1", "target"): "Case 3 F1 (target)"}
METHODS = {"cot_uot": ["ConfidenceOT-UOT"], "cot_bot": ["ConfidenceOT-BOT"],
           "classical": ["Exact BOT", "Entropic BOT", "Entropic UOT"], "moscot_bal": ["moscot balanced"],
           "moscot_temporal": ["moscot temporal"], "moscot_unbal": ["moscot unbalanced"],
           "cinemaot_tutorial": ["CINEMA-OT tutorial"], "cinemaot_default": ["CINEMA-OT default"], "wot": ["WOT"]}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    w = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t")
    st, uni, grp, recs = [], [], [], []
    cells = {k: [] for k in METHODS}
    for r in w.itertuples():
        o = Path(r.out)
        s = next((f for f in ("DONE", "FAILED", "TIMEOUT", "ERROR") if (o / f).exists()), "missing")
        key = {"kind": r.kind, "level": r.level, "replicate": r.replicate, "case": r.biological_case, "pair_id": r.pair_id}
        row = key | {"status": s, "seconds": float((o / "seconds.txt").read_text()) if (o / "seconds.txt").exists() else np.nan}
        if s == "ERROR":
            row["error"] = (o / "ERROR").read_text().strip().splitlines()[-1][:300]
        if (o / "unified_per_fit.tsv").exists():
            u = pd.read_csv(o / "unified_per_fit.tsv", sep="\t")
            u["kind"] = r.kind; u["row_status"] = s
            uni.append(u)
        if (o / "unified_groups.tsv").exists():
            grp.append(pd.read_csv(o / "unified_groups.tsv", sep="\t").assign(**key))
        if (o / "record.json").exists():
            rec = json.loads((o / "record.json").read_text())
            flat = {}
            for k, v in rec.items():
                if isinstance(v, dict):
                    for k2, v2 in v.items():
                        flat[f"{k}.{k2}"] = json.dumps(v2) if isinstance(v2, (dict, list)) else v2
                elif not isinstance(v, list):
                    flat[k] = v
            recs.append(key | flat)
        f = o / ("cell_confidence.csv.gz" if r.kind.startswith("cot") else "cell_mass.tsv.gz")
        if f.exists():
            c = pd.read_csv(f, sep="," if r.kind.startswith("cot") else "\t")
            keep = [x for x in ("method", "side", "observation_id", "group", "should_reject", "mass", "rejected", "retained",
                                "decision_cost", "rejection_cost") if x in c]
            cells[r.kind].append(c[keep].assign(**key))
        st.append(row)
    S = pd.DataFrame(st); S.to_csv(a.out / "STATUS.tsv", sep="\t", index=False)
    U = pd.concat(uni, ignore_index=True); U["flag"] = U.flag.fillna("") if "flag" in U else ""
    U.to_csv(a.out / "UNIFIED_per_fit.tsv", sep="\t", index=False)
    pd.concat(grp, ignore_index=True).to_csv(a.out / "UNIFIED_groups.tsv", sep="\t", index=False)
    pd.DataFrame(recs).to_csv(a.out / "RECORDS.tsv", sep="\t", index=False)
    for k, v in cells.items():
        if v:
            pd.concat(v, ignore_index=True).to_csv(a.out / f"CELLS_{k}.tsv.gz", sep="\t", index=False)
    # primary readouts, one row per method x unit x readout (missing fits added explicitly)
    U["readout"] = [READOUTS.get((c, m, s)) for c, m, s in zip(U.case, U.metric, U.side)]
    P = U[U.readout.notna() & ~U.method.astype(str).str.contains("diagnostic")]
    P = P[["kind", "method", "level", "replicate", "case", "readout", "value", "status", "flag", "row_status"]].copy()
    full = []
    for r in S.itertuples():
        for meth in METHODS[r.kind]:
            for (c, m, s), ro in READOUTS.items():
                if c == r.case:
                    full.append({"kind": r.kind, "method": meth, "level": r.level, "replicate": r.replicate, "case": c, "readout": ro})
    P = pd.DataFrame(full).merge(P, on=["kind", "method", "level", "replicate", "case", "readout"], how="left")
    rs = P[["kind", "level", "replicate", "case"]].merge(S[["kind", "level", "replicate", "case", "status"]],
                                                         on=["kind", "level", "replicate", "case"], how="left").status
    P["row_status"] = P.row_status.fillna(pd.Series(rs.to_numpy(), index=P.index))
    P["flag"] = P.flag.fillna("")
    P["excluded"] = P.flag.str.contains("|".join(EXCLUDE))
    P.to_csv(a.out / "PRIMARY_per_fit.tsv", sep="\t", index=False)
    rows = []
    for (meth, lv, ro), d in P.groupby(["method", "level", "readout"], sort=False):
        ok = d[~d.excluded & d.value.notna()]
        al = d[d.value.notna()]
        rows.append({"method": meth, "level": lv, "readout": ro, "mean": ok.value.mean(), "sd": ok.value.std(), "n": len(ok),
                     "n_flagged_excluded": int((d.excluded & d.value.notna()).sum()), "n_no_value": int(d.value.isna().sum()),
                     "mean_all": al.value.mean(), "sd_all": al.value.std(), "n_all": len(al),
                     "values_by_replicate": "; ".join(f"{int(x.replicate)}:{x.value:.4f}{'*' if x.excluded else ''}"
                                                      for x in d.sort_values("replicate").itertuples() if pd.notna(x.value))})
    pd.DataFrame(rows).to_csv(a.out / "SUMMARY_by_level.tsv", sep="\t", index=False)
    iss = pd.concat([S[S.status != "DONE"].assign(issue=lambda d: d.status),
                     P[(P.flag != "") | P.value.isna()].assign(issue=lambda d: np.where(d.value.isna(), "no value", d.flag))],
                    ignore_index=True)
    iss.to_csv(a.out / "ISSUES.tsv", sep="\t", index=False)
    print(S.groupby(["kind", "status"]).size().unstack(fill_value=0).to_string())
    print("flagged primary values:", int((P.flag != "").sum()), " excluded:", int(P.excluded.sum()), " no value:", int(P.value.isna().sum()))


if __name__ == "__main__":
    main()

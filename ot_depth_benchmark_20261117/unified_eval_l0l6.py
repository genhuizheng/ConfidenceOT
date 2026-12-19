"""Splatter N = 5,000, L0-L6: every Figure 2 method re-scored with unified_metrics.py from stored outputs (no refit).

    python unified_eval_l0l6.py [--res DIR] [--out DIR]

Inputs (RES = results/ot_depth_benchmark_20261117):
  ConfidenceOT-UOT / -BOT (S1, C1)  cot_group_mass_20261217/rows/*/gates.tsv.gz (native per-cell gate, truth) and
                                     group_mass.tsv (support = block: retained x retained)
  UOT (entropic), moscot unbalanced  cell_mass_cutoff_20261217/rows/*/cell_mass.tsv.gz (r = n row sum / m column sum)
                                     + group mass from TRANSITIONS_n5000.tsv (uot, C1) / splatter_ext transitions.tsv
  Exact BOT, BOT (entropic)          no per-cell masses stored; stored marginal_error = max_i |r_i - 1| bounds every r:
                                     if it is < 0.5 no cell has r < 0.5, so the decision is measured, not assumed
  Partial OT, moscot balanced / temporal, CINEMA-OT tutorial / default, WOT
                                     F1: r < 0.5 from the per-cell-mass refit (job 1249715, cell_mass_natives_20261218;
                                     'not measured' until it is scored); CMR from stored group mass (WOT map / n, the
                                     existing common-scale conversion); the refit's group mass is checked against it
  ConfidenceOT F1 is the effective F1 (unified_metrics, gated=True); the native-gate F1 is a diagnostic column.
Exclusion: fits flagged 'marginals not met' / 'not converged' in COMPARE_ALL_long.tsv (existing rule) -> value NaN.
Writes OUT/UNIFIED_per_fit.tsv (TP/FP/FN, CMR numerator/denominator, every side), OUT/UNIFIED_groups.tsv (per-group
capacity, correct mass, credited mass), OUT/UNIFIED_summary.tsv (primary readouts, mean / s.d. over replicates),
OUT/UNIFIED_checks.tsv (consistency with the existing implementations).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import unified_metrics as um  # noqa: E402

LV12 = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance",
        "L6_cells0p75_source", "L6_cells0p5_source", "L6_cells0p25_source",
        "L6_cells0p75_target", "L6_cells0p5_target", "L6_cells0p25_target"]
KEY = ["level", "case", "replicate"]
GATED = {"confidenceot": "ConfidenceOT-UOT", "confidenceot_bot": "ConfidenceOT-BOT"}
CUTK = {"internal_uot": "UOT (entropic)", "moscot_unbal": "moscot unbalanced"}
BOUND = {"emd": "Exact BOT", "sinkhorn": "BOT (entropic)"}
NOCELL_INT = {"partial": "Partial OT"}
NOCELL_EXT = {"moscot_bal": "moscot balanced", "moscot_temporal": "moscot temporal",
              "cinemaot_tutorial": "CINEMA-OT tutorial", "cinemaot_default": "CINEMA-OT default", "wot": "WOT"}
EXTCASE = {"Case1_all_shared": "all_shared", "Case2_source_unmatched": "population_lost",
           "Case2_target_unmatched": "population_emerged", "Case3_none_shared": "populations_disjoint"}


def pivot(d: pd.DataFrame) -> pd.DataFrame:
    return d.pivot_table(index="source_group", columns="target_group", values="mass", aggfunc="sum", fill_value=0.0)


def split(cells: pd.DataFrame, rej_col: str):
    s = cells[cells.side == "source"].assign(rejected=lambda x: x[rej_col].astype(bool))
    t = cells[cells.side == "target"].assign(rejected=lambda x: x[rej_col].astype(bool))
    return s, t


def effective_f1(s, t) -> dict:
    """The old 'effective readout' (this side counted all rejected when the other side retains nothing), for the check."""
    out = {}
    for side, d, o in (("source", s, t), ("target", t, s)):
        rej = np.ones(len(d), bool) if (~o.rejected).sum() == 0 else d.rejected.to_numpy(bool)
        out[side] = um.rejection_counts(rej, d.should_reject.to_numpy(bool))["f1"]
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", type=Path, default=HERE.parent / "results/ot_depth_benchmark_20261117")
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    R = a.res; N = R / "n5000_l0l6_20261217"
    out = a.out or R / "unified_metrics_20261218"
    out.mkdir(parents=True, exist_ok=True)
    rows, groups, checks = [], [], []

    tr = pd.read_csv(N / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False)
    tr = tr[(tr.stage == "s1") & (tr.cost == "C1") & tr.level.isin(LV12)]
    met = pd.read_csv(N / "METRICS_n5000.tsv", sep="\t", low_memory=False)
    met = met[(met.stage == "s1") & (met.cost == "C1") & met.level.isin(LV12)]
    ca = pd.read_csv(N / "tables" / "COMPARE_ALL_long.tsv", sep="\t"); ca["flag"] = ca.flag.fillna("")
    bad = ca[ca.flag.str.contains("marginals not met") | ca.flag.str.contains("not converged")]
    exclude = {(r.level, r.case, r.replicate, r.method): r.flag for r in bad.itertuples()}
    truth = {}  # unit -> (source cells, target cells) with group / should_reject, from the ConfidenceOT refit tables

    def add(rr, gg, method):
        for r in rr:
            k = (r["level"], r["case"], r["replicate"], method)
            if k in exclude and r.get("status") != "N/A (case)":
                r["status"], r["value"], r["flag"] = "excluded", np.nan, exclude[k]
        rows.extend(rr)
        if len(gg):
            groups.append(gg)

    # ---- ConfidenceOT-UOT / -BOT: native gate, retained x retained block
    wl = pd.read_csv(R / "cot_group_mass_20261217" / "WORKLIST.tsv", sep="\t")
    wl = wl[wl.level.isin(LV12)]
    for w in wl.itertuples():
        d = R / "cot_group_mass_20261217" / "rows" / w.row_id
        key0 = {"level": w.level, "case": um.case_key(w.case), "replicate": int(w.replicate)}
        if not (d / "SUCCESS").exists():
            for mth in GATED.values():
                rows.append(key0 | {"method": mth, "metric": "F1", "status": "missing"}); continue
            continue
        cells = pd.read_csv(d / "gates.tsv.gz", sep="\t")
        truth[(w.level, um.case_key(w.case), int(w.replicate))] = cells[["side", "group", "should_reject"]]
        gm = pd.read_csv(d / "group_mass.tsv", sep="\t")
        ck = json.loads((d / "check.json").read_text())
        for solver, mth in GATED.items():
            s, t = split(cells, f"rejected_{solver}")
            M = pivot(gm[(gm.solver == solver) & (gm.support == "block")])
            key = key0 | {"method": mth, "decision": "effective gate (pi_eff = 0 -> both sides rejected)",
                          "mass_support": "retained x retained block"}
            rr, gg = um.evaluate(key0["case"], s, t, M, key, gated=True)
            eff = effective_f1(s, t)
            for r in rr:
                if r["metric"] == "F1":
                    checks.append(key0 | {"method": mth, "check": "effective F1 vs old effective-readout code (same gates)",
                                          "side": r["side"], "native": r["f1"], "old": eff[r["side"]],
                                          "differs": bool(not np.isclose(r["f1"], eff[r["side"]], equal_nan=True))})
                    checks.append(key0 | {"method": mth, "check": "effective F1 vs native-gate F1 (diagnostic)",
                                          "side": r["side"], "native": r["f1_native"], "old": r["f1"],
                                          "differs": bool(not np.isclose(r["f1"], r["f1_native"], equal_nan=True))})
            stored = ck["solvers"][solver]["metrics"]
            for side in ("source", "target"):
                dd = s if side == "source" else t
                for cls, msk in (("shared", ~dd.should_reject), ("unmatched", dd.should_reject)):
                    v = stored[f"rejected_fraction_{cls}_{side}"]["stored"]
                    if v is not None and msk.any():
                        checks.append(key0 | {"method": mth, "check": f"per-cell gate vs METRICS rejected_fraction_{cls}",
                                              "side": side, "native": float(dd.rejected[msk].mean()), "old": float(v),
                                              "differs": bool(abs(float(dd.rejected[msk].mean()) - float(v)) > 1e-9)})
            checks.append(key0 | {"method": mth, "check": "refit vs stored S1 (asserted / transported mass)", "side": "",
                                  "native": np.nan, "old": np.nan,
                                  "max_abs_diff": ck["solvers"][solver]["max_abs_diff"],
                                  "differs": bool(ck["solvers"][solver]["max_abs_diff"] > 1e-5)})
            add(rr, gg, mth)

    # ---- UOT (entropic), moscot unbalanced: r < 0.5
    cut = pd.read_csv(R / "cell_mass_cutoff_20261217" / "WORKLIST.tsv", sep="\t")
    cut = cut[cut.level.isin(LV12)]
    for w in cut.itertuples():
        d = R / "cell_mass_cutoff_20261217" / "rows" / w.row_id
        mth = CUTK[w.kind]
        key0 = {"level": w.level, "case": um.case_key(w.case), "replicate": int(w.replicate)}
        if not (d / "SUCCESS").exists():
            rows.append(key0 | {"method": mth, "metric": "F1", "status": "missing"}); continue
        cells = pd.read_csv(d / "cell_mass.tsv.gz", sep="\t")
        cells["rej_r"] = cells["mass"] < um.CUTOFF
        mism = int((cells.rej_r != cells.rejected.astype(bool)).sum())
        checks.append(key0 | {"method": mth, "check": "r < 0.5 vs stored u > 0.5 label", "side": "both",
                              "native": mism, "old": 0, "differs": mism > 0})
        s, t = split(cells, "rej_r")
        if mth == "UOT (entropic)":
            g = tr[(tr.solver == "uot") & (tr.level == w.level) & (tr.case == key0["case"]) & (tr.replicate == w.replicate)]
            M, src = (pivot(g) if len(g) else None), "TRANSITIONS_n5000.tsv (uot, C1)"
        else:
            f = N / "splatter_ext" / "rows" / f"{w.level}__rep{w.replicate}__{w.pair_id}__moscot_unbal" / "transitions.tsv"
            M, src = (pivot(pd.read_csv(f, sep="\t")) if f.exists() else None), "splatter_ext transitions.tsv"
        key = key0 | {"method": mth, "decision": "r < 0.5", "mass_support": f"whole coupling ({src})"}
        rr, gg = um.evaluate(key0["case"], s, t, M, key)
        eff = effective_f1(s, t)
        for r in rr:
            if r["metric"] == "F1":
                checks.append(key0 | {"method": mth, "check": "r < 0.5 F1 vs old score_cutoff effective columns", "side": r["side"],
                                      "native": r["f1"], "old": eff[r["side"]],
                                      "differs": bool(not np.isclose(r["f1"], eff[r["side"]], equal_nan=True))})
        add(rr, gg, mth)

    # ---- per-cell masses refitted for the methods that never stored them (job 1249715, cell_mass_natives_20261218)
    NAT = R / "cell_mass_natives_20261218"
    nat = {}
    if (NAT / "WORKLIST.tsv").exists():
        for w in pd.read_csv(NAT / "WORKLIST.tsv", sep="\t").itertuples():
            nat[(w.kind, w.level, um.case_key(w.case), int(w.replicate))] = NAT / "rows" / w.row_id

    def refit_cells(kind, k, M, mth):
        d = nat.get((kind, *k))
        if d is None or not (d / "SUCCESS").exists() or not (d / "cell_mass.tsv.gz").exists():
            return None, None
        c = pd.read_csv(d / "cell_mass.tsv.gz", sep="\t")
        c["rejected"] = c["mass"] < um.CUTOFF
        ck = json.loads((d / "check.json").read_text())
        rt = pd.read_csv(d / "transitions.tsv", sep="\t")
        Mr = pivot(rt)
        dm = float((Mr.reindex_like(M).fillna(0) - M).abs().values.max()) if M is not None else np.nan
        checks.append(dict(zip(KEY, k)) | {"method": mth, "check": "native refit vs stored fit (metrics; group mass)",
                                          "side": "", "native": dm, "old": np.nan, "max_abs_diff": ck["max_abs_diff"],
                                          "differs": bool((ck["max_abs_diff"] or 0) > 1e-5 or (np.isfinite(dm) and dm > 1e-5))})
        return c[c.side == "source"], c[c.side == "target"]

    # ---- Exact BOT, BOT: decision from the stored marginal bound; Partial OT: refit per-cell masses
    for solver, mth in {**BOUND, **NOCELL_INT}.items():
        mm = met[met.solver == solver].set_index(KEY)
        for k, (s0, t0) in [(k, (v[v.side == "source"], v[v.side == "target"])) for k, v in truth.items()]:
            key0 = dict(zip(KEY, k))
            g = tr[(tr.solver == solver) & (tr.level == k[0]) & (tr.case == k[1]) & (tr.replicate == k[2])]
            M = pivot(g) if len(g) else None
            if solver in BOUND:
                merr = float(mm.loc[k, "marginal_error"]) if k in mm.index else np.nan
                if np.isfinite(merr) and merr < um.CUTOFF:
                    s, t = s0.assign(rejected=False), t0.assign(rejected=False)
                    dec = f"r < 0.5 (none: stored max|r-1| = {merr:.1e})"
                else:
                    s, t, dec = None, None, "not measured"
            else:
                s, t = refit_cells("internal_partial", k, M, mth)
                dec = "r < 0.5 (per-cell masses refit, job 1249715)" if s is not None else "not measured (refit pending)"
            key = key0 | {"method": mth, "decision": dec, "mass_support": "whole coupling (TRANSITIONS_n5000.tsv)"}
            if s is None:
                rr, gg = um.evaluate(k[1], s0.assign(rejected=False), t0.assign(rejected=False), M, key)
                for r in rr:
                    if r["metric"] == "F1":
                        for c in ("value", "f1", "tp", "fp", "fn", "tn", "rejected", "precision", "recall", "frr", "f1_native", "tp_native", "fp_native", "fn_native", "rejected_native"):
                            r[c] = np.nan
                        if r["status"] != "N/A (case)":
                            r["status"] = "not measured"
            else:
                rr, gg = um.evaluate(k[1], s, t, M, key)
            add(rr, gg, mth)

    # ---- native methods without per-cell masses: CMR only
    e = pd.read_csv(N / "METRICS_ext.tsv", sep="\t", low_memory=False)
    for meth, mth in NOCELL_EXT.items():
        for unit in e[(e.method == meth) & e.level.isin(LV12)].unit.unique():
            f = N / "splatter_ext" / "rows" / f"{unit}__{meth}" / "transitions.tsv"
            if not f.exists():
                continue
            g = pd.read_csv(f, sep="\t")
            k = (g.level.iloc[0], EXTCASE[g.case.iloc[0]], int(g.replicate.iloc[0]))
            if k not in truth:
                continue
            s0, t0 = truth[k][truth[k].side == "source"], truth[k][truth[k].side == "target"]
            M = pivot(g)
            if meth == "wot":
                M = M / len(s0)
            s, t = refit_cells(meth, k, M, mth)
            dec = "r < 0.5 (per-cell masses refit, job 1249715)" if s is not None else "not measured (refit pending)"
            key = dict(zip(KEY, k)) | {"method": mth, "decision": dec,
                                       "mass_support": "whole coupling" + (" / n (growth-scaled map)" if meth == "wot" else "")}
            if s is not None:
                rr, gg = um.evaluate(k[1], s, t, M, key); add(rr, gg, mth); continue
            rr, gg = um.evaluate(k[1], s0.assign(rejected=False), t0.assign(rejected=False), M, key)
            for r in rr:
                if r["metric"] == "F1":
                    for c in ("value", "f1", "tp", "fp", "fn", "tn", "rejected", "precision", "recall", "frr", "f1_native", "tp_native", "fp_native", "fn_native", "rejected_native"):
                        r[c] = np.nan
                    if r["status"] != "N/A (case)":
                        r["status"] = "not measured"
            add(rr, gg, mth)

    per = pd.DataFrame(rows)
    # the earlier implementation on the stored S1 fits (f1_by_scenario_n5000.py, effective readout)
    old = pd.read_csv(N / "tables" / "F1_BY_SCENARIO_per_fit.tsv", sep="\t")
    old = old[(old.cost == "C1") & old.method.isin(list(GATED.values()))]
    for r in per[(per.metric == "F1") & per.method.isin(list(GATED.values())) & per.primary.fillna(False).astype(bool)].itertuples():
        o = old[(old.level == r.level) & (old.case == r.case) & (old.replicate == r.replicate) & (old.method == r.method)]
        if len(o) == 1:
            v = float(o.iloc[0][f"f1_{r.side}"])
            checks.append({"level": r.level, "case": r.case, "replicate": r.replicate, "method": r.method,
                           "check": "effective F1 (refit gates) vs stored F1_BY_SCENARIO_per_fit (S1 gates)", "side": r.side,
                           "native": r.value, "old": v, "differs": bool(not np.isclose(r.value, v, atol=1e-4, equal_nan=True))})
    per.to_csv(out / "UNIFIED_per_fit.tsv", sep="\t", index=False)
    pd.concat(groups, ignore_index=True).to_csv(out / "UNIFIED_groups.tsv", sep="\t", index=False)
    pd.DataFrame(checks).to_csv(out / "UNIFIED_checks.tsv", sep="\t", index=False)
    p = per[per.primary.fillna(False).astype(bool)]
    summ = (p.groupby(["metric", "side", "level", "case", "method"], sort=False)
             .agg(mean=("value", "mean"), sd=("value", "std"), n_values=("value", "count"), n_fits=("value", "size"),
                  statuses=("status", lambda x: ";".join(sorted(set(map(str, x)))))).reset_index())
    summ.to_csv(out / "UNIFIED_summary.tsv", sep="\t", index=False)
    print("per-fit rows", len(per), "| summary rows", len(summ), "| out", out)


if __name__ == "__main__":
    main()

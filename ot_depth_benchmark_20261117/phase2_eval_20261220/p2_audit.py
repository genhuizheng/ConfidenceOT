"""Phase 2 closing audit (user 2026-12-21). Read-only on the collected outputs; writes AUDIT_*.tsv next to them.

    python p2_audit.py --out results/ot_depth_benchmark_20261117/phase2_eval_20261220/out_v1

Counts and recorded solver status only: no metric is computed here, nothing is re-scored, nothing is filtered.
  AUDIT_counts_by_method.tsv   per method: row kind, fits expected / present / DONE, unified rows, primary values,
                               values kept / excluded / without value
  AUDIT_readouts.tsv           per method x level x case x readout: fits, kept (valid replicates), excluded, flags,
                               filtered and unfiltered mean (from PRIMARY_per_fit, the same values SUMMARY_by_level uses)
  AUDIT_convergence.tsv        per method x level x case: the numerical status each method records, per fit
                               (ConfidenceOT M4-E inner / outer convergence from pair_metrics.csv; Exact / Entropic BOT
                               marginal error; moscot converged; CINEMA-OT fallback solver and its iteration cap; finite
                               plan for every native), plus what each method does not record
  AUDIT_scope.tsv              per row kind: which representation fields are present in RECORDS (selected config,
                               W_full embedding hashes, MNN gate) and which pipeline produced the fit
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

KIND_METHODS = {
    "cot_uot": ["ConfidenceOT-UOT"], "cot_bot": ["ConfidenceOT-BOT"],
    "classical": ["Exact BOT", "Entropic BOT", "Entropic UOT"],
    "moscot_bal": ["moscot balanced"], "moscot_temporal": ["moscot temporal"], "moscot_unbal": ["moscot unbalanced"],
    "cinemaot_tutorial": ["CINEMA-OT tutorial"], "cinemaot_default": ["CINEMA-OT default"], "wot": ["WOT"],
}
METHOD_KIND = {m: k for k, ms in KIND_METHODS.items() for m in ms}
CLASSICAL_SOLVER = {"Exact BOT": "emd", "Entropic BOT": "sinkhorn", "Entropic UOT": "uot"}


def row_dir(out: Path, level, rep, case, kind) -> Path:
    return out / "rows" / f"{level}__rep{int(rep)}__{case}" / kind


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    o = a.out
    wl = pd.read_csv(o / "WORKLIST.tsv", sep="\t")
    st = pd.read_csv(o / "STATUS.tsv", sep="\t")
    pr = pd.read_csv(o / "PRIMARY_per_fit.tsv", sep="\t")
    uf = pd.read_csv(o / "UNIFIED_per_fit.tsv", sep="\t", low_memory=False)
    rec = pd.read_csv(o / "RECORDS.tsv", sep="\t", low_memory=False)
    units = wl[["level", "replicate", "biological_case"]].drop_duplicates().rename(columns={"biological_case": "case"})

    # ---- counts per method
    rows = []
    for m, k in METHOD_KIND.items():
        w = wl[wl.kind == k]; s = st[st.kind == k]; q = pr[pr.method == m]
        rows.append({"method": m, "row_kind": k, "methods_from_this_row_kind": len(KIND_METHODS[k]),
                     "fits_expected": len(w), "fits_present": len(s), "fits_done": int((s.status == "DONE").sum()),
                     "fits_failed_or_timeout": int((s.status != "DONE").sum()),
                     "unified_rows": int((uf.method == m).sum()), "primary_values": len(q),
                     "primary_kept": int((~q.excluded & q.value.notna()).sum()),
                     "primary_excluded": int(q.excluded.sum()), "primary_no_value": int(q.value.isna().sum()),
                     "fits_with_any_excluded_value": int(q[q.excluded][["level", "replicate", "case"]].drop_duplicates().shape[0])})
    pd.DataFrame(rows).to_csv(o / "AUDIT_counts_by_method.tsv", sep="\t", index=False)

    # ---- readouts: valid replicate count, excluded, filtered and unfiltered means
    g = pr.groupby(["method", "level", "case", "readout"], sort=False)
    ro = g.apply(lambda d: pd.Series({
        "fits": len(d), "valid_replicates": int((~d.excluded & d.value.notna()).sum()),
        "excluded": int(d.excluded.sum()), "no_value": int(d.value.isna().sum()),
        "excluded_replicates": ";".join(str(int(r)) for r in d.loc[d.excluded, "replicate"]),
        "flags": " | ".join(sorted(set(d.flag.dropna().astype(str)))),
        "mean_filtered": d.loc[~d.excluded, "value"].mean(), "sd_filtered": d.loc[~d.excluded, "value"].std(),
        "mean_unfiltered": d.value.mean(), "sd_unfiltered": d.value.std(),
        "values_by_replicate": "; ".join(f"{int(r)}:{v:.4f}{'(excl)' if e else ''}" for r, v, e in zip(d.replicate, d.value, d.excluded))}),
        include_groups=False).reset_index()
    ro.to_csv(o / "AUDIT_readouts.tsv", sep="\t", index=False)

    # ---- convergence per fit, then per method x level x case
    fit = []
    for r in wl.itertuples():
        d = row_dir(o, r.level, r.replicate, r.biological_case, r.kind)
        rc = json.loads((d / "record.json").read_text()) if (d / "record.json").exists() else {}
        for m in KIND_METHODS[r.kind]:
            e = {"method": m, "level": r.level, "replicate": r.replicate, "case": r.biological_case, "row_status":
                 (d / "DONE").exists() and "DONE" or "not DONE"}
            if r.kind.startswith("cot"):
                pm = pd.read_csv(d / "pair_metrics.csv")
                x = pm[pm.method == "M4-E"].iloc[0]
                e.update(inner_converged=bool(x.inner_converged), outer_converged=bool(x.outer_converged),
                         outer_iterations=int(x.outer_iterations), total_inner_iterations=int(x.total_inner_iterations))
            elif r.kind == "classical":
                sv = rc.get("solvers", {}).get(CLASSICAL_SOLVER[m], {})
                e.update(marginal_error=sv.get("marginal_error"), solver_error=sv.get("error"))
            else:
                nv = rc.get("native", {})
                e.update(finite=nv.get("finite"), converged=nv.get("converged"),
                         fallback_solver=nv.get("solver_substitution"), fallback_cap_reached=nv.get("substitution_cap_reached"))
            fit.append(e)
    fit = pd.DataFrame(fit)
    fit.to_csv(o / "AUDIT_convergence_per_fit.tsv", sep="\t", index=False)

    def summ(d):
        m = d.name[0]; out = {"fits": len(d), "done": int((d.row_status == "DONE").sum())}
        if m.startswith("ConfidenceOT"):
            out.update(status_recorded="M4-E inner / outer convergence (pair_metrics.csv)",
                       inner_converged=int(d.inner_converged.sum()), outer_converged=int(d.outer_converged.sum()),
                       max_outer_iterations=int(d.outer_iterations.max()))
        elif m in ("Exact BOT", "Entropic BOT"):
            out.update(status_recorded="marginal error of the plan (no solver convergence flag returned)",
                       max_marginal_error=float(pd.to_numeric(d.marginal_error).max()),
                       solver_errors=int(d.solver_error.notna().sum()))
        elif m == "Entropic UOT":
            out.update(status_recorded="none (POT unbalanced Sinkhorn returns no convergence flag; no marginal constraint)",
                       solver_errors=int(d.solver_error.notna().sum()))
        elif m.startswith("moscot"):
            out.update(status_recorded="moscot converged flag", converged=int((d.converged == True).sum()),
                       finite=int((d.finite == True).sum()))
        elif m.startswith("CINEMA"):
            out.update(status_recorded="fallback solver used / its iteration cap reached (no package convergence flag)",
                       fallback_used=int((d.fallback_solver == True).sum()),
                       fallback_cap_reached=int((d.fallback_cap_reached == True).sum()), finite=int((d.finite == True).sum()))
        else:
            out.update(status_recorded="finite plan only (WOT returns no convergence flag)", finite=int((d.finite == True).sum()))
        return pd.Series(out)
    conv = fit.groupby(["method", "level", "case"], sort=False).apply(summ, include_groups=False).reset_index()
    conv.to_csv(o / "AUDIT_convergence.tsv", sep="\t", index=False)

    # ---- scope of the selected preprocessing / W_full / MNN gate
    sc = []
    for k, d in rec.groupby("kind"):
        has = lambda c: int(d[c].notna().sum()) if c in d else 0
        sc.append({"row_kind": k, "fits": len(d), "config_id": ";".join(sorted(set(d.config_id.dropna().astype(str)))) if "config_id" in d else "",
                   "fits_with_W_full_embedding_hash": has("E_X_sha"), "fits_with_min_gate_fields": has("open"),
                   "fits_with_MNN_anchors": has("anchors"), "fits_with_C2_cost": int((d.get("cost") == "C2").sum()) if "cost" in d else 0,
                   "native_python": ";".join(sorted(set(d["native.python"].dropna().astype(str)))) if "native.python" in d else "",
                   "backbone": ";".join(sorted(set(d["run.backbone"].dropna().astype(str)))) if "run.backbone" in d else ""})
    pd.DataFrame(sc).to_csv(o / "AUDIT_scope.tsv", sep="\t", index=False)
    print("wrote AUDIT_counts_by_method / AUDIT_readouts / AUDIT_convergence(_per_fit) / AUDIT_scope")


if __name__ == "__main__":
    main()

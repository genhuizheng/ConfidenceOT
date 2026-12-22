"""Unified effective-coupling evaluation of Phase 2 (user 2026-12-21). Nothing in ConfidenceOT, the preprocessing, the
data, the seeds or the hyperparameters changes; no renormalisation, no Post-OT.

Effective coupling, every method k:   pi_eff = diag(delta) pi diag(eta)
  ConfidenceOT (M4-E; M4-R diagnostic)   delta, eta = the native binary gates; the stored retained x retained block
                                         (group_mass_m4e_block.tsv; M4-R: its stored unified numbers). If either side
                                         retains nothing the block is empty (effective rule of unified_metrics).
  every other method                     delta_i = [r_i >= 0.5], eta_j = [r_j >= 0.5], r on the common scale
                                         (the rule its Rejection F1 already uses). When no cell has r < 0.5,
                                         pi_eff = pi and the stored whole-plan group mass is exact; otherwise the plan
                                         (never stored) is refitted with the Phase 2 inputs (stage run).

    python p2_eff.py scope --old OUT_v1 --out OUT_EFF [--cases ...] refit worklist (rows with >= 1 cell r < 0.5)
    python p2_eff.py run   --out OUT_EFF [--procs 24]             refits (TACC; resumable)
    python p2_eff.py eval  --old OUT_v1 [--refit OUT_EFF] --dest DIR [--cot-full]

Metrics per fit (S = ground-truth shared groups; A_g, B_g = group masses with a_i = 1/n, b_j = 1/m; m_g = pi_eff mass
from group g to group g; truth used for scoring only):
  Matching accuracy    sum_ij pi_eff_ij 1(g_i = g_j) / sum_ij pi_eff_ij   (no capacity clipping); N/A when the effective
                       mass is 0, never 0 or 1
  FRR (Case 1)         false rejections / should-retain cells, per side and pooled over both sides
  Rejection F1, precision, recall   the stored Phase 2 values (unchanged)
  Mass-F1 = 2 TP_m / (M_eff + M*), Mass precision = TP_m / M_eff, Mass recall = TP_m / M*,
                       TP_m = sum_S min(m_g, A_g, B_g), M* = sum_S min(A_g, B_g), M_eff = sum pi_eff
  Effective transported mass M_eff, retained cell fraction per side
  The same mass metrics on the original unmasked coupling (non-ConfidenceOT: stored whole-plan group mass;
  ConfidenceOT: the stored full M4-E coupling, --cot-full, TACC only)
  Convergence / marginal flags as stored (kept, never used to drop a replicate)
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH)); sys.path.insert(0, str(HERE))

CUTOFF = 0.5
NATIVE = ("moscot_bal", "moscot_temporal", "moscot_unbal", "cinemaot_tutorial", "cinemaot_default", "wot")
CLASSICAL = {"Exact BOT": "emd", "Entropic BOT": "sinkhorn", "Entropic UOT": "uot"}
COT_NAME = {"cot_uot": "ConfidenceOT-UOT", "cot_bot": "ConfidenceOT-BOT"}


def unit_dir(old: Path, level, rep, case) -> Path:
    return old / "rows" / f"{level}__rep{rep}__{case}"


def read_group(f: Path) -> pd.DataFrame:
    M = pd.read_csv(f, sep="\t", index_col=0)
    M.index = M.index.astype(str); M.columns = M.columns.astype(str)
    return M


# ------------------------------------------------------------------------------------------------------------- scope
def scope(old: Path, out: Path, cases=None) -> None:
    """cases: restrict the refit to these biological cases (minimum scope = Case 1 + Case 2)."""
    w = pd.read_csv(old / "WORKLIST.tsv", sep="\t")
    if cases:
        w = w[w.biological_case.isin(cases)]
    rows = []
    for _, r in w.iterrows():
        d = Path(r["out"]) if Path(r["out"]).exists() else unit_dir(old, r.level, r.replicate, r.biological_case) / r.kind
        if r.kind.startswith("cot"):
            continue
        cm = pd.read_csv(d / "cell_mass.tsv.gz", sep="\t")
        if r.kind == "classical":
            cm = cm[cm.method == "Entropic UOT"]           # Exact / Entropic BOT: balanced, r = 1 for every cell
        nrej = int((cm.mass.to_numpy(float) < CUTOFF).sum())
        if nrej == 0:
            continue
        x = r.to_dict()
        x |= {"stored": str(d), "out": str(out / "rows" / f"{r.level}__rep{r.replicate}__{r.biological_case}" / r.kind),
              "cells_r_below_cutoff": nrej, "solvers": "uot" if r.kind == "classical" else ""}
        rows.append(x)
    out.mkdir(parents=True, exist_ok=False)
    s = pd.DataFrame(rows)
    s.to_csv(out / "REFIT_WORKLIST.tsv", sep="\t", index=False)
    print(s.groupby(["kind", "biological_case"]).size().unstack(fill_value=0).to_string())
    print(len(s), "refit rows")


# --------------------------------------------------------------------------------------------------------------- run
def run_classical_uot(row: dict) -> None:
    import anndata as ad
    import otdb_common as oc
    from p2_run import truth_frames
    from p2_native_eff import compare, compare_group
    out = Path(row["out"]); t0 = time.perf_counter()
    S, T = ad.read_h5ad(row["source"]), ad.read_h5ad(row["target"])
    src, tgt = truth_frames(S, T, row["truth"])
    i = int(row["index"])
    X, Y, _, cos = oc.coordinates(S, T, 20260925 + i, "C2")          # exactly p2_run.run_classical
    C, Xc, Yc, scale, rng = oc.cost_matrix(X, Y, cos, i)
    res = oc.solve_all(C, solvers=("uot",))["uot"]
    if "error" in res or not np.isfinite(res["coupling"]).all():
        (out / "FAILED").write_text(json.dumps({"error": res.get("error", "non-finite coupling")})); return
    P = np.asarray(res["coupling"], np.float64)
    n, m = P.shape
    gs, gt = src.group.to_numpy(), tgt.group.to_numpy()
    cells = pd.concat([src.assign(side="source", mass=P.sum(1) * n), tgt.assign(side="target", mass=P.sum(0) * m)],
                      ignore_index=True)
    cells["rejected"] = cells.mass < CUTOFF
    cells.to_csv(out / "cell_mass.tsv.gz", sep="\t", index=False)
    from p2_native_eff import group_mass
    M = group_mass(P, gs, gt); M.to_csv(out / "group_mass_common.tsv", sep="\t")
    keep_s, keep_t = P.sum(1) * n >= CUTOFF, P.sum(0) * m >= CUTOFF
    Me = group_mass(P * np.outer(keep_s, keep_t), gs, gt); Me.to_csv(out / "group_mass_eff.tsv", sep="\t")
    chk = compare(cells, M, Path(row["stored"]), "cell_mass.tsv.gz", "Entropic UOT")
    chk["max_abs_diff_group_mass"] = compare_group(M, Path(row["stored"]) / "group_mass_uot.tsv")
    chk |= {"median_scale": float(scale), "seconds": round(time.perf_counter() - t0, 1),
            "effective_mass_common": float(Me.to_numpy().sum())}
    (out / "check.json").write_text(json.dumps(chk, indent=1))
    (out / "DONE").write_text("{}")


def run_native(row: dict) -> None:
    from p2_run import ENVS, ENV_OF, NATIVE_TIMEOUT
    out = Path(row["out"])
    cmd = [ENVS[ENV_OF[row["kind"]]], "-I", str(HERE / "p2_native_eff.py"), "--kind", row["kind"], "--source",
           row["source"], "--target", row["target"], "--truth", row["truth"], "--stored", row["stored"], "--out", str(out)]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, "PYTHONNOUSERSITE": "1"},
                           timeout=NATIVE_TIMEOUT)
    except subprocess.TimeoutExpired:
        (out / "TIMEOUT").write_text("{}"); return
    (out / "native.log").write_text((r.stdout + r.stderr)[-20000:])
    ok = r.returncode == 0 and (out / "group_mass_eff.tsv").exists() and (out / "check.json").exists()
    (out / ("DONE" if ok else "FAILED")).write_text(json.dumps({"exit": r.returncode}))


def _one(row: dict) -> None:
    out = Path(row["out"])
    if any((out / f).exists() for f in ("DONE", "FAILED", "TIMEOUT")):
        return
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    try:
        run_classical_uot(row) if row["kind"] == "classical" else run_native(row)
    except Exception:
        (out / "ERROR").write_text(traceback.format_exc())
    (out / "seconds.txt").write_text(f"{time.perf_counter() - t0:.1f}\n")


def run(out: Path, procs: int, shard: int, nshards: int) -> None:
    from multiprocessing import get_context
    rows = pd.read_csv(out / "REFIT_WORKLIST.tsv", sep="\t").to_dict("records")[shard::nshards]
    rows = [r for r in rows if not any((Path(r["out"]) / f).exists() for f in ("DONE", "FAILED", "TIMEOUT"))]
    print(f"shard {shard}/{nshards}: {len(rows)} rows", flush=True)
    with get_context("spawn").Pool(procs, maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(_one, rows):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows), flush=True)


# -------------------------------------------------------------------------------------------------------------- eval
def mass_metrics(total, correct, tp, mstar, pre="") -> dict:
    d = {f"{pre}M_eff": total, f"{pre}correct_mass": correct, f"{pre}TP_m": tp, f"{pre}M_star": mstar,
         f"{pre}matching_accuracy": correct / total if total > 0 else np.nan,
         f"{pre}mass_precision": tp / total if total > 0 else np.nan,
         f"{pre}mass_recall": tp / mstar if mstar > 0 else np.nan,
         f"{pre}mass_f1": 2 * tp / (total + mstar) if total + mstar > 0 else np.nan}
    d[f"{pre}matching_accuracy_status"] = "ok" if total > 0 else "N/A (no effective mass)"
    return d


def from_matrix(M: pd.DataFrame, caps: pd.DataFrame, pre="") -> dict:
    """caps: shared groups with A_g, B_g (unified_groups)."""
    total = float(M.to_numpy().sum())
    correct = tp = mstar = 0.0
    for g, A, B in zip(caps.source_group.astype(str), caps.A_g, caps.B_g):
        mg = float(M.loc[g, g]) if g in M.index and g in M.columns else 0.0
        correct += mg; tp += min(mg, A, B); mstar += min(A, B)
    # every same-label pair is a shared group (a group present on both sides); checked against the matrix labels
    assert not (set(M.index) & set(M.columns)) - set(caps.source_group.astype(str)), "same-label group outside S"
    return mass_metrics(total, correct, tp, mstar, pre)


def evaluate(old: Path, refit: Path | None, dest: Path, cot_full: bool) -> None:
    U = pd.read_csv(old / "UNIFIED_per_fit.tsv", sep="\t")
    G = pd.read_csv(old / "UNIFIED_groups.tsv", sep="\t")
    rw = None
    if refit is not None and (refit / "REFIT_WORKLIST.tsv").exists():
        rw = pd.read_csv(refit / "REFIT_WORKLIST.tsv", sep="\t")
        rw["key"] = list(zip(rw.level, rw.replicate, rw.biological_case, rw.kind))
        rw = rw.set_index("key")
    out = []
    keys = U[["level", "replicate", "case", "kind", "method"]].drop_duplicates()
    for _, k in keys.iterrows():
        u = U[(U.level == k.level) & (U.replicate == k.replicate) & (U.case == k.case) & (U.method == k.method)]
        f1 = u[u.metric == "F1"].set_index("side"); cmr = u[u.metric == "CMR"].iloc[0]
        caps = G[(G.level == k.level) & (G.replicate == k.replicate) & (G.case == k.case) & (G.method == k.method)]
        d = unit_dir(old, k.level, k.replicate, k.case) / k.kind
        rec = {"level": k.level, "replicate": int(k.replicate), "case": k.case, "kind": k.kind, "method": k.method,
               "flag": cmr.get("flag", "") if pd.notna(cmr.get("flag", np.nan)) else "",
               "effective_coupling_empty": bool(cmr.get("effective_coupling_empty", False))
               if pd.notna(cmr.get("effective_coupling_empty", np.nan)) else False}
        for s in ("source", "target"):
            x = f1.loc[s]
            rec |= {f"cells_{s}": int(x.cells), f"rejected_{s}": int(x.rejected), f"positives_{s}": int(x.positives),
                    f"fp_{s}": int(x.fp), f"tn_{s}": int(x.tn), f"tp_{s}": int(x.tp), f"fn_{s}": int(x.fn),
                    f"retained_fraction_{s}": 1 - x.rejected / x.cells, f"frr_{s}": x.frr,
                    f"rejection_f1_{s}": x.f1, f"rejection_precision_{s}": x.precision,
                    f"rejection_recall_{s}": x.recall}
        neg = rec["fp_source"] + rec["tn_source"] + rec["fp_target"] + rec["tn_target"]
        rec["frr_pooled"] = (rec["fp_source"] + rec["fp_target"]) / neg if neg else np.nan
        # effective coupling
        if k.kind.startswith("cot"):
            if "M4-R" in k.method:          # group matrix not stored; the stored unified numbers of the block
                total = float(cmr.transported_mass_common_scale)
                rec |= mass_metrics(total, float(cmr.cmr_uncapped_correct_mass), float(cmr.cmr_numerator),
                                    float(cmr.cmr_denominator))
                rec["pi_eff_source"] = "stored M4-R retained x retained block totals"
            else:
                Mb = read_group(d / "group_mass_m4e_block.tsv")
                rec |= from_matrix(Mb, caps)
                rec["pi_eff_source"] = "stored M4-E retained x retained block"
                assert abs(rec["M_eff"] - float(cmr.transported_mass_common_scale)) < 1e-9
                if cot_full and (d / "coupling_m4e.npz").exists():
                    rec |= cot_unmasked(d, caps)
        else:
            gm = d / ("group_mass_" + CLASSICAL[k.method] + ".tsv" if k.kind == "classical" else "group_mass_common.tsv")
            Mw = read_group(gm)
            rec |= from_matrix(Mw, caps, pre="unmasked_")
            rec["unmasked_source"] = "stored whole plan"
            if rec["rejected_source"] == 0 and rec["rejected_target"] == 0:
                rec |= from_matrix(Mw, caps); rec["pi_eff_source"] = "whole plan (no cell r < 0.5)"
            else:
                key = (k.level, int(k.replicate), k.case, k.kind)
                rd = Path(rw.loc[[key]].iloc[0].out) if rw is not None and key in rw.index else None
                if rd is not None and not rd.exists() and refit is not None:
                    rd = refit / "rows" / f"{k.level}__rep{int(k.replicate)}__{key[2]}" / k.kind
                if rd is not None and (rd / "DONE").exists():
                    chk = json.loads((rd / "check.json").read_text())
                    rec |= from_matrix(read_group(rd / "group_mass_eff.tsv"), caps)
                    rec["pi_eff_source"] = "refit (Phase 2 inputs)"
                    rec |= {f"refit_{a}": b for a, b in chk.items() if not isinstance(b, (dict, list))}
                else:
                    rec |= mass_metrics(np.nan, np.nan, np.nan, np.nan)
                    rec["matching_accuracy_status"] = "pending refit"
                    rec["pi_eff_source"] = "refit pending"
        out.append(rec)
    E = pd.DataFrame(out)
    dest.mkdir(parents=True, exist_ok=True)
    E.to_csv(dest / "EFF_per_fit.tsv", sep="\t", index=False)
    summarise(E).to_csv(dest / "EFF_summary_by_level.tsv", sep="\t", index=False)
    st = E.groupby(["method", "pi_eff_source"]).size().rename("fits").reset_index()
    st.to_csv(dest / "EFF_STATUS.tsv", sep="\t", index=False)
    print(st.to_string())


def cot_unmasked(d: Path, caps) -> dict:
    """ConfidenceOT original (unmasked) coupling: the stored full M4-E coupling, rows / columns in
    cell_confidence.csv.gz order (as p2_massf1_diag.py --full)."""
    P = np.load(d / "coupling_m4e.npz")["coupling"].astype(np.float64)
    cc = pd.read_csv(d / "cell_confidence.csv.gz")
    cc = cc[cc.method == "M4-E"]
    lab = pd.read_csv(d.parent / "classical" / "cell_mass.tsv.gz", sep="\t")      # same unit, same cells: group labels
    lab = lab[lab.method == "Exact BOT"].set_index(["side", "observation_id"]).group.astype(str)
    gs = lab.loc[[("source", x) for x in cc[cc.side == "source"].observation_id]].to_numpy()
    gt = lab.loc[[("target", x) for x in cc[cc.side == "target"].observation_id]].to_numpy()
    assert P.shape == (len(gs), len(gt)), (d, P.shape)
    from p2_native_eff import group_mass
    r = from_matrix(group_mass(P, gs, gt), caps, pre="unmasked_")
    r["unmasked_source"] = "stored full M4-E coupling"
    return r


PRIMARY = [("all_shared", "frr_pooled", "Case 1 FRR"),
           ("population_lost", "rejection_f1_source", "Case 2 lost Rejection F1"),
           ("population_emerged", "rejection_f1_target", "Case 2 emerged Rejection F1"),
           ("populations_disjoint", "rejection_f1_source", "Case 3 source Rejection F1"),
           ("populations_disjoint", "rejection_f1_target", "Case 3 target Rejection F1"),
           ("all_shared", "matching_accuracy", "Case 1 Matching accuracy"),
           ("population_lost", "matching_accuracy", "Case 2 lost Matching accuracy"),
           ("population_emerged", "matching_accuracy", "Case 2 emerged Matching accuracy")]
SUPP = ["mass_f1", "mass_precision", "mass_recall", "M_eff", "retained_fraction_source", "retained_fraction_target",
        "frr_source", "frr_target", "rejection_precision_source", "rejection_recall_source",
        "rejection_precision_target", "rejection_recall_target", "unmasked_matching_accuracy", "unmasked_mass_f1",
        "unmasked_M_eff"]


def summarise(E: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (m, lv, case), d in E.groupby(["method", "level", "case"]):
        for c, col, lab in PRIMARY + [(case, x, x) for x in SUPP]:
            if c != case or col not in d:
                continue
            v = d[col].astype(float)
            ok = v.notna()
            rows.append({"method": m, "level": lv, "case": case, "readout": lab, "column": col,
                         "primary": (c, col, lab) in PRIMARY, "replicates": len(d), "defined_replicates": int(ok.sum()),
                         "mean_defined": v[ok].mean() if ok.any() else np.nan,
                         "sd_defined": v[ok].std() if ok.sum() >= 2 else np.nan,
                         "flagged_replicates": int((d.flag.fillna("") != "").sum()),
                         "pending_refit_replicates": int((d.pi_eff_source == "refit pending").sum())
                         if not col.startswith(("frr", "rejection", "retained", "unmasked")) else 0,
                         "values_by_replicate": "; ".join(f"{r}:{'N/A' if pd.isna(x) else f'{x:.6f}'}"
                                                          for r, x in zip(d.replicate, v))})
    return pd.DataFrame(rows)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("scope", "run", "eval"))
    p.add_argument("--old", type=Path); p.add_argument("--out", type=Path); p.add_argument("--refit", type=Path)
    p.add_argument("--dest", type=Path)
    p.add_argument("--procs", type=int, default=24)
    p.add_argument("--shard", type=int, default=0); p.add_argument("--nshards", type=int, default=1)
    p.add_argument("--cot-full", action="store_true")
    p.add_argument("--cases", nargs="*", help="scope: biological cases to refit (default all four)")
    a = p.parse_args()
    if a.stage == "scope":
        scope(a.old, a.out, a.cases)
    elif a.stage == "run":
        run(a.out, a.procs, a.shard, a.nshards)
    else:
        evaluate(a.old, a.refit, a.dest, a.cot_full)


if __name__ == "__main__":
    main()

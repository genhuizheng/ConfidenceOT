"""Per-cell transported mass of one gate-free fit whose coupling was never stored (user 2026-12-18: complete the
missing baseline F1). Same design as cell_mass_cutoff_20261217/cell_mass_row.py, more kinds.

    python cell_mass_row.py --kind KIND --job JSON --stored DIR --out DIR

The fit is the benchmark's own, called read-only, with its own inputs and seed:
  internal_partial                 otdb_common.coordinates / cost_matrix / solve_all(solvers=("partial",)), cost C1,
                                   seed 20260925 + index (the S1 partial OT, POT partial_wasserstein)
  moscot_bal / moscot_temporal     run_external.load + run_moscot(A, kind)   (authors' preprocessing and settings)
  cinemaot_tutorial / _default     run_external.load + run_cinemaot(A, n, kind) (package; declared log-domain fallback)
  wot                              run_external.load + run_wot(A, seed 20261118); the map is put on the common scale
                                   pi / n (one unit per source cell; FIGURE2_FINAL_METHODS_METRICS.md section 2)
Writes OUT/cell_mass.tsv.gz, one row per cell:
  side, observation_id, group, should_reject,
  mass = r = n * sum_j pi_ij (source) or m * sum_i pi_ij (target), pi on the common scale (a_i = 1/n, b_j = 1/m),
  rejected = r < 0.5  (unified_metrics.CUTOFF)
and OUT/check.json: the stored metrics of the original fit recomputed from this coupling (raw, as stored), so the fit
is shown to be the same one. Also OUT/transitions.tsv (group x group mass, common scale) for CMR.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH))
CUTOFF = 0.5
EXT = ("moscot_bal", "moscot_temporal", "cinemaot_tutorial", "cinemaot_default", "wot")
EXT_KEYS = ["transported_mass", "correct_mass", "rel_mass_unmatched_source", "rel_mass_shared_source",
            "rel_mass_unmatched_target", "rel_mass_shared_target"]


def cell_table(P, s_ids, t_ids, gs, gt, rs, rt):
    n, m = P.shape
    out = []
    for side, ids, g, r, mass in (("source", s_ids, gs, rs, P.sum(1) * n), ("target", t_ids, gt, rt, P.sum(0) * m)):
        out.append(pd.DataFrame({"side": side, "observation_id": ids, "group": g, "should_reject": r,
                                 "mass": mass, "rejected": mass < CUTOFF}))
    return pd.concat(out, ignore_index=True)


def internal_partial(job):
    import anndata as ad
    import otdb_common as oc
    S, T = ad.read_h5ad(job["source"]), ad.read_h5ad(job["target"])
    truth = pd.read_csv(job["truth"], sep="\t").set_index(["side", "observation_id"])
    gs, gt = S.obs.group.astype(str).to_numpy(), T.obs.group.astype(str).to_numpy()
    rs = truth.loc[[("source", x) for x in S.obs_names]].should_reject.to_numpy(bool)
    rt = truth.loc[[("target", x) for x in T.obs_names]].should_reject.to_numpy(bool)
    idx = job["index"]
    X, Y, diag, cos = oc.coordinates(S, T, 20260925 + idx, "C1")
    C, Xc, Yc, scale, rng = oc.cost_matrix(X, Y, cos, idx)
    r = oc.solve_all(C, Xc, Yc, scale, rng, idx, solvers=("partial",))["partial"]
    if "error" in r:
        raise RuntimeError(r["error"])
    P = np.asarray(r["coupling"], np.float64)
    n, m = P.shape
    sc_, tc_ = np.asarray(S.X.sum(1)).ravel(), np.asarray(T.X.sum(1)).ravel()
    new = {"transported_mass": float(P.sum()), "correct_mass": oc.group_metrics(P, gs, gt, sc_, tc_)["correct_mass"]}
    for side, s_, msk in (("source", P.sum(1) * n, rs), ("target", P.sum(0) * m, rt)):
        new[f"transported_share_shared_{side}"] = float(s_[~msk].mean()) if (~msk).any() else np.nan
        new[f"transported_share_unmatched_{side}"] = float(s_[msk].mean()) if msk.any() else np.nan
    return P, P, list(S.obs_names), list(T.obs_names), gs, gt, rs, rt, new, {"cost": "C1", "solver": "partial"}, {}


def external(kind, job):
    import anndata as ad
    import run_external as rx
    a = argparse.Namespace(source=job["source"], target=job["target"], truth=job["truth"])
    A, n, g, rej, nc, nf = rx.load(a)
    if kind == "wot":
        P, extra = rx.run_wot(A, 20261118)
    elif kind.startswith("moscot"):
        P, extra = rx.run_moscot(A, kind)
    else:
        P, extra = rx.run_cinemaot(A, n, kind)
    P = np.asarray(P, np.float64)
    s_ids = list(ad.read_h5ad(job["source"], backed="r").obs_names)
    t_ids = list(ad.read_h5ad(job["target"], backed="r").obs_names)
    row, _ = rx.coupling_metrics(P, n, g, rej, nc, nf)
    new = {k: row.get(k, np.nan) for k in EXT_KEYS}
    Pc = P / n if kind == "wot" else P          # common scale; every other method already is
    return P, Pc, s_ids, t_ids, g[:n], g[n:], rej[:n], rej[n:], new, {"method": kind}, extra


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", required=True, choices=("internal_partial",) + EXT)
    ap.add_argument("--job", required=True)
    ap.add_argument("--stored", type=Path, required=True, help="the original row directory (metrics.tsv)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    job = json.loads(a.job)
    t0 = time.time()
    P, Pc, s_ids, t_ids, gs, gt, rs, rt, new, sel, extra = (internal_partial(job) if a.kind == "internal_partial"
                                                            else external(a.kind, job))
    cells = cell_table(Pc, s_ids, t_ids, gs, gt, rs, rt)
    cells.to_csv(a.out / "cell_mass.tsv.gz", sep="\t", index=False)
    M = pd.DataFrame(Pc, index=gs, columns=gt).T.groupby(level=0).sum().T.groupby(level=0).sum()
    pd.DataFrame([{"source_group": x, "target_group": y, "mass": float(M.loc[x, y])} for x in M.index for y in M.columns]
                 ).to_csv(a.out / "transitions.tsv", sep="\t", index=False)
    st = pd.read_csv(a.stored / "metrics.tsv", sep="\t")
    for k, v in sel.items():
        if k in st.columns:
            st = st[st[k] == v]
    check = {"kind": a.kind, "seconds": round(time.time() - t0, 1), "stored_rows": int(len(st)), "metrics": {},
             "extra": {k: (v if isinstance(v, (bool, int, float, str)) else str(v)) for k, v in extra.items()}}
    if len(st) == 1:
        for k, v in new.items():
            old = float(st.iloc[0][k]) if k in st.columns and pd.notna(st.iloc[0][k]) else None
            check["metrics"][k] = {"new": None if pd.isna(v) else float(v), "stored": old,
                                   "abs_diff": None if old is None or pd.isna(v) else abs(float(v) - old)}
    diffs = [m["abs_diff"] for m in check["metrics"].values() if m["abs_diff"] is not None]
    check["max_abs_diff"] = max(diffs) if diffs else None
    (a.out / "check.json").write_text(json.dumps(check, indent=1))
    print(a.kind, "max_abs_diff", check["max_abs_diff"], f"{check['seconds']}s")


if __name__ == "__main__":
    main()

"""Per-cell transported mass of one gate-free fit, for the fixed-cutoff rejection F1 (user rule 2026-12-17).

    python cell_mass_row.py --kind internal_uot|moscot_unbal --job JSON --stored DIR --out DIR

The fit is the benchmark's own, called read-only, with its own seed:
  internal_uot  otdb_common.coordinates / cost_matrix / solve_all(solvers=("uot",)), cost C1, seed 20260925 + index:
                the entropic UOT (epsilon 0.1, lambda 1) of the S1 run (run_splatter.fit_one, same steps)
  moscot_unbal  run_external.load + run_moscot(A, "moscot_unbal"): the authors' preprocessing and settings of the
                external run (epsilon 1e-2, tau 0.95)
Writes OUT/cell_mass.tsv.gz, one row per cell:
  side, observation_id, group, should_reject,
  mass = n * sum_j pi_ij (source) or m * sum_i pi_ij (target): the cell's transported mass relative to its nominal
         marginal 1/n (1 = all of it), not normalised by the plan's total
  u = clip(1 - mass, 0, 1);  rejected = u > 0.5   (benchmark/comparator_rejection.py, FIXED_CUTOFF = 0.5)
and OUT/check.json: the stored metrics of the original fit recomputed from this coupling (the fit must be the same one).
No threshold is tuned and no other cutoff is computed.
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


def cell_table(P, s_ids, t_ids, gs, gt, rs, rt):
    n, m = P.shape
    out = []
    for side, ids, g, r, mass in (("source", s_ids, gs, rs, P.sum(1) * n), ("target", t_ids, gt, rt, P.sum(0) * m)):
        u = np.clip(1.0 - mass, 0.0, 1.0)
        out.append(pd.DataFrame({"side": side, "observation_id": ids, "group": g, "should_reject": r,
                                 "mass": mass, "u": u, "rejected": u > CUTOFF}))
    return pd.concat(out, ignore_index=True)


def internal(job):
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
    r = oc.solve_all(C, Xc, Yc, scale, rng, idx, solvers=("uot",))["uot"]
    if "error" in r:
        raise RuntimeError(r["error"])
    P = np.asarray(r["coupling"], np.float64)
    n, m = P.shape
    sc_, tc_ = np.asarray(S.X.sum(1)).ravel(), np.asarray(T.X.sum(1)).ravel()
    new = {"correct_mass": oc.group_metrics(P, gs, gt, sc_, tc_)["correct_mass"]}
    for side, s_, msk in (("source", P.sum(1) * n, rs), ("target", P.sum(0) * m, rt)):
        new[f"transported_share_shared_{side}"] = float(s_[~msk].mean()) if (~msk).any() else np.nan
        new[f"transported_share_unmatched_{side}"] = float(s_[msk].mean()) if msk.any() else np.nan
    return P, list(S.obs_names), list(T.obs_names), gs, gt, rs, rt, new, {"cost": "C1", "solver": "uot"}


def moscot_unbal(job):
    import anndata as ad
    import run_external as rx
    a = argparse.Namespace(source=job["source"], target=job["target"], truth=job["truth"])
    A, n, g, rej, nc, nf = rx.load(a)
    P, extra = rx.run_moscot(A, "moscot_unbal")
    P = np.asarray(P, np.float64)
    s_ids = list(ad.read_h5ad(job["source"], backed="r").obs_names)
    t_ids = list(ad.read_h5ad(job["target"], backed="r").obs_names)
    row, _ = rx.coupling_metrics(P, n, g, rej, nc, nf)
    keys = ["transported_mass", "correct_mass", "rel_mass_unmatched_source", "rel_mass_shared_source",
            "rel_mass_unmatched_target", "rel_mass_shared_target"]
    new = {k: row.get(k, np.nan) for k in keys}
    return P, s_ids, t_ids, g[:n], g[n:], rej[:n], rej[n:], new, {"method": "moscot_unbal", **extra}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", required=True, choices=("internal_uot", "moscot_unbal"))
    ap.add_argument("--job", required=True)
    ap.add_argument("--stored", type=Path, required=True, help="the original row directory (metrics.tsv)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    job = json.loads(a.job)
    t0 = time.time()
    P, s_ids, t_ids, gs, gt, rs, rt, new, sel = (internal if a.kind == "internal_uot" else moscot_unbal)(job)
    cells = cell_table(P, s_ids, t_ids, gs, gt, rs, rt)
    cells.to_csv(a.out / "cell_mass.tsv.gz", sep="\t", index=False)
    st = pd.read_csv(a.stored / "metrics.tsv", sep="\t")
    for k, v in sel.items():
        if k in st.columns and k in ("cost", "solver", "method"):
            st = st[st[k] == v]
    check = {"kind": a.kind, "seconds": round(time.time() - t0, 1), "stored_rows": int(len(st)), "metrics": {}}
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

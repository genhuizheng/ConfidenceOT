"""Group x group transported mass of the ConfidenceOT S1 fits (user 2026-12-17, Correct-group Mass Recovery).

    python cot_group_mass_row.py --job JSON --stored DIR --out DIR

The S1 couplings were not stored, so the fit is redone read-only with the benchmark's own code and seed, exactly as
run_splatter.fit_one: otdb_common.coordinates / cost_matrix (cost C1, seed 20260925 + index) and solve_all with the
ConfidenceOT solvers (M4-E, within-side split null, acceptance 0.99, epsilon 0.1, lambda 1; the generator is copied so
both backbones draw the same calibration subsample, as in S1).
Writes OUT/group_mass.tsv: solver (confidenceot | confidenceot_bot), support (block | full), source_group, target_group,
mass. block = coupling x outer(source gate, target gate): the real cell-to-cell transport (pairs with a rejected cell are
priced at the constant rejection cost, not the cell-to-cell cost); full = the whole coupling (traceability only).
Also OUT/gates.tsv.gz (per cell: side, observation_id, group, should_reject, rejected per solver) and OUT/check.json: the
stored S1 metrics recomputed from this fit (transported_mass, asserted_mass, false_asserted_share, rejected fractions).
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
sys.path.insert(0, str(HERE.parent))
SOLVERS = ("confidenceot", "confidenceot_bot")


def group_mass(P, gs, gt):
    M = pd.DataFrame(P, index=gs, columns=gt).T.groupby(level=0).sum().T.groupby(level=0).sum()
    return [{"source_group": a, "target_group": b, "mass": float(M.loc[a, b])} for a in M.index for b in M.columns]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--job", required=True)
    ap.add_argument("--stored", type=Path, required=True, help="the original S1 row directory (metrics.tsv)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    job = json.loads(a.job)
    t0 = time.time()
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
    res = oc.solve_all(C, Xc, Yc, scale, rng, idx, solvers=SOLVERS)
    st = pd.read_csv(a.stored / "metrics.tsv", sep="\t")
    rows, gates, check = [], [], {"seconds": None, "solvers": {}}
    gate_tab = pd.concat([pd.DataFrame({"side": "source", "observation_id": list(S.obs_names), "group": gs, "should_reject": rs}),
                          pd.DataFrame({"side": "target", "observation_id": list(T.obs_names), "group": gt, "should_reject": rt})],
                         ignore_index=True)
    for s in SOLVERS:
        r = res[s]
        if "error" in r:
            raise RuntimeError(f"{s}: {r['error']}")
        P = np.asarray(r["coupling"], np.float64)
        sg, tg = np.asarray(r["source_gate"], bool), np.asarray(r["target_gate"], bool)
        A = P * np.outer(sg, tg)
        rows += [{"solver": s, "support": "block"} | x for x in group_mass(A, gs, gt)]
        rows += [{"solver": s, "support": "full"} | x for x in group_mass(P, gs, gt)]
        gate_tab[f"rejected_{s}"] = np.concatenate([~sg, ~tg])
        new = {"transported_mass": float(P.sum()), "asserted_mass": float(A.sum()),
               "false_asserted_share": float((A * (gs[:, None] != gt[None, :])).sum() / A.sum()) if A.sum() > 0 else np.nan}
        for side, g, msk in (("source", sg, rs), ("target", tg, rt)):
            rej = ~g
            new[f"rejected_fraction_shared_{side}"] = float(rej[~msk].mean()) if (~msk).any() else np.nan
            new[f"rejected_fraction_unmatched_{side}"] = float(rej[msk].mean()) if msk.any() else np.nan
        old = st[(st.solver == s) & (st.cost == "C1")] if "solver" in st.columns else st.iloc[0:0]
        ck = {"stored_rows": int(len(old)), "metrics": {}}
        if len(old) == 1:
            for k, v in new.items():
                o = float(old.iloc[0][k]) if k in old.columns and pd.notna(old.iloc[0][k]) else None
                ck["metrics"][k] = {"new": None if pd.isna(v) else v, "stored": o,
                                    "abs_diff": None if o is None or pd.isna(v) else abs(v - o)}
        d = [m["abs_diff"] for m in ck["metrics"].values() if m["abs_diff"] is not None]
        ck["max_abs_diff"] = max(d) if d else None
        check["solvers"][s] = ck
    pd.DataFrame(rows).to_csv(a.out / "group_mass.tsv", sep="\t", index=False)
    gate_tab.to_csv(a.out / "gates.tsv.gz", sep="\t", index=False)
    check["seconds"] = round(time.time() - t0, 1)
    (a.out / "check.json").write_text(json.dumps(check, indent=1))
    print({s: check["solvers"][s]["max_abs_diff"] for s in SOLVERS}, f"{check['seconds']}s")


if __name__ == "__main__":
    main()

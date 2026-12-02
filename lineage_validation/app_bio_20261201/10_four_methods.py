"""Fit the project's four OT methods on IDENTICAL source / target cells of one application unit (user brief 2026-12-01,
Part I: "use exclusively BOT, UOT, ConfidenceOT-BOT, ConfidenceOT-UOT ... identical source/target cell populations,
preprocessing, and cost definitions").

  BOT               entropic balanced OT, log-domain Sinkhorn, epsilon 0.1     (otdb_common solver "sinkhorn")
  UOT               KL-UOT, every cell open, epsilon 0.1, lambda 1             (the ConfidenceOT backbone without a gate)
  ConfidenceOT-BOT  balanced backbone + M4-E gate, within-side-split calibration, acceptance 0.99
  ConfidenceOT-UOT  KL-UOT backbone + M4-E gate, same calibration                 (refitted here on the same cells)
Exact (network-simplex) BOT is fitted in addition where n x m <= 1.2e7, for the source tables only.

Cost and coordinates are the production ones: `ranknm256-midrank|none|scale|cos|pca50` (otdb_common.grid_coordinates C1,
seed 20261112 + manifest index), 2 - 2 cos / median-pair scale. Cells: all cells of the unit, or a seeded subsample per
side (stated per unit below and written to cells.tsv.gz; every cell of the listed focus types is kept). Where the full
unit is fitted, the refitted ConfidenceOT-UOT gate is compared with the production TACC gate (provenance check).

    python 10_four_methods.py <job> [<job> ...]       jobs: see JOBS
Outputs: results/app_bio_20261201/four_methods/<job>/  couplings.npz (float32), cells.tsv.gz, fit.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

OUTROOT = bc.FM_ROOT
SUB = 4000
ZF_KEEP_SRC = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)",
               "Fibroblasts (mpeg1.1)", "Fibroblasts (spock3)", "Valve fibroblasts", "Perivascular cells", "Epicardium (Ventricle)",
               "Epicardium (Atrium)"]
JOBS = {}
for d in ("101", "1015", "1016", "1039", "107", "1244", "1256", "1488"):
    JOBS[f"kang_{d}"] = dict(dataset="kang", unit=f"Kang_ctrl_to_stim_donor{d}", sub=None)
for dose in ("0.1", "0.5", "1", "5", "10", "50", "100"):
    JOBS[f"sciplex2_Nutlin_{dose}"] = dict(dataset="sciplex2", unit=f"sciPlex2_Nutlin_0_to_{dose}uM", sub=None)
for dose in ("1", "10", "100"):
    JOBS[f"sciplex2_Dex_{dose}"] = dict(dataset="sciplex2", unit=f"sciPlex2_Dex_0_to_{dose}uM", sub=None)
for seed in (1, 2):
    for tag, u in (("ctrl3", "Zebrafish_untreated_Ctrl_to_3dpi"), ("d3d7", "Zebrafish_untreated_3dpi_to_7dpi"),
                   ("iwr7", "Zebrafish_morphine_to_IWR1_7dpi"), ("iwr3", "Zebrafish_morphine_to_IWR1_3dpi")):
        JOBS[f"zf_{tag}_s{seed}"] = dict(dataset="zebrafish", unit=u, sub=SUB, seed=seed, keep_col="Cell_type", keep=ZF_KEEP_SRC)
for u in ("LARRY_LK_d2_to_d4", "LARRY_LK_d2_to_d6", "LARRY_LSK_d2_to_d4", "LARRY_LSK_d2_to_d6"):
    JOBS[f"larry_{u.split('_', 1)[1]}"] = dict(dataset="larry", unit=u, sub=SUB, seed=1, keep_col="clone_fate", keep=None)


def pick(A, spec, side, rng):
    n = A.n_obs
    if spec["sub"] is None or n <= spec["sub"]:
        return np.ones(n, bool)
    keep = np.zeros(n, bool)
    if spec["keep_col"] == "Cell_type":
        keep |= np.isin(A.obs.Cell_type.astype(str).to_numpy(), spec["keep"])
    elif spec["keep_col"] == "clone_fate":
        # LARRY: keep every barcoded cell (clone >= 0) on the source side; the target is a random subsample of all cells
        if side == "source":
            keep |= A.obs["clone"].astype(int).to_numpy() >= 0
    if keep.sum() > spec["sub"]:
        idx = np.flatnonzero(keep); keep[:] = False; keep[rng.choice(idx, spec["sub"], replace=False)] = True
    rest = np.flatnonzero(~keep)
    keep[rng.choice(rest, spec["sub"] - keep.sum(), replace=False)] = True
    return keep


def run(job: str):
    import otdb_common as oc
    spec = JOBS[job]; out = OUTROOT / job
    if (out / "fit.json").exists():
        print("exists", job); return
    out.mkdir(parents=True, exist_ok=True)
    S, T, idx = bc.load_unit(spec["dataset"], spec["unit"])
    rng = np.random.default_rng(20261201 + spec.get("seed", 0))
    ks, kt = pick(S, spec, "source", rng), pick(T, spec, "target", rng)
    Ss, Ts = S[ks].copy(), T[kt].copy()
    t0 = time.time()
    C, Xc, Yc, scale, rng2 = bc.coordinates(Ss, Ts, idx)
    solvers = ["sinkhorn", "uot", "confidenceot_bot", "confidenceot"]
    if C.size <= 1.2e7:
        solvers.insert(0, "emd")
    res = oc.solve_all(C, Xc, Yc, scale, rng2, idx, solvers=tuple(solvers))
    name = {"emd": "BOT_exact", "sinkhorn": "BOT", "uot": "UOT", "confidenceot_bot": "ConfidenceOT-BOT", "confidenceot": "ConfidenceOT-UOT"}
    arrays, info = {}, {"job": job, **{k: v for k, v in spec.items() if k != "keep"}, "source_cells": int(ks.sum()),
                         "target_cells": int(kt.sum()), "source_total": int(S.n_obs), "target_total": int(T.n_obs),
                         "cost_scale": float(scale), "seconds": None, "methods": {}}
    for s, r in res.items():
        m = name[s]
        if "error" in r:
            info["methods"][m] = {"error": r["error"]}; continue
        arrays[f"{m}__coupling"] = r["coupling"].astype(np.float32)
        rec = {"total_mass": float(r["coupling"].sum())}
        if r.get("source_gate") is not None:
            arrays[f"{m}__source_gate"] = r["source_gate"]; arrays[f"{m}__target_gate"] = r["target_gate"]
            rec.update(rejection_cost=r["rejection_cost"], source_rejected=float((~r["source_gate"]).mean()),
                       target_rejected=float((~r["target_gate"]).mean()))
        if "marginal_error" in r:
            rec["marginal_error"] = r["marginal_error"]
        info["methods"][m] = rec
    np.savez_compressed(out / "couplings.npz", **arrays)
    cells = pd.concat([pd.DataFrame({"side": "source", "cell": Ss.obs_names}), pd.DataFrame({"side": "target", "cell": Ts.obs_names})])
    # provenance: production TACC ConfidenceOT-UOT gate on the same cells
    g = bc.gates(spec["dataset"], spec["unit"])
    cells["production_rejected"] = np.r_[g["source"].reindex(Ss.obs_names).to_numpy(), g["target"].reindex(Ts.obs_names).to_numpy()]
    cells.to_csv(out / "cells.tsv.gz", sep="\t", index=False)
    if "ConfidenceOT-UOT__source_gate" in arrays:
        for side, key, n in (("source", "ConfidenceOT-UOT__source_gate", Ss.obs_names), ("target", "ConfidenceOT-UOT__target_gate", Ts.obs_names)):
            prod = g[side].reindex(n).to_numpy(bool); refit = ~arrays[key]
            info["methods"]["ConfidenceOT-UOT"][f"{side}_agreement_with_production"] = float((prod == refit).mean())
            info["methods"]["ConfidenceOT-UOT"][f"{side}_production_rejected"] = float(prod.mean())
    info["seconds"] = round(time.time() - t0, 1)
    (out / "fit.json").write_text(json.dumps(info, indent=1))
    print(job, info["seconds"], "s", {k: {kk: (round(vv, 3) if isinstance(vv, float) else vv) for kk, vv in v.items()} for k, v in info["methods"].items()}, flush=True)


if __name__ == "__main__":
    jobs = sys.argv[1:] or list(JOBS)
    for j in jobs:
        if j.endswith("*"):
            for k in JOBS:
                if k.startswith(j[:-1]):
                    run(k)
        else:
            run(j)

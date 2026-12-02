"""Cancer pilots: fit BOT, UOT, ConfidenceOT-BOT and ConfidenceOT-UOT on identical cells of each source -> target pair, with
the application preprocessing `ranknm256-midrank|none|scale|cos|pca50` (otdb_common C1 coordinates, 2 - 2 cos / median
scale). Lineage barcodes, sort gates and condition labels are never used in fitting.

Pairs (genuine sampling order within one culture replicate or one patient; nothing pooled across replicates / patients):
  watermelon  d0 -> d3 rep1 / rep2 (shared d0 library), d3 -> d7 within rep, d7 -> d14 within rep (d14 = the three
              mCherry gates pooled as sequenced; gate label kept for scoring only).
  kuramochi   C -> T10.P, C -> T320.P (acute 9 days), C -> T10.A, C -> T320.A (adapted), within each replicate pool R1 / R2.
  cll         consecutive samples per patient, CLL B cells only (marker call in 03_; written to obs['cll_cell'] there).
Cells: at most 4,000 per side, seeded random subsample (stated in fit.json); exact BOT when n x m <= 1.2e7.

    python 02_four_methods.py <job-prefix> ...
Outputs: results/cancer_pilots_20261201/four_methods/<job>/  couplings.npz, cells.tsv.gz, fit.json
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(os.environ.get("CONFIDENCEOT_REPO", Path(__file__).resolve().parents[2]))
for p in (REPO / "src", REPO / "ot_depth_benchmark_20261117", REPO / "realdata_benchmark", REPO / "realdata_benchmark" / "splatter_local", REPO):
    sys.path.insert(0, str(p))
ROOT = Path(os.environ.get("CANCER_PILOT_ROOT", REPO / "results/cancer_pilots_20261201"))
SUB = 4000
SEED_BASE = 20261201


def jobs():
    J = {}
    for r in ("rep1", "rep2"):
        J[f"wm_d0_d3_{r}"] = ("watermelon_pc9.h5ad", ("sample_name", "0"), ("sample_name", f"3_{r}"))
        J[f"wm_d3_d7_{r}"] = ("watermelon_pc9.h5ad", ("sample_name", f"3_{r}"), ("sample_name", f"7_{r}"))
        J[f"wm_d7_d14_{r}"] = ("watermelon_pc9.h5ad", ("sample_name", f"7_{r}"), ("sample_prefix", f"14_{r}"))
    for r in ("R1", "R2"):
        for t in ("T10.P", "T320.P", "T10.A", "T320.A"):
            J[f"ku_C_{t}_{r}"] = ("kuramochi_acute_adapted.h5ad", ("sample", f"C.{r}"), ("sample", f"{t}.{r}"))
    # França 2024 escalation series: consecutive stages (serial ancestry), plus PC9 naive -> acute P1.2 vs naive -> adapted T1.2
    ku = ["C", "T1", "T2.5", "T5", "T10", "T20", "T40", "T80", "T160", "T320"]
    a3 = ["C", "T003", "T006", "T0125", "T0250", "T05", "T1", "T2", "T4"]
    p9 = ["C", "T0008", "T0016", "T0032", "T0075", "T0150", "T0300", "T0600", "T1.2"]
    for tag, f, st in (("fk", "franca_kuramochi_escalation.h5ad", ku), ("fa", "franca_a375.h5ad", a3), ("fp", "franca_pc9.h5ad", p9)):
        for a, b in zip(st[:-1], st[1:]):
            J[f"{tag}_{a}_{b}"] = (f, ("stage", a), ("stage", b))
    J["fp_C_P1.2"] = ("franca_pc9.h5ad", ("stage", "C"), ("stage", "P1.2"))
    J["fp_C_T1.2"] = ("franca_pc9.h5ad", ("stage", "C"), ("stage", "T1.2"))
    J["fk_C_T10"] = ("franca_kuramochi_escalation.h5ad", ("stage", "C"), ("stage", "T10"))
    J["fk_C_T320"] = ("franca_kuramochi_escalation.h5ad", ("stage", "C"), ("stage", "T320"))
    for pat, days in (("CLL6", (0, 30, 120, 280)), ("CLL5", (0, 30, 150)), ("CLL8", (0, 30, 120)), ("CLL1", (0, 120))):
        for a, b in zip(days[:-1], days[1:]):
            J[f"cll_{pat}_d{a}_d{b}"] = ("cll_ibrutinib_annotated.h5ad", ("cll_sample", f"{pat}_d{a}"), ("cll_sample", f"{pat}_d{b}"))
    return J


def select(A, rule):
    col, val = rule
    if col == "sample_prefix":
        return A.obs["sample_name"].astype(str).str.startswith(val).to_numpy()
    if col == "cll_sample":
        return ((A.obs["sample"].astype(str) == val) & A.obs["cll_cell"].astype(bool)).to_numpy()
    return (A.obs[col].astype(str) == val).to_numpy()


def run(job, spec, index):
    import anndata as ad
    import otdb_common as oc
    out = ROOT / "four_methods" / job
    if (out / "fit.json").exists():
        print("exists", job); return
    out.mkdir(parents=True, exist_ok=True)
    A = ad.read_h5ad(ROOT / "h5ad" / spec[0])
    ms, mt = select(A, spec[1]), select(A, spec[2])
    rng = np.random.default_rng(SEED_BASE + index)
    for m in (ms, mt):
        if m.sum() > SUB:
            idx = np.flatnonzero(m); m[:] = False; m[rng.choice(idx, SUB, replace=False)] = True
    S, T = A[ms].copy(), A[mt].copy()
    t0 = time.time()
    X, Y, _ = oc.grid_coordinates(S, T, 20261112 + index, "C1")
    C, Xc, Yc, scale, rng2 = oc.cost_matrix(X, Y, True, index)
    solvers = ["sinkhorn", "uot", "confidenceot_bot", "confidenceot"]
    if C.size <= 1.2e7:
        solvers.insert(0, "emd")
    res = oc.solve_all(C, Xc, Yc, scale, rng2, index, solvers=tuple(solvers))
    name = {"emd": "BOT_exact", "sinkhorn": "BOT", "uot": "UOT", "confidenceot_bot": "ConfidenceOT-BOT", "confidenceot": "ConfidenceOT-UOT"}
    arrays, info = {}, {"job": job, "file": spec[0], "source": spec[1], "target": spec[2], "source_cells": int(ms.sum()),
                         "target_cells": int(mt.sum()), "cost_scale": float(scale), "methods": {}}
    for s, r in res.items():
        m = name[s]
        if "error" in r:
            info["methods"][m] = {"error": r["error"]}; continue
        arrays[f"{m}__coupling"] = r["coupling"].astype(np.float32)
        rec = {"total_mass": float(r["coupling"].sum())}
        if r.get("source_gate") is not None:
            arrays[f"{m}__source_gate"] = r["source_gate"]; arrays[f"{m}__target_gate"] = r["target_gate"]
            rec.update(source_rejected=float((~r["source_gate"]).mean()), target_rejected=float((~r["target_gate"]).mean()),
                       rejection_cost=r["rejection_cost"])
        info["methods"][m] = rec
    np.savez_compressed(out / "couplings.npz", **arrays)
    pd.concat([pd.DataFrame({"side": "source", "cell": S.obs_names}), pd.DataFrame({"side": "target", "cell": T.obs_names})]).to_csv(
        out / "cells.tsv.gz", sep="\t", index=False)
    info["seconds"] = round(time.time() - t0, 1)
    (out / "fit.json").write_text(json.dumps(info, indent=1))
    print(job, info["seconds"], "s", {k: {kk: round(vv, 3) for kk, vv in v.items() if isinstance(vv, float)} for k, v in info["methods"].items()}, flush=True)


if __name__ == "__main__":
    J = jobs(); keys = list(J)
    for pre in sys.argv[1:]:
        for i, k in enumerate(keys):
            if k.startswith(pre):
                run(k, J[k], i)

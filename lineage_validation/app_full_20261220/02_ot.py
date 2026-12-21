"""Applications rerun with the benchmark-selected preprocessing (user 2026-12-20), every cell, ConfidenceOT-UOT.

Configuration: ranknm512-expected|none|scale|cos|pca50, selected in Step 1 of
ot_depth_benchmark_20261117/PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md (42,624 W_full + min fits, job 1252003).
Algorithm: W_full + min, exactly the frozen path of ot_depth_benchmark_20261117/gate_diagnosis_20261218/wfull_min_rerun.py
(job 1249708, approved 2026-12-18), imported read-only:
  1. coordinates  rep_balance.weighted_coordinates: encoding, top-variance genes, scaling and PCA fitted with side weights
                  1/(2 n_S), 1/(2 n_T); every cell projected; unit rows (cos)
  2. gate         gate_diag.gate_copy in both orientations; ref = min, dis = min; open = ref > dis and obs > dis
  3. correction   open: the production mnncovlocal displacement of the target with the forward anchors (gate_diag.local_shift,
                  global shift when < 5 anchors); closed: nothing moves
  4. cost         as 02_run_pair 'coord_allgenes_nopca_noscale_cos': unit rows, median cross-side pair scale (generator
                  fit_seed + index * 104729), squared Euclidean / scale
  5. fit          02_run_pair's ConfidenceOT-UOT on CUDA float64: within-side split null on min(2,000, N, M) cells per side
                  (seeds fit_seed + index, + 7), 5 + 5 replicates, acceptance 0.99, KL-UOT epsilon 0.1, lambda 1, M4-E,
                  budgets 0.95 not enforced, tolerance 1e-4, uniform marginals
Every unit is fitted blockwise (dual potentials kept); where N x M <= 1.25e9 the dense solver is fitted too and must meet
criterion A of mouse_embryo/24_check_blockwise_equivalence.py; the gates reported are the dense ones where dense ran.
Seeds: applications use the application production's (PCA 20261112 + index, fit 20260831), the provenance check the
Splatter benchmark's (20260925 for both), so the benchmark's own rows can be reproduced.

    python 02_ot.py coords  --manifest M --out O [--only U ...] [--shard i --nshards n]   (CPU env)
    python 02_ot.py fit     --manifest M --out O --labels cell_type,... [--only U ...]       (CUDA env)
    python 02_ot.py summary --manifest M --out O
    python 02_ot.py provenance --out O --bench-row <config_selection row dir> --only U    (after coords + fit)
A finished unit (coords.npz / fit.json) is skipped, so a rerun resumes.

Outputs per O/<unit>/: coords.npz (fit coordinates, scale, generator state, gate record), cells_meta.tsv.gz (every obs
column), cells.tsv.gz (+ gates, margins, transported mass active / all), potentials.npz (enough to rebuild the coupling),
partner_<label>.npz and flows_<label>.tsv per label column, fit.json (every parameter, calibration, solver, criterion A,
timings, environment). O/summary/units.tsv.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = Path(os.environ.get("CONFIDENCEOT_REPO", HERE.parents[1]))
CID = "ranknm512-expected|none|scale|cos|pca50"
DENSE_MAX = 1.25e9  # cells^2; job 1240893: 1.21e9 fit in 84 GiB, 2.0e9 did not fit
EPSILON, LAMBDA, ACCEPT, TOL = 0.1, 1.0, 0.99, 1e-4


def git_commit() -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception:
        return ""


def units(a) -> pd.DataFrame:
    m = pd.read_csv(a.manifest)
    if "eligible" in m:
        m = m[m.eligible.astype(str).str.lower() == "true"]
    m = m.assign(index=m.index)  # the manifest row index seeds the unit, as in production
    if a.only:
        m = m[m.pair_id.astype(str).isin(a.only)]
    return m.iloc[a.shard::a.nshards] if a.nshards > 1 else m


# ------------------------------------------------------------------------------------------------------------ coords
def frozen_modules():
    sys.path.insert(0, str(REPO / "ot_depth_benchmark_20261117" / "gate_diagnosis_20261218"))
    sys.path.insert(0, str(REPO / "ot_depth_benchmark_20261117"))
    import gate_diag as gd          # puts the production snapshot (PROD_CODE, commit 247d0a6) on the path
    import rep_balance as rbl
    import fixed_cost as fcost
    import v3_common as v3
    return gd, rbl, fcost, v3


def coordinates(S, T, index: int, pca_seed_base: int, fit_seed: int):
    gd, rbl, fcost, v3 = frozen_modules()
    from confidenceot import median_pair_scale
    from confidenceot.preprocessing import unit_rows
    _, _, _, cos = gd.spec_of(CID, v3)
    t0 = time.time()
    XE, YE = rbl.weighted_coordinates(CID, S, T, pca_seed_base + index, v3)
    t1 = time.time()
    shift, anchors, gf = gd.gate_copy(XE, YE)
    _, _, gs = gd.gate_copy(YE, XE)
    ref, dis = min(gf["ref"], gs["ref"]), min(gf["dis"], gs["dis"])
    is_open = bool(ref > dis and gf["obs"] > dis)
    rec = {"config_id": CID, "algorithm": "W_full + min (wfull_min_rerun.py, frozen)", "n_source": len(XE), "n_target": len(YE),
           "E_X_sha": fcost.sha(XE), "E_Y_sha": fcost.sha(YE),
           "gate_forward": {k: gf[k] for k in ("obs", "ref", "dis", "score", "w")},
           "gate_swapped": {k: gs[k] for k in ("obs", "ref", "dis", "score", "w")},
           "obs_gap": abs(gf["obs"] - gs["obs"]), "ref_min": ref, "dis_min": dis, "open": is_open,
           "pca_seed": pca_seed_base + index, "cost_generator_seed": fit_seed + index * 104729}
    if is_open:
        if anchors is None or len(anchors[0]) < 5:
            Yf = YE - np.broadcast_to(np.asarray(shift, YE.dtype), YE.shape); rec["global_fallback"] = True
        else:
            Yf = gd.local_shift(YE, shift, anchors); rec["global_fallback"] = False
    else:
        Yf = YE.copy()
    rec["anchors"] = 0 if anchors is None else int(len(anchors[0]))
    rec["disp_norm_median"] = float(np.median(np.linalg.norm(YE - Yf, axis=1)))
    X = np.asarray(XE, np.float32); Y = np.asarray(Yf, np.float32)
    if cos:  # 02_run_pair 'coord_allgenes_nopca_noscale_cos' normalises the rows it is given
        X, Y = unit_rows(X), unit_rows(Y)
    rng = np.random.default_rng(fit_seed + index * 104729)
    scale = float(median_pair_scale(X, Y, rng=rng))
    rec["seconds"] = {"embed": round(t1 - t0, 1), "gate_and_correction": round(time.time() - t1, 1)}
    return X, Y, scale, rng, rec


def stage_coords(a) -> None:
    import anndata as ad
    for _, row in units(a).iterrows():
        u = str(row.pair_id); d = a.out / u
        if (d / "coords.npz").exists():
            print("done", u, flush=True); continue
        d.mkdir(parents=True, exist_ok=True)
        S, T = ad.read_h5ad(row.source_h5ad), ad.read_h5ad(row.target_h5ad)
        meta = []
        for side, A in (("source", S), ("target", T)):
            o = A.obs.copy()
            o = pd.DataFrame({c: o[c].astype(str).to_numpy() for c in o.columns})
            o.insert(0, "obs_name", A.obs_names.astype(str)); o.insert(0, "order", np.arange(A.n_obs)); o.insert(0, "side", side)
            meta.append(o)
        X, Y, scale, rng, rec = coordinates(S, T, int(row["index"]), a.pca_seed_base, a.fit_seed)
        pd.concat(meta, ignore_index=True).to_csv(d / "cells_meta.tsv.gz", sep="\t", index=False)
        np.savez(d / "coords.npz", X=X, Y=Y, scale=scale, rng_state=json.dumps(rng.bit_generator.state),
                 record=json.dumps(rec, default=float), index=int(row["index"]))
        print(u, X.shape, Y.shape, "gate open" if rec["open"] else "gate closed", round(scale, 6), rec["seconds"], flush=True)


# --------------------------------------------------------------------------------------------------------------- fit
def calibrate(X, Y, scale, rng, index: int, fit_seed: int):
    from confidenceot import calibrate_confidence_cost, within_side_null_costs
    limit = min(2000, len(X), len(Y))
    si = np.sort(rng.choice(len(X), limit, replace=False)); ti = np.sort(rng.choice(len(Y), limit, replace=False))
    sn = within_side_null_costs(X[si], observed_scale=scale, seed=fit_seed + index, n_replicates=10)
    tn = within_side_null_costs(Y[ti], observed_scale=scale, seed=fit_seed + index + 7, n_replicates=10)
    return calibrate_confidence_cost(sn[:5] + tn[:5], sn[5:] + tn[5:], backbone="uot", epsilon=EPSILON, lambda_a=LAMBDA,
                                     lambda_b=LAMBDA, null_semantics="within_side_split", within_side_acceptance_minimum=ACCEPT,
                                     source_rejection_budget=0.95, target_rejection_budget=0.95, tolerance=TOL, grid_size=5,
                                     device="cuda", workers=1, fallback_to_cpu=False), limit


def model(rejection_cost: float):
    from confidenceot import ConfidenceOT
    return ConfidenceOT(backbone="uot", variant="exact", rejection_cost=rejection_cost, epsilon=EPSILON, lambda_a=LAMBDA,
                        lambda_b=LAMBDA, source_rejection_budget=0.95, target_rejection_budget=0.95,
                        enforce_rejection_budget=False, tolerance=TOL, device="cuda", cuda_dtype="float64")


def cal_record(cal, limit: int) -> dict:
    out = {"calibration_cells_per_side": limit}
    for k, v in vars(cal).items():
        if isinstance(v, (bool, int, float, str)):
            out[k] = v
        elif isinstance(v, np.ndarray):
            out[k] = v.tolist()
        elif k == "warning_messages":
            out[k] = list(v)
    return out


def flags(res) -> dict:
    return {"backend": str(res.backend), "outer_iterations": int(res.n_outer_iterations), "inner_iterations": int(res.total_inner_iterations),
            "outer_converged": bool(res.outer_converged), "inner_converged": bool(res.inner_converged), "cycle": bool(res.cycle_detected),
            "objective": float(res.objective), "seconds": float(res.fit_seconds),
            "source_rejected": float(np.mean(~res.source_gate)), "target_rejected": float(np.mean(~res.target_gate))}


def side_table(res, side: str) -> dict:
    conf = getattr(res, f"{side}_confidence")
    return {"retained": getattr(res, f"{side}_gate"), "raw_retained": getattr(res, f"{side}_raw_gate"),
            "score": getattr(res, f"{side}_score"), "decision_cost": conf.decision_cost,
            "signed_rejection_margin": conf.signed_rejection_margin, "relative_rejection_margin": conf.relative_rejection_margin,
            "gate_coefficient": conf.gate_coefficient, "budget_overridden": conf.budget_overridden}


BLOCKWISE_ONLY_BASIS = ("dense does not fit in GPU memory (N x M > 1.25e9); the blockwise solver is the dense solver on row "
                        "blocks (confidenceot/blockwise.py, same Sinkhorn updates, full OT problem, no subsampling). Equality "
                        "with dense: float64 to 1e-15 on the MOSTA checks (24_check_blockwise_equivalence.py), criterion A on 4 "
                        "zebrafish units in job 1240893, and every dense + blockwise unit of this run (coupling, marginals, "
                        "objective, gates in fit.json 'dense_vs_blockwise').")


def coupling_compare(cost, block, dense) -> dict:
    """Every coupling entry of the blockwise fit (rebuilt block by block from its potentials) against the dense fit's
    coupling, and both marginals and total masses. Reported as numbers; no tolerance is applied here."""
    from confidenceot.blockwise import _full_precision_matmul, _rebuild
    torch, _, blocks, pot = _rebuild(cost, block, None)[:4]
    P = np.asarray(dense.coupling, dtype=np.float64)
    n, m = P.shape
    rs_b = np.zeros(n); cs_b = np.zeros(m); mx = 0.0; l1 = 0.0
    with _full_precision_matmul(torch):
        for start, stop in blocks.ranges:
            _, cb = blocks.coupling_block(start, stop, pot.log_u, pot.log_v)
            cb = cb.detach().cpu().double().numpy()
            d = np.abs(cb - P[start:stop])
            mx = max(mx, float(d.max())); l1 += float(d.sum())
            rs_b[start:stop] = cb.sum(1); cs_b += cb.sum(0)
    rs_d, cs_d = P.sum(1), P.sum(0)
    tot_d, tot_b = float(rs_d.sum()), float(rs_b.sum())
    return {"coupling_max_abs_difference": mx, "coupling_max_entry_dense": float(P.max()),
            "coupling_l1_difference": l1, "coupling_l1_difference_over_total_mass": l1 / max(tot_d, 1e-300),
            "total_mass_dense": tot_d, "total_mass_blockwise": tot_b,
            "source_marginal_max_abs_difference": float(np.abs(rs_b - rs_d).max()),
            "target_marginal_max_abs_difference": float(np.abs(cs_b - cs_d).max()),
            "source_marginal_max_dense": float(rs_d.max()), "target_marginal_max_dense": float(cs_d.max())}


def stage_fit(a) -> None:
    import torch
    from confidenceot.blockwise import CoordinateCost, transport_reductions
    if not torch.cuda.is_available():
        raise SystemExit("no CUDA device")
    sys.path.insert(0, str(REPO / "mouse_embryo"))
    spec = importlib.util.spec_from_file_location("check24", REPO / "mouse_embryo" / "24_check_blockwise_equivalence.py")
    check24 = importlib.util.module_from_spec(spec); spec.loader.exec_module(check24)
    env = {"torch": torch.__version__, "cuda": torch.version.cuda, "device": torch.cuda.get_device_name(0),
           "python": platform.python_version(), "commit": git_commit()}
    skip = {"side", "order", "obs_name", "sample_id", "malignant"}
    for _, row in units(a).iterrows():
        u = str(row.pair_id); d = a.out / u; i = int(row["index"])
        if (d / "fit.json").exists():
            print("done", u, flush=True); continue
        if not (d / "coords.npz").exists():
            print("no coords", u, flush=True); continue
        t0 = time.time()
        z = np.load(d / "coords.npz")
        X, Y, scale = z["X"], z["Y"], float(z["scale"])
        rng = np.random.default_rng(); rng.bit_generator.state = json.loads(str(z["rng_state"]))
        cal, limit = calibrate(X, Y, scale, rng, i, a.fit_seed)
        rc = float(cal.rejection_cost); m = model(rc)
        cost = CoordinateCost(X.astype(np.float64), Y.astype(np.float64), scale)
        n, mm = cost.shape
        torch.cuda.reset_peak_memory_stats()
        block = m.fit_blockwise(cost)
        rec = {"unit": u, "manifest": str(a.manifest), "manifest_index": i, "config_id": CID, "source_cells": n, "target_cells": mm,
               "cost_scale": scale, "rejection_cost": rc, "calibration": cal_record(cal, limit),
               "coordinates": json.loads(str(z["record"])),
               "parameters": {"backbone": "uot", "variant": "exact (M4-E)", "epsilon": EPSILON, "lambda": LAMBDA, "acceptance": ACCEPT,
                              "tolerance": TOL, "rejection_budget": 0.95, "budget_enforced": False, "marginals": "uniform",
                              "cuda_dtype": "float64", "null_seeds": [a.fit_seed + i, a.fit_seed + i + 7], "dense_max_cells2": DENSE_MAX,
                              "cells": "every cell of both samples (no cap, no subsample)"},
               "blockwise": flags(block), "blockwise_peak_gpu_gib": round(torch.cuda.max_memory_allocated() / 2**30, 2), "env": env}
        primary = block
        if n * mm <= DENSE_MAX:
            C = cost.dense()
            torch.cuda.reset_peak_memory_stats()
            dense = m.fit(C)
            del C
            rec["dense"] = flags(dense); rec["dense_peak_gpu_gib"] = round(torch.cuda.max_memory_allocated() / 2**30, 2)
            cmp = check24.compare(dense, block)
            rec["criterion_a"] = {"problems": check24.criterion_a(cmp), **cmp}
            rec["dense_vs_blockwise"] = {**cmp, **coupling_compare(cost, block, dense),
                                         "criterion_a_problems_reported_not_enforced": check24.criterion_a(cmp)}
            rec["gates_from"] = "dense"
            primary = dense
        else:
            rec["gates_from"] = "blockwise (dense does not fit)"
            rec["blockwise_only_validation_basis"] = BLOCKWISE_ONLY_BASIS
        cells = pd.read_csv(d / "cells_meta.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
        src = cells[cells.side == "source"].reset_index(drop=True); tgt = cells[cells.side == "target"].reset_index(drop=True)
        assert len(src) == n and len(tgt) == mm
        if a.labels == "auto":   # every obs column with 2-200 distinct values over both sides (scoring / figure labels)
            labels = [c for c in cells.columns if c not in skip and 2 <= cells[c].nunique() <= 200]
        else:
            labels = [x for x in a.labels.split(",") if x]
        base = transport_reductions(cost, block, source_groups=np.zeros(n, int), n_source_groups=1, target_groups=np.zeros(mm, int),
                                    n_target_groups=1, source_points=np.zeros((n, 1)), target_points=np.zeros((mm, 1)), support="active")
        allm = transport_reductions(cost, block, source_groups=np.zeros(n, int), n_source_groups=1, target_groups=np.zeros(mm, int),
                                    n_target_groups=1, source_points=np.zeros((n, 1)), target_points=np.zeros((mm, 1)), support="all")
        for t, side in ((src, "source"), (tgt, "target")):
            for k, v in side_table(primary, side).items():
                t[k] = np.asarray(v)
            t["mass_active"] = base[f"{side}_mass"]; t["mass_all"] = allm[f"{side}_mass"]
        pd.concat([src, tgt], ignore_index=True).to_csv(d / "cells.tsv.gz", sep="\t", index=False)
        np.savez_compressed(d / "potentials.npz", log_u=block.log_u, log_v=block.log_v, source_weights=block.source_weights,
                            target_weights=block.target_weights, source_gate=block.source_gate, target_gate=block.target_gate,
                            primary_source_gate=primary.source_gate, primary_target_gate=primary.target_gate,
                            X=cost.source, Y=cost.target, scale=scale, epsilon=block.epsilon, rejection_cost=rc,
                            block_rows=block.block_rows, dtype=block.dtype)
        for lab in labels:
            if lab not in src or lab not in tgt:
                continue
            cats = sorted(set(src[lab]) | set(tgt[lab])); code = {c: k for k, c in enumerate(cats)}
            sg, tg = src[lab].map(code).to_numpy(), tgt[lab].map(code).to_numpy()
            red = {s: transport_reductions(cost, block, source_groups=sg, n_source_groups=len(cats), target_groups=tg,
                                           n_target_groups=len(cats), source_points=np.zeros((n, 1)), target_points=np.zeros((mm, 1)),
                                           support=s) for s in ("active", "all")}
            np.savez_compressed(d / f"partner_{lab}.npz", groups=np.array(cats),
                                **{f"{side}_{s}": red[s][f"{side}_partner_groups"].astype(np.float32)
                                   for side in ("source", "target") for s in ("active", "all")})
            fl = []
            for s in ("active", "all"):
                G = red[s]["group_mass"]; tot = G.sum()
                for p_ in range(len(cats)):
                    for q in range(len(cats)):
                        if G[p_, q] > 0:
                            fl.append({"support": s, "source_group": cats[p_], "target_group": cats[q], "mass": G[p_, q],
                                       "share_of_source_group_mass": G[p_, q] / G[p_].sum(), "share_of_total": G[p_, q] / tot})
            pd.DataFrame(fl).to_csv(d / f"flows_{lab}.tsv", sep="\t", index=False)
        rec["active_mass"] = float(base["source_mass"].sum()); rec["total_mass"] = float(allm["source_mass"].sum())
        rec["labels_reduced"] = [x for x in labels if x in src and x in tgt]
        rec["seconds"] = round(time.time() - t0, 1)
        (d / "fit.json").write_text(json.dumps(rec, indent=1, default=str))
        print(u, n, mm, "gates from", rec["gates_from"], "criterion A", rec.get("criterion_a", {}).get("problems", "n/a"),
              "rejected", round(float(np.mean(~primary.source_gate)), 3), round(float(np.mean(~primary.target_gate)), 3),
              rec["seconds"], "s", flush=True)
        del block, primary
        torch.cuda.empty_cache()


# ------------------------------------------------------------------------------------------------- summary, provenance
def stage_summary(a) -> None:
    rows = []
    for _, row in units(a).iterrows():
        u = str(row.pair_id); f = a.out / u / "fit.json"
        if not f.exists():
            rows.append({"unit": u, "status": "coords only" if (a.out / u / "coords.npz").exists() else "missing"}); continue
        r = json.loads(f.read_text()); p = r.get("dense") or r["blockwise"]; c = r["coordinates"]
        rows.append({"unit": u, "status": "done", "source_cells": r["source_cells"], "target_cells": r["target_cells"],
                     "gate_open": c["open"], "anchors": c["anchors"], "gates_from": r["gates_from"],
                     "criterion_a_problems": ("none" if not r["criterion_a"]["problems"] else "; ".join(r["criterion_a"]["problems"])) if "criterion_a" in r else "dense not run",
                     **({f"dvb_{k}": r["dense_vs_blockwise"][k] for k in (
                         "source_gate_differences", "target_gate_differences", "source_differing_max_abs_relative_margin",
                         "target_differing_max_abs_relative_margin", "objective_relative_difference",
                         "coupling_max_abs_difference", "coupling_max_entry_dense", "coupling_l1_difference_over_total_mass",
                         "source_marginal_max_abs_difference", "target_marginal_max_abs_difference")}
                        if "dense_vs_blockwise" in r else {}),
                     "global_fallback": c.get("global_fallback"),
                     "rejection_cost": r["rejection_cost"], "calibration_valid": r["calibration"].get("calibration_valid"),
                     "m4e_inference_valid": r["calibration"].get("m4e_inference_valid"),
                     "outer_converged": p["outer_converged"], "inner_converged": p["inner_converged"], "cycle": p["cycle"],
                     "source_rejected": p["source_rejected"], "target_rejected": p["target_rejected"],
                     "active_mass": r["active_mass"], "seconds": r["seconds"]})
    o = a.out / "summary"; o.mkdir(exist_ok=True)
    U = pd.DataFrame(rows); U.to_csv(o / "units.tsv", sep="\t", index=False)
    print(U.to_string(index=False))


def stage_provenance(a) -> None:
    """This runner against a config-selection row (cs_run.py, CPU NumPy solver) of the same unit and configuration: the
    weighted coordinates (sha), the gate decision and statistics, and the M4-E per-cell gates."""
    out = {}
    for u in a.only:
        d = a.out / u
        z = np.load(d / "coords.npz"); mine = json.loads(str(z["record"]))
        bench = json.loads((a.bench_row / "record.json").read_text())
        cmp = {"E_X_sha": [mine["E_X_sha"], bench["E_X_sha"]], "E_Y_sha": [mine["E_Y_sha"], bench["E_Y_sha"]],
               "open": [mine["open"], bench["open"]], "anchors": [mine["anchors"], bench["anchors"]],
               "ref_min": [mine["ref_min"], bench["ref_min"]], "dis_min": [mine["dis_min"], bench["dis_min"]],
               "disp_norm_median": [mine["disp_norm_median"], bench["disp_norm_median"]]}
        cells = pd.read_csv(d / "cells.tsv.gz", sep="\t", usecols=["side", "obs_name", "retained", "relative_rejection_margin"])
        prod = pd.read_csv(a.bench_row / "cell_confidence.csv.gz", usecols=["method", "side", "observation_id", "rejected"])
        prod = prod[prod.method == "M4-E"]
        j = cells.merge(prod, left_on=["side", "obs_name"], right_on=["side", "observation_id"], how="inner")
        differ = j.retained.astype(str).str.lower().eq("true") == j.rejected.astype(str).str.lower().eq("true")
        for side in ("source", "target"):
            ms = (j.side == side).to_numpy()
            cmp[f"{side}_gate_differences"] = int(differ[ms].sum()); cmp[f"{side}_cells"] = int(ms.sum())
        for k in ("obs", "ref", "dis", "score"):
            for o_ in ("gate_forward", "gate_swapped"):
                cmp[f"{o_}_{k}_abs_difference"] = abs(mine[o_][k] - bench[o_][k])
        cmp.update({"cells": len(cells), "matched": len(j), "gate_differences": int(differ.sum()),
                    "max_abs_relative_margin_of_differences": float(j.relative_rejection_margin[differ].abs().max()) if differ.any() else 0.0,
                    "coordinates_identical": mine["E_X_sha"] == bench["E_X_sha"] and mine["E_Y_sha"] == bench["E_Y_sha"],
                    "gate_decision_identical": mine["open"] == bench["open"]})
        out[u] = cmp
        print(u, json.dumps(cmp, default=float), flush=True)
    (a.out / "PROVENANCE.json").write_text(json.dumps(out, indent=1, default=float))


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("coords", "fit", "summary", "provenance"))
    p.add_argument("--manifest", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", nargs="*")
    p.add_argument("--labels", default="auto", help="comma-separated obs columns for group flows, or auto (fit stage)")
    p.add_argument("--pca-seed-base", type=int, default=20261112, help="application production; Splatter benchmark 20260925")
    p.add_argument("--fit-seed", type=int, default=20260831, help="application production; Splatter benchmark 20260925")
    p.add_argument("--shard", type=int, default=0)
    p.add_argument("--nshards", type=int, default=1)
    p.add_argument("--bench-row", type=Path)
    a = p.parse_args()
    {"coords": stage_coords, "fit": stage_fit, "summary": stage_summary, "provenance": stage_provenance}[a.stage](a)


if __name__ == "__main__":
    main()

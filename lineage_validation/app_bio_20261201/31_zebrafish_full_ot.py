"""Full-cell zebrafish ConfidenceOT-UOT production run (user 2026-12-16), on TACC: OT, per-cell records, reductions, QC.

Units: the 8 treatment units of 06_prepare_tacc.py --dataset zebrafish --cap 0 --zebrafish-units treatment. They are the
time steps of untreated, morphine and morphine + IWR-1, each from the one uninjured Ctrl, never two treatments in one
unit. Every author cell; no priority or subsampling.

Configurations, both on all 8 units, reported separately (neither is chosen by its result):
  l5best  ranknm256-midrank|none|scale|cos|pca50   primary (Splatter N = 5,000 L5 best)
  logcpm  logcpm|none|noscale|sqeuc|pca30           sensitivity (the production comparison arm)
Coordinates follow realdata_benchmark/v3_grid/v3_common.representations for one configuration:
  encoding (factorial_common.encode_sides)
  -> rb_common.pca_coordinates (2,000 genes, scaling if asked, PCA seed 20261112 + manifest index)
  -> unit rows for cos only
  -> within_side_split + mnncovlocal correction (run_local_benchmark.correct)
  -> the cost of 02_run_pair / otdb_common.cost_matrix: unit rows again for cos, the generator 20260831 + index * 104729 (02_run_pair's default seed, as production),
     median-pair scale, squared Euclidean / scale.
Calibration and fit: otdb_common.confidenceot_fit's settings, on cuda, float64.
  - within-side split null, min(2,000, N, M) cells per side, 5 + 5 replicates, acceptance 0.99
  - KL-UOT backbone, M4-E, epsilon 0.1, lambda 1, budgets 0.95 not enforced, tolerance 1e-4, uniform marginals
Solver (job 1240893 verified both):
  - every unit is fitted blockwise (fit_blockwise), which keeps the dual potentials;
  - where N x M <= 1.25e9 the dense solver (fit on CoordinateCost.dense()) is fitted as well, and the two must meet
    criterion A of mouse_embryo/24_check_blockwise_equivalence.py on that unit;
  - the gates reported are the dense ones where dense ran, otherwise the blockwise ones (identical under criterion A);
  - every reduction comes from the potentials (confidenceot.blockwise.transport_reductions), one definition for both
    configurations.

Stages:
    python 31_zebrafish_full_ot.py coords  --root R --out O   (production env, CPU torch: coordinates + cell tables)
    python 31_zebrafish_full_ot.py fit     --root R --out O   (CUDA env: calibration, fits, per-unit outputs)
    python 31_zebrafish_full_ot.py summary --root R --out O   (any env: QC across units and configurations)
    provenance check first (job step 0): coords + fit + provenance with --root <production sciplex2 root> --only
    sciPlex2_Nutlin_0_to_100uM --prod-rows <its ot_20261123/rows>: this script's gates against the production gates.
A finished (configuration, unit) with fit.json is skipped, so a rerun resumes.

Outputs per O/<config>/<unit>/:
  cells.tsv.gz             one row per cell in solver order:
                           - side, order, obs_name, Cell, heart, time, morphine, inhib, AV, Cell_type, tree_leaf;
                           - retained, raw_retained, score, decision_cost, signed / relative margin, gate_coefficient,
                             budget_overridden;
                           - transported mass on the retained block (mass_active) and over all entries (mass_all).
  potentials.npz           log_u, log_v, weights (marginals), gates, the float64 coordinates of the cost, cost scale,
                           epsilon, rejection cost, block rows, dtype: enough to rebuild the coupling
                           (blockwise.materialize_coupling or transport_reductions).
  partner_types.npz        per cell, its coupling mass to each cell type of the other side (active and all supports).
  flows.tsv                cell-type x cell-type coupling mass, active and all supports.
  celltype_rejection.tsv   per side and cell type: cells, rejected, rejected / retained fraction, share of side cells and
                           of side rejected cells, share of the retained block's mass.
  heart_rejection.tsv      the same per heart (library), and per heart x cell type.
  fit.json                 every parameter, calibration record, solver, convergence, criterion A, timings, environment.
O/summary/ (stage summary): units.tsv, config_agreement.tsv, celltype_both_configs.tsv, heart_both_configs.tsv,
SUMMARY.md.
"""
from __future__ import annotations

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

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

CONFIGS = {
    "l5best": dict(id="ranknm256-midrank|none|scale|cos|pca50", want={"encoding": "ranknm", "K": 256, "tie": "midrank"},
                   scale=True, n_pcs=50, cos=True, role="primary"),
    "logcpm": dict(id="logcpm|none|noscale|sqeuc|pca30", want={"encoding": "logcpm"}, scale=False, n_pcs=30, cos=False,
                   role="sensitivity"),
}
# 02_run_pair.py's default --seed, which the application production rows used (run.json "seed" = 20260831 + manifest
# index): the cost-scale generator (seed + index * 104729) and the two null seeds (seed + index, + 7). otdb_common.FIT_SEED
# (20260925) is the Splatter benchmark's seed and is NOT the application production's.
FIT_SEED = 20260831
DENSE_MAX = 1.25e9  # cells^2; job 1240893: 1.21e9 fit in 84 GiB, 2.0e9 did not fit
META = ["Cell", "orig.ident", "time", "morphine", "inhib", "AV", "Cell_type", "tree_leaf"]


def git_commit() -> str:
    try:
        return subprocess.run(["git", "-C", str(bc.REPO), "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception:
        return ""


# ------------------------------------------------------------------------------------------------------------ coords
def coordinates(S, T, index: int, cfg: dict):
    """One configuration of v3_common.representations, then otdb_common.cost_matrix's cost steps."""
    import scipy.sparse as sp
    import factorial_common as fc
    import rb_common as rb
    import run_local_benchmark as lb
    import otdb_common as oc
    from confidenceot import median_pair_scale
    from confidenceot.preprocessing import unit_rows
    spec = next(s for s in fc.grid() if s["ds"] == "none" and all(s.get(k) == v for k, v in cfg["want"].items()))
    se, te, _, _ = fc.encode_sides(spec, S, T)
    joint = sp.vstack([sp.csr_matrix(se.X), sp.csr_matrix(te.X)], format="csr"); n = se.n_obs
    P, _ = rb.pca_coordinates(joint, fc.N_HVG, cfg["n_pcs"], cfg["scale"], False, bc.SEED_BASE + index)
    C = unit_rows(P) if cfg["cos"] else P
    lb._LAST.clear()
    X, Y = lb.correct(C[:n], C[n:], "mnncovlocal")
    diag = {k: (v.item() if hasattr(v, "item") else v) for k, v in lb._LAST.items() if not k.startswith("_")}
    X = np.asarray(X, np.float32); Y = np.asarray(Y, np.float32)
    if cfg["cos"]:
        X, Y = unit_rows(X), unit_rows(Y)
    rng = np.random.default_rng(FIT_SEED + index * 104729)
    scale = float(median_pair_scale(X, Y, rng=rng))
    return X, Y, scale, rng, diag


def stage_coords(a) -> None:
    import anndata as ad
    man = pd.read_csv(a.root / "manifest.csv")
    for i in range(len(man)):
        row = man.iloc[i]; u = str(row.pair_id)
        if a.only and u not in a.only:
            continue
        S, T = ad.read_h5ad(row.source_h5ad), ad.read_h5ad(row.target_h5ad)
        cells = pd.concat([pd.DataFrame({"side": side, "order": np.arange(A.n_obs), "obs_name": A.obs_names.astype(str),
                                         **{c: (A.obs[c].astype(str).to_numpy() if c in A.obs else np.full(A.n_obs, "NA"))
                                            for c in META}})
                           for side, A in (("source", S), ("target", T))], ignore_index=True)
        for key, cfg in CONFIGS.items():
            d = a.out / key / u; d.mkdir(parents=True, exist_ok=True)
            if (d / "coords.npz").exists():
                continue
            t0 = time.time()
            X, Y, scale, rng, diag = coordinates(S, T, i, cfg)
            cells.to_csv(d / "cells_meta.tsv.gz", sep="\t", index=False)
            np.savez(d / "coords.npz", X=X, Y=Y, scale=scale, rng_state=json.dumps(rng.bit_generator.state),
                     correction=json.dumps(diag, default=str), index=i)
            print(key, u, X.shape, Y.shape, round(scale, 6), round(time.time() - t0, 1), "s", flush=True)


# --------------------------------------------------------------------------------------------------------------- fit
def calibrate(X, Y, scale, rng, index: int):
    import otdb_common as oc
    from confidenceot import calibrate_confidence_cost, within_side_null_costs
    limit = min(2000, len(X), len(Y))
    si = np.sort(rng.choice(len(X), limit, replace=False)); ti = np.sort(rng.choice(len(Y), limit, replace=False))
    sn = within_side_null_costs(X[si], observed_scale=scale, seed=FIT_SEED + index, n_replicates=10)
    tn = within_side_null_costs(Y[ti], observed_scale=scale, seed=FIT_SEED + index + 7, n_replicates=10)
    return calibrate_confidence_cost(sn[:5] + tn[:5], sn[5:] + tn[5:], backbone="uot", epsilon=oc.EPSILON, lambda_a=oc.LAMBDA,
                                     lambda_b=oc.LAMBDA, null_semantics="within_side_split", within_side_acceptance_minimum=oc.ACCEPT,
                                     source_rejection_budget=0.95, target_rejection_budget=0.95, tolerance=oc.TOL, grid_size=5,
                                     device="cuda", workers=1, fallback_to_cpu=False), limit


def model(rejection_cost: float):
    import otdb_common as oc
    from confidenceot import ConfidenceOT
    return ConfidenceOT(backbone="uot", variant="exact", rejection_cost=rejection_cost, epsilon=oc.EPSILON, lambda_a=oc.LAMBDA,
                        lambda_b=oc.LAMBDA, source_rejection_budget=0.95, target_rejection_budget=0.95,
                        enforce_rejection_budget=False, tolerance=oc.TOL, device="cuda", cuda_dtype="float64")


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
            "source_rejected": float(np.mean(~res.source_gate)), "target_rejected": float(np.mean(~res.target_gate)),
            "source_bounds_active": list(res.source_bounds_active), "target_bounds_active": list(res.target_bounds_active)}


def side_table(res, side: str) -> dict:
    conf = getattr(res, f"{side}_confidence")
    return {"retained": getattr(res, f"{side}_gate"), "raw_retained": getattr(res, f"{side}_raw_gate"),
            "score": getattr(res, f"{side}_score"), "decision_cost": conf.decision_cost,
            "signed_rejection_margin": conf.signed_rejection_margin, "relative_rejection_margin": conf.relative_rejection_margin,
            "gate_coefficient": conf.gate_coefficient, "budget_overridden": conf.budget_overridden}


def rejection_tables(cells: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows, hearts = [], []
    for side, t in cells.groupby("side", sort=False):
        rej = ~t.retained.astype(bool); n_rej = int(rej.sum()); act = t.mass_active.sum()
        for ct, g in t.groupby("Cell_type"):
            r = ~g.retained.astype(bool)
            rows.append({"side": side, "cell_type": ct, "cells": len(g), "rejected": int(r.sum()), "rejected_fraction": float(r.mean()),
                         "retained_fraction": float(1 - r.mean()), "share_of_side_cells": len(g) / len(t),
                         "share_of_side_rejected": (int(r.sum()) / n_rej) if n_rej else np.nan,
                         "share_of_retained_block_mass": float(g.mass_active.sum() / act) if act > 0 else np.nan})
        for (h, ct), g in t.groupby(["orig.ident", "Cell_type"]):
            r = ~g.retained.astype(bool)
            hearts.append({"side": side, "heart": h, "cell_type": ct, "cells": len(g), "rejected": int(r.sum()), "rejected_fraction": float(r.mean())})
        for h, g in t.groupby("orig.ident"):
            r = ~g.retained.astype(bool)
            hearts.append({"side": side, "heart": h, "cell_type": "ALL", "cells": len(g), "rejected": int(r.sum()), "rejected_fraction": float(r.mean())})
    return pd.DataFrame(rows), pd.DataFrame(hearts)


def stage_fit(a) -> None:
    import torch
    from confidenceot.blockwise import CoordinateCost, transport_reductions
    if not torch.cuda.is_available():
        raise SystemExit("no CUDA device")
    spec = importlib.util.spec_from_file_location("check24", bc.REPO / "mouse_embryo" / "24_check_blockwise_equivalence.py")
    sys.path.insert(0, str(bc.REPO / "mouse_embryo"))
    check24 = importlib.util.module_from_spec(spec); spec.loader.exec_module(check24)
    import otdb_common as oc
    env = {"torch": torch.__version__, "cuda": torch.version.cuda, "device": torch.cuda.get_device_name(0),
           "python": platform.python_version(), "commit": git_commit()}
    man = pd.read_csv(a.root / "manifest.csv")
    for key, cfg in CONFIGS.items():
        for i in range(len(man)):
            u = str(man.pair_id.iloc[i]); d = a.out / key / u
            if a.only and u not in a.only:
                continue
            if (d / "fit.json").exists():
                print("done", key, u, flush=True); continue
            t0 = time.time()
            z = np.load(d / "coords.npz")
            X, Y, scale = z["X"], z["Y"], float(z["scale"])
            rng = np.random.default_rng(); rng.bit_generator.state = json.loads(str(z["rng_state"]))
            cal, limit = calibrate(X, Y, scale, rng, i)
            rc = float(cal.rejection_cost); m = model(rc)
            cost = CoordinateCost(X.astype(np.float64), Y.astype(np.float64), scale)
            n, mm = cost.shape
            torch.cuda.reset_peak_memory_stats()
            block = m.fit_blockwise(cost)
            rec = {"unit": u, "config": key, "config_id": cfg["id"], "role": cfg["role"], "manifest_index": i,
                   "source_cells": n, "target_cells": mm, "cost_scale": scale, "rejection_cost": rc,
                   "calibration": cal_record(cal, limit), "correction": json.loads(str(z["correction"])),
                   "parameters": {"backbone": "uot", "variant": "exact (M4-E)", "epsilon": oc.EPSILON, "lambda": oc.LAMBDA,
                                  "acceptance": oc.ACCEPT, "tolerance": oc.TOL, "rejection_budget": 0.95, "budget_enforced": False,
                                  "marginals": "uniform", "cuda_dtype": "float64", "pca_seed": bc.SEED_BASE + i,
                                  "cost_generator_seed": FIT_SEED + i * 104729, "null_seeds": [FIT_SEED + i, FIT_SEED + i + 7],
                                  "dense_max_cells2": DENSE_MAX},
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
                rec["gates_from"] = "dense"
                primary = dense
            else:
                rec["gates_from"] = "blockwise (dense does not fit)"
            cells = pd.read_csv(d / "cells_meta.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
            cats = sorted(set(cells.Cell_type))
            code = {c: k for k, c in enumerate(cats)}
            src = cells[cells.side == "source"].reset_index(drop=True); tgt = cells[cells.side == "target"].reset_index(drop=True)
            assert len(src) == n and len(tgt) == mm
            sg, tg = src.Cell_type.map(code).to_numpy(), tgt.Cell_type.map(code).to_numpy()
            red = {}
            for support in ("active", "all"):
                red[support] = transport_reductions(cost, block, source_groups=sg, n_source_groups=len(cats), target_groups=tg,
                                                    n_target_groups=len(cats), source_points=np.zeros((n, 1)),
                                                    target_points=np.zeros((mm, 1)), support=support)
            for t, side in ((src, "source"), (tgt, "target")):
                for k, v in side_table(primary, side).items():
                    t[k] = np.asarray(v)
                t["mass_active"] = red["active"][f"{side}_mass"]; t["mass_all"] = red["all"][f"{side}_mass"]
            out_cells = pd.concat([src, tgt], ignore_index=True)
            out_cells.to_csv(d / "cells.tsv.gz", sep="\t", index=False)
            np.savez_compressed(d / "potentials.npz", log_u=block.log_u, log_v=block.log_v, source_weights=block.source_weights,
                                target_weights=block.target_weights, source_gate=block.source_gate, target_gate=block.target_gate,
                                X=cost.source, Y=cost.target, scale=scale, epsilon=block.epsilon, rejection_cost=rc,
                                block_rows=block.block_rows, dtype=block.dtype)
            np.savez_compressed(d / "partner_types.npz", cell_types=np.array(cats),
                                **{f"{side}_{support}": red[support][f"{side}_partner_groups"].astype(np.float32)
                                   for side in ("source", "target") for support in ("active", "all")})
            flows = []
            for support in ("active", "all"):
                G = red[support]["group_mass"]; tot = G.sum()
                for p_ in range(len(cats)):
                    for q in range(len(cats)):
                        if G[p_, q] > 0:
                            flows.append({"support": support, "source_type": cats[p_], "target_type": cats[q], "mass": G[p_, q],
                                          "share_of_source_type_mass": G[p_, q] / G[p_].sum(), "share_of_total": G[p_, q] / tot})
            pd.DataFrame(flows).to_csv(d / "flows.tsv", sep="\t", index=False)
            ct, hearts = rejection_tables(out_cells)
            ct.to_csv(d / "celltype_rejection.tsv", sep="\t", index=False); hearts.to_csv(d / "heart_rejection.tsv", sep="\t", index=False)
            rec["active_mass"] = float(red["active"]["source_mass"].sum()); rec["total_mass"] = float(red["all"]["source_mass"].sum())
            rec["seconds"] = round(time.time() - t0, 1)
            (d / "fit.json").write_text(json.dumps(rec, indent=1, default=str))
            print(key, u, n, mm, "gates from", rec["gates_from"], "criterion A",
                  rec.get("criterion_a", {}).get("problems", "n/a"), "rejected", round(rec["blockwise"]["source_rejected"], 3),
                  round(rec["blockwise"]["target_rejected"], 3), rec["seconds"], "s", flush=True)
            del block, primary, red
            torch.cuda.empty_cache()


# ----------------------------------------------------------------------------------------------------------- summary
def md(df: pd.DataFrame) -> str:
    try:
        return df.to_markdown(index=False)
    except ImportError:  # tabulate missing
        return "```\n" + df.to_string(index=False) + "\n```"


def stage_summary(a) -> None:
    from scipy.stats import spearmanr
    man = pd.read_csv(a.root / "manifest.csv"); out = a.out / "summary"; out.mkdir(exist_ok=True)
    units, agree, ct_all, heart_all = [], [], [], []
    for u in man.pair_id.astype(str):
        cells = {}
        for key in CONFIGS:
            d = a.out / key / u
            if not (d / "fit.json").exists():
                units.append({"unit": u, "config": key, "status": "missing"}); continue
            r = json.loads((d / "fit.json").read_text()); p = r.get("dense") or r["blockwise"]
            units.append({"unit": u, "config": key, "status": "done", "source_cells": r["source_cells"], "target_cells": r["target_cells"],
                          "gates_from": r["gates_from"], "rejection_cost": r["rejection_cost"],
                          "calibration_valid": r["calibration"].get("calibration_valid"),
                          "m4e_inference_valid": r["calibration"].get("m4e_inference_valid"),
                          "selection_status": r["calibration"].get("selection_status"),
                          "outer_converged": p["outer_converged"], "inner_converged": p["inner_converged"], "cycle": p["cycle"],
                          "outer_iterations": p["outer_iterations"], "source_rejected": p["source_rejected"], "target_rejected": p["target_rejected"],
                          "criterion_a": ("PASS" if not r["criterion_a"]["problems"] else "; ".join(r["criterion_a"]["problems"])) if "criterion_a" in r else "dense not run",
                          "active_mass": r["active_mass"], "seconds": r["seconds"]})
            cells[key] = pd.read_csv(d / "cells.tsv.gz", sep="\t", usecols=["side", "order", "Cell_type", "orig.ident", "retained"])
            c = pd.read_csv(d / "celltype_rejection.tsv", sep="\t"); c.insert(0, "config", key); c.insert(0, "unit", u); ct_all.append(c)
            h = pd.read_csv(d / "heart_rejection.tsv", sep="\t"); h = h[h.cell_type == "ALL"]; h.insert(0, "config", key); h.insert(0, "unit", u); heart_all.append(h)
        if len(cells) == 2:
            A, B = cells["l5best"], cells["logcpm"]
            assert (A.side.to_numpy() == B.side.to_numpy()).all() and (A.order.to_numpy() == B.order.to_numpy()).all()
            for side in ("source", "target"):
                m_ = (A.side == side).to_numpy(); ra, rb_ = ~A.retained[m_].astype(bool).to_numpy(), ~B.retained[m_].astype(bool).to_numpy()
                ca = pd.DataFrame({"t": A.Cell_type[m_].to_numpy(), "a": ra, "b": rb_}).groupby("t")[["a", "b"]].mean()
                rho = spearmanr(ca.a, ca.b).correlation if len(ca) > 2 and ca.a.nunique() > 1 and ca.b.nunique() > 1 else np.nan
                agree.append({"unit": u, "side": side, "cells": int(m_.sum()), "gate_agreement": float((ra == rb_).mean()),
                              "rejected_both": int((ra & rb_).sum()), "rejected_l5best_only": int((ra & ~rb_).sum()),
                              "rejected_logcpm_only": int((~ra & rb_).sum()), "retained_both": int((~ra & ~rb_).sum()),
                              "rejected_fraction_l5best": float(ra.mean()), "rejected_fraction_logcpm": float(rb_.mean()),
                              "celltype_rejection_spearman": rho, "cell_types": len(ca)})
    U = pd.DataFrame(units); U.to_csv(out / "units.tsv", sep="\t", index=False)
    G = pd.DataFrame(agree); G.to_csv(out / "config_agreement.tsv", sep="\t", index=False)
    CT = pd.concat(ct_all, ignore_index=True) if ct_all else pd.DataFrame()
    HT = pd.concat(heart_all, ignore_index=True) if heart_all else pd.DataFrame()
    if len(CT):
        CT.pivot_table(index=["unit", "side", "cell_type", "cells"], columns="config", values="rejected_fraction").reset_index() \
          .to_csv(out / "celltype_both_configs.tsv", sep="\t", index=False)
    if len(HT):
        HT.pivot_table(index=["unit", "side", "heart", "cells"], columns="config", values="rejected_fraction").reset_index() \
          .to_csv(out / "heart_both_configs.tsv", sep="\t", index=False)
    lines = ["# Zebrafish full-cell ConfidenceOT-UOT: production QC", "",
             "Generated by 31_zebrafish_full_ot.py summary. l5best = primary, logcpm = sensitivity; reported separately.", "",
             "## Units and fits", "", md(U) if len(U) else "(none)", "",
             "## Agreement between the two configurations (same cells, same order)", "", md(G) if len(G) else "(none)", ""]
    if len(HT):
        hr = HT.groupby(["unit", "config", "side"]).rejected_fraction.agg(["min", "max", "count"]).reset_index()
        lines += ["## Rejected fraction across hearts within one side (min / max over hearts)", "", md(hr), ""]
    (out / "SUMMARY.md").write_text("\n".join(lines))
    print("\n".join(lines))


PROD_CFG = {"l5best": "ranknm256-midrank__none/ranknm256-midrank__none__scale__cos__pca50",
            "logcpm": "logcpm__none/logcpm__none__noscale__sqeuc__pca30"}


def stage_provenance(a) -> None:
    """This script's gates against the production v3 worker's M4-E gates on the same unit, cells and manifest index
    (--root = the production dataset root, --prod-rows = its ot_20261123/rows). Production fitted with the NumPy CPU
    solver on a float32-coordinate cost; here torch float64 on cuda, so a gate may differ only at the decision boundary."""
    out = {}
    for key in CONFIGS:
        for u in a.only:
            pf = a.prod_rows / u / PROD_CFG[key] / "cell_confidence.csv.gz"
            if not pf.exists():
                out[f"{key}/{u}"] = {"error": f"no production file {pf}"}; print(key, u, "no production file", flush=True); continue
            mine = pd.read_csv(a.out / key / u / "cells.tsv.gz", sep="\t", usecols=["side", "obs_name", "retained", "relative_rejection_margin"])
            prod = pd.read_csv(pf, usecols=["method", "side", "observation_id", "rejected"])
            prod = prod[prod.method == "M4-E"]
            j = mine.merge(prod, left_on=["side", "obs_name"], right_on=["side", "observation_id"], how="outer", indicator=True)
            both = j[j._merge == "both"]
            differ = both.retained.astype(bool) == both.rejected.astype(bool)
            out[f"{key}/{u}"] = {"cells_here": len(mine), "cells_production": len(prod), "matched": len(both),
                                 "gate_differences": int(differ.sum()),
                                 "max_abs_relative_margin_of_differences": float(both.relative_rejection_margin[differ].abs().max()) if differ.any() else 0.0,
                                 "rejected_here": float((~mine.retained.astype(bool)).mean()), "rejected_production": float(prod.rejected.astype(bool).mean())}
            print(key, u, out[f"{key}/{u}"], flush=True)
    (a.out / "PROVENANCE.json").write_text(json.dumps(out, indent=1))


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("coords", "fit", "summary", "provenance"))
    p.add_argument("--root", type=Path, required=True, help="full-cell zebrafish inputs (manifest.csv)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", nargs="*", default=[], help="unit ids to run (default: every unit of the manifest)")
    p.add_argument("--prod-rows", type=Path, help="provenance: the production ot_20261123/rows directory")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    {"coords": stage_coords, "fit": stage_fit, "summary": stage_summary, "provenance": stage_provenance}[a.stage](a)


if __name__ == "__main__":
    main()

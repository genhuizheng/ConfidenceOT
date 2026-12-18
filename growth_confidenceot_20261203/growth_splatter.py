"""Growth-aware ConfidenceOT on Splatter L4 / L5 (user 2026-12-18): exploratory, strictly scoped.

Scope: L4_batch_perturb and L5_batch_perturb_imbalance x population_lost / population_emerged x rep 1-3 x the two
representations (C1 ranknm256-midrank|none|scale|cos|pca50, base ranknm256-production|none|noscale|cos|pca30) = 24 units.

Fixed: data, preprocessing, seeds, the production MNN decision and correction (run_local_benchmark.correct on the
recomputed frozen coordinates), the production cost (cosine, divided by the grid row's recorded cost_scale), the
production rejection cost c (grid run.json, frozen calibration; as growth_confidenceot DESIGN.md A / B), and the
production M4-E model (exact, uot, eps 0.1, lambda 1 / 1, tolerance 1e-4, budgets 0.95, no bounds, budget not enforced).

Which approach can run here without oracle information:
  - Splatter has no proliferation / apoptosis genes (synthetic Gene1..Gene10000), so the signature growth g that A, C and
    D need does not exist; truth groups / proportions / labels are not allowed as a source of g. With no information,
    g0 = 1 for every source cell, and then A == baseline and C == baseline gates by construction (not run).
  - B (fit_B, WOT growth iterations, rounds 2, shrink 1, unchanged from growth_confidenceot.py) learns g from the
    fitted row mass of retained source cells only, starting from g0 = 1: label-free. This is the one arm run.
Every unit first refits the baseline and asserts its gates equal the grid's production M4-E gates.

Readout (the protocol's, same formulas as run_local_benchmark.score; CMR as mass_recovery with A_g = n_g/n,
B_g = m_g/m, unchanged denominators): per side precision / recall / F1 / FRR, asserted and false-asserted mass, CMR;
per group rejected fraction (evaluation only); B's learned g summarised per source group (evaluation only).

    python growth_splatter.py run --procs 24 --threads 4
"""
from __future__ import annotations

import argparse
import os
import sys

THREADS = "4"
for _i, _a in enumerate(sys.argv):
    if _a == "--threads" and _i + 1 < len(sys.argv):
        THREADS = sys.argv[_i + 1]
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = THREADS
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import json
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gate_diag as gd  # noqa: E402

ROOT = Path("/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/gate_diagnosis_20261218")
GRID = "/scratch/10119/ghzheng/OT_project/v3_grid_20261104/splatter/rows"
LEVELS = ("L4_batch_perturb", "L5_batch_perturb_imbalance")
BCS = ("population_lost", "population_emerged")
B_ROUNDS, B_SHRINK = 2, 1.0


def score(src_keep, tgt_keep, P, gS, gT, posS, posT) -> dict:
    from mass_recovery import group_mass_matrix, recovery_from_group_mass
    keep = np.outer(src_keep, tgt_keep); diff = gS[:, None] != gT[None, :]
    blk = P * keep
    out = {"asserted_mass": float(blk.sum()), "false_asserted_mass": float((blk * diff).sum()),
           "transported_mass": float(P.sum())}
    out["false_asserted_share"] = out["false_asserted_mass"] / out["asserted_mass"] if out["asserted_mass"] > 0 else np.nan
    M = group_mass_matrix(blk, gS, gT)
    A = pd.Series(1.0 / len(gS), index=range(len(gS))).groupby(gS).sum()
    B = pd.Series(1.0 / len(gT), index=range(len(gT))).groupby(gT).sum()
    out["cmr"], _ = recovery_from_group_mass(M, A, B)
    for side, keep_, pos, g in (("source", src_keep, posS, gS), ("target", tgt_keep, posT, gT)):
        rej = ~keep_
        tp, fp, fn = int((rej & pos).sum()), int((rej & ~pos).sum()), int((~rej & pos).sum())
        prec = tp / (tp + fp) if tp + fp else np.nan
        rec = tp / (tp + fn) if pos.any() else np.nan
        f1 = np.nan if not pos.any() else (0.0 if tp == 0 else 2 * prec * rec / (prec + rec))
        out |= {f"{side}_{k}": v for k, v in {"cells": len(rej), "to_reject": int(pos.sum()), "rejected": int(rej.sum()),
                                              "TP": tp, "FP": fp, "FN": fn, "precision": prec, "recall": rec, "f1": f1,
                                              "frr": fp / int((~pos).sum()) if (~pos).any() else np.nan}.items()}
        for grp in np.unique(g):
            out[f"{side}_rejfrac_{grp}"] = float(rej[g == grp].mean())
    return out


def run_unit(row: dict) -> None:
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    import anndata as ad
    import v3_common as v3
    from confidenceot import ConfidenceOT
    from confidenceot.preprocessing import squared_euclidean, unit_rows
    import growth_confidenceot as G
    lb = v3.lb
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == row["pair_id"]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    X, Y, cos = gd.coordinates(row["config_id"], S, T, 20260925 + i, v3)
    Xc, Yc, dprod = gd.prod_correct(lb, X, Y)
    grid = Path(row["grid"]); rj = json.loads((grid / "run.json").read_text())
    c = float(rj["rejection_cost"]); scale = float(rj["cost_scale"])
    a = np.asarray(Xc, np.float32).astype(np.float64); b = np.asarray(Yc, np.float32).astype(np.float64)
    if cos:
        a, b = unit_rows(a), unit_rows(b)
    C = squared_euclidean(a, b) / scale
    f = grid / "cell_confidence.csv"
    cells = pd.read_csv(f if f.exists() else grid / "cell_confidence.csv.gz")
    cc = cells[cells.method == "M4-E"]
    sc, tc = cc[cc.side == "source"], cc[cc.side == "target"]
    assert list(sc.observation_id) == list(S.obs_names) and list(tc.observation_id) == list(T.obs_names)
    grid_s, grid_t = sc.retained.to_numpy(bool), tc.retained.to_numpy(bool)
    tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
    sS = tr.loc[[("source", x) for x in S.obs_names]]; sT = tr.loc[[("target", x) for x in T.obs_names]]
    gS, gT = sS.group.astype(str).to_numpy(), sT.group.astype(str).to_numpy()
    posS = sS.should_reject.astype(str).str.lower().isin(["true", "1"]).to_numpy()
    posT = sT.should_reject.astype(str).str.lower().isin(["true", "1"]).to_numpy()
    model = ConfidenceOT(backbone="uot", variant="exact", rejection_cost=c, epsilon=0.1, lambda_a=1.0, lambda_b=1.0,
                         source_rejection_budget=0.95, target_rejection_budget=0.95, enforce_rejection_budget=False,
                         source_rejection_bounds=None, target_rejection_bounds=None, tolerance=1e-4, device="cpu")
    rec = {k: row[k] for k in ("level", "replicate", "bc", "config_id", "pair_id")} | {
        "rejection_cost": c, "cost_scale": scale, "mnn_weight": float(dprod.get("mnncred_weight", np.nan)),
        "cost_median_rel_err": abs(float(np.median(C)) - rj["cost_median"]) / rj["cost_median"],
        "cost_max_rel_err": abs(float(C.max()) - rj["cost_max"]) / rj["cost_max"]}
    base = model.fit(C)
    rec["baseline_source_gate_equal_grid"] = int((base.source_gate == grid_s).sum())
    rec["baseline_target_gate_equal_grid"] = int((base.target_gate == grid_t).sum())
    rec["baseline_reproduces_grid"] = bool(np.array_equal(base.source_gate, grid_s) and np.array_equal(base.target_gate, grid_t))
    rows = [{"arm": "baseline"} | score(base.source_gate, base.target_gate, base.coupling, gS, gT, posS, posT)]
    fb = G.fit_B(model, C, np.ones(len(S)), rounds=B_ROUNDS, shrink=B_SHRINK)
    rows.append({"arm": "B_g0uniform"} | score(fb.source_gate, fb.target_gate, fb.coupling, gS, gT, posS, posT))
    # learned growth, per source group (evaluation only) and its label-free summary
    rec["B_g_by_source_group"] = [pd.Series(h).groupby(gS).mean().to_dict() for h in fb.history]
    rec["B_g_quantiles"] = [np.quantile(h, [0.01, 0.1, 0.5, 0.9, 0.99]).tolist() for h in fb.history]
    keys = {k: rec[k] for k in ("level", "replicate", "bc", "config_id")}
    pd.DataFrame([keys | x for x in rows]).to_csv(out / "score.tsv", sep="\t", index=False)
    np.savez_compressed(out / "gates.npz", base_s=base.source_gate, base_t=base.target_gate, B_s=fb.source_gate, B_t=fb.target_gate,
                        B_g=fb.source_growth)
    rec["seconds"] = round(time.perf_counter() - t0, 1)
    (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text("")


def worklist() -> list[dict]:
    rows = []
    for level in LEVELS:
        for rep in (1, 2, 3):
            man = f"{gd.L5_ROOT}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(man)
            for i, pid in enumerate(m.pair_id):
                bc = next((x for x in BCS if str(pid).endswith(x)), None)
                if bc is None:
                    continue
                for cid in gd.CONFIGS:
                    enc = cid.split("|")[0]; cd = cid.replace("|", "__")
                    rows.append({"level": level, "replicate": rep, "bc": bc, "pair_id": pid, "manifest": man, "index": i,
                                 "config_id": cid, "truth": f"{gd.L5_ROOT}/rep{rep}/{level}/{pid}/truth/population_truth.tsv",
                                 "grid": f"{GRID}/{level}__rep{rep}__{pid}/{enc}__none/{cd}",
                                 "out": str(ROOT / "out_growth" / "rows" / f"{level}__rep{rep}__{bc}" / cd)})
    assert len(rows) == 24, len(rows)
    return rows


def _one(row):
    try:
        run_unit(row)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("run", "check"))
    p.add_argument("--procs", type=int, default=24)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--only", type=int, default=None, help="run one worklist index (smoke)")
    a = p.parse_args()
    rows = worklist()
    if a.stage == "check":
        print(len(rows), sum(Path(r["grid"], "coupling_m4e.npz").exists() for r in rows)); return
    if a.only is not None:
        rows = [rows[a.only]]
    from multiprocessing import get_context
    with get_context("spawn").Pool(min(a.procs, len(rows)), maxtasksperchild=1) as pool:
        for _ in pool.imap_unordered(_one, rows):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()

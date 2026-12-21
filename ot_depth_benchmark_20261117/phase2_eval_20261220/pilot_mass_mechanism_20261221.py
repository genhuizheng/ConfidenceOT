"""LOCAL PILOT (user 2026-12-21): controlled check of how UOT marginal relaxation and the rejection channel move Mass-F1.
Small scale (local Splatter N = 200 per side, replicate 1), mechanism only. It changes nothing in the Phase 2 benchmark
and its numbers are not benchmark results.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_mass_mechanism_20261221.py [--out DIR]

Units: L5 (rep1) all_shared / population_lost / population_emerged from results/splatter_local_20261103, and L6 built
from them with l6_cellnumber_20261216/build_l6.nested_subsets (stratified, nested; seed as build_l6 for replicate 1):
source keeps 0.5, target keeps 0.5.
Per unit, the production ConfidenceOT-UOT fit is run unchanged (gate_diagnosis_20261218/wfull_min_rerun.run_task with
ranknm512-expected|none|scale|cos|pca50, M4-E). Then, with the W_full coordinates and the min-gate correction, the
cost (cosine: L2-normalised rows, squared Euclidean / the fit's cost_scale), the rejection cost c, epsilon and the
fit's final gates all FIXED, the transport step alone is re-solved with confidenceot's own solvers:
  orig          the stored M4-E coupling
  orig_resolve  solve_fixed_bidirectional_uot on the filtered cost (C inside retained x retained, c elsewhere), the
                fit's lambda: checks that the reconstruction reproduces the stored coupling
  lam_x10, lam_x100   the same with lambda_a = lambda_b multiplied by 10 / 100 (higher marginal penalty)
  block_uot     solve_fixed_bidirectional_uot on the retained x retained cost only (no rejection channel), weights
                a_i = 1/n, b_j = 1/m of the retained cells, not renormalised, the fit's lambda
  block_bot     solve_fixed_bidirectional_balanced_ot on the retained block; a balanced plan needs equal totals, so its
                marginals are the retained cells' a_i and b_j scaled down, before solving, to the common total
                min(R_S, R_T) (no cell above its original mass); the plan is not rescaled afterwards
Readouts on the original mass scale: total transported mass, retained-block mass M_eff, TP_m = sum_S min(m_g, A_g, B_g),
M* = sum_S min(A_g, B_g), Mass precision TP_m / M_eff, Mass recall TP_m / M*, Mass-F1 2 TP_m / (M_eff + M*).
Writes OUT/PILOT_mass_mechanism.tsv, OUT/fits/<unit>/ (the production fit outputs) and OUT/data/ (the L6 units).
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
ROOT = BENCH.parent
for p_ in (ROOT / "src", ROOT / "cancer_metastasis", ROOT / "realdata_benchmark", ROOT,
           ROOT / "realdata_benchmark" / "v3_grid", BENCH, BENCH / "gate_diagnosis_20261218",
           BENCH / "config_selection_20261219", BENCH / "l6_cellnumber_20261216"):
    sys.path.insert(0, str(p_))
os.environ.setdefault("PYTHONPATH", os.pathsep.join(str(x) for x in (ROOT / "src", ROOT / "cancer_metastasis",
                                                                     ROOT / "realdata_benchmark", ROOT)))

SELECTED = "ranknm512-expected|none|scale|cos|pca50"
LOCAL = ROOT / "results/splatter_local_20261103/conditions/rep1/L5_batch_perturb_imbalance"
CASES = ("all_shared", "population_lost", "population_emerged")
CASE_KEY = {"all_shared": "Case1_all_shared", "population_lost": "Case2_source_unmatched",
            "population_emerged": "Case2_target_unmatched"}


def build_units(out: Path) -> list[dict]:
    import anndata as ad
    import build_l6 as b6
    man = pd.read_csv(LOCAL / "manifest.csv")
    rows = []
    for ci, case in enumerate(("all_shared", "population_lost", "population_emerged", "populations_disjoint")):
        if case not in CASES:
            continue
        i = int(np.flatnonzero(man.biological_case.to_numpy() == case)[0])
        r = man.iloc[i]
        truth = LOCAL / str(r.pair_id) / "truth" / "population_truth.tsv"
        rows.append({"level": "L5_batch_perturb_imbalance", "replicate": 1, "pair_id": r.pair_id,
                     "biological_case": case, "case": CASE_KEY[case], "manifest": str(LOCAL / "manifest.csv"),
                     "index": i, "config_id": SELECTED, "truth": str(truth)})
        tr = pd.read_csv(truth, sep="\t")
        for si, side in enumerate(("source", "target")):
            lv = f"L6_cells0p5_{side}"
            d = out / "data" / lv
            pdir = d / str(r.pair_id)
            if not (pdir / "DONE").exists():
                (pdir / "truth").mkdir(parents=True, exist_ok=True)
                S = ad.read_h5ad(ROOT / str(r.source_h5ad).replace("\\", "/"))
                T = ad.read_h5ad(ROOT / str(r.target_h5ad).replace("\\", "/"))
                A = S if side == "source" else T
                smp = r.source_sample if side == "source" else r.target_sample
                ids = [n if str(n).startswith(f"{smp}:") else f"{smp}:{n}" for n in A.obs_names]
                grp = tr[tr.side == side].set_index("observation_id").loc[ids, "group"].to_numpy()
                keep = b6.nested_subsets(grp, b6.SEED + 1000 * 1 + ci + 10 * si)[0.5]
                sub = A[keep].copy()
                (S if side == "target" else sub).write_h5ad(pdir / "source.h5ad")
                (T if side == "source" else sub).write_h5ad(pdir / "target.h5ad")
                kept = set(np.asarray(ids)[keep])
                t2 = tr[(tr.side != side) | tr.observation_id.isin(kept)]
                t2.to_csv(pdir / "truth" / "population_truth.tsv", sep="\t", index=False)
                (pdir / "DONE").write_text("")
            m2 = man.copy()
            m2.loc[i, "source_h5ad"] = str(pdir / "source.h5ad")
            m2.loc[i, "target_h5ad"] = str(pdir / "target.h5ad")
            m2.to_csv(d / f"manifest_{case}.csv", index=False)
            rows.append({"level": lv, "replicate": 1, "pair_id": r.pair_id, "biological_case": case,
                         "case": CASE_KEY[case], "manifest": str(d / f"manifest_{case}.csv"), "index": i,
                         "config_id": SELECTED, "truth": str(pdir / "truth" / "population_truth.tsv")})
    for r in rows:
        r["out"] = str(out / "fits" / f"{r['level']}__{r['biological_case']}")
    return rows


def coordinates(row: dict):
    """The corrected W_full coordinates of the fit (as wfull_min_rerun.run_task builds them)."""
    import anndata as ad
    import gate_diag as gd
    import rep_balance as rbl
    import v3_common as v3
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    S = ad.read_h5ad(str(r.source_h5ad).replace("\\", "/") if Path(str(r.source_h5ad)).is_absolute()
                     else ROOT / str(r.source_h5ad).replace("\\", "/"))
    T = ad.read_h5ad(str(r.target_h5ad).replace("\\", "/") if Path(str(r.target_h5ad)).is_absolute()
                     else ROOT / str(r.target_h5ad).replace("\\", "/"))
    seed = 20260925 + i
    _, _, cos = gd.coordinates(row["config_id"], S, T, seed, v3)
    XE, YE = rbl.weighted_coordinates(row["config_id"], S, T, seed, v3)
    shift, anchors, gf = gd.gate_copy(XE, YE)
    _, _, gs = gd.gate_copy(YE, XE)
    ref, dis = min(gf["ref"], gs["ref"]), min(gf["dis"], gs["dis"])
    is_open = bool(ref > dis and gf["obs"] > dis)
    if is_open:
        Yf = (YE - np.broadcast_to(np.asarray(shift, YE.dtype), YE.shape)) if anchors is None or len(anchors[0]) < 5 \
            else gd.local_shift(YE, shift, anchors)
    else:
        Yf = YE.copy()
    return np.asarray(XE, float), np.asarray(Yf, float), cos, is_open


def scores(P: np.ndarray, ret_s, ret_t, gs, gt, S_groups) -> dict:
    n, m = P.shape
    A = {g: np.mean(gs == g) for g in S_groups}; B = {g: np.mean(gt == g) for g in S_groups}
    blk = P[np.ix_(ret_s, ret_t)]
    m_eff = float(blk.sum())
    tp = mstar = 0.0
    for g in S_groups:
        mg = float(P[np.ix_(ret_s & (gs == g), ret_t & (gt == g))].sum())
        tp += min(mg, A[g], B[g]); mstar += min(A[g], B[g])
    return {"total_transported": float(P.sum()), "retained_source_mass": float(ret_s.sum() / n),
            "retained_target_mass": float(ret_t.sum() / m), "M_eff": m_eff, "TP_m": tp, "M_star": mstar,
            "mass_precision": tp / m_eff if m_eff > 0 else np.nan, "mass_recall": tp / mstar if mstar > 0 else np.nan,
            "mass_f1": 2 * tp / (m_eff + mstar) if m_eff + mstar > 0 else np.nan}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/"
                                         "pilot_mass_mechanism_20261221"))
    ap.add_argument("--fit-workers", type=int, default=4)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    os.environ["DIAG_SCRATCH"] = str(out / "_scratch"); os.environ["V3_BACKBONE"] = "uot"
    os.chdir(ROOT)
    import wfull_min_rerun as wm
    from confidenceot._cpu_uot import solve_fixed_bidirectional_uot
    from confidenceot._cpu_balanced import solve_fixed_bidirectional_balanced_ot
    res = []
    for row in build_units(out):
        wm.run_task(row, a.fit_workers)
        fd = Path(row["out"])
        assert (fd / "DONE").exists(), fd
        run = json.loads((fd / "run.json").read_text())
        cc = pd.read_csv(fd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
        cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
        tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
        gs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))].group.to_numpy()
        gt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))].group.to_numpy()
        shared = sorted(set(gs) & set(gt))
        ret_s, ret_t = cs_.retained.astype(bool).to_numpy(), ct_.retained.astype(bool).to_numpy()
        P0 = np.load(fd / "coupling_m4e.npz")["coupling"].astype(np.float64)
        XE, Yf, cos, is_open = coordinates(row)
        X, Y = XE.copy(), Yf.copy()
        if cos:
            X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
        C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
        assert abs(float(np.median(C)) - float(run["cost_median"])) < 1e-6 * max(1.0, abs(run["cost_median"])), \
            ("cost reconstruction", np.median(C), run["cost_median"])
        fa = json.loads((fd / "record.json").read_text())["fit_args"]      # the fit's own 02_run_pair arguments
        arg = lambda k: float(fa[fa.index(k) + 1])  # noqa: E731
        c, eps = float(run["rejection_cost"]), arg("--epsilon")
        lam_a, lam_b = arg("--lambda-a"), arg("--lambda-b")
        key = {"level": row["level"], "case": row["biological_case"], "gate_open": is_open,
               "rejection_cost": c, "epsilon": eps, "lambda": lam_a}
        res.append(key | {"variant": "orig (stored M4-E)"} | scores(P0, ret_s, ret_t, gs, gt, shared))
        for name, mult in (("orig_resolve", 1.0), ("lam_x10", 10.0), ("lam_x100", 100.0)):
            P = solve_fixed_bidirectional_uot(C, ret_s, ret_t, rejection_cost=c, epsilon=eps, lambda_a=lam_a * mult,
                                              lambda_b=lam_b * mult, max_iterations=100_000).coupling
            rec = key | {"variant": name, "lambda": lam_a * mult} | scores(P, ret_s, ret_t, gs, gt, shared)
            if name == "orig_resolve":
                rec["max_abs_diff_vs_stored"] = float(np.abs(P - P0).max())
            res.append(rec)
        n, m = C.shape
        Cb = C[np.ix_(ret_s, ret_t)]
        ones_s, ones_t = np.ones(Cb.shape[0], bool), np.ones(Cb.shape[1], bool)
        Pb = np.zeros_like(C)
        Pb[np.ix_(ret_s, ret_t)] = solve_fixed_bidirectional_uot(
            Cb, ones_s, ones_t, rejection_cost=c, epsilon=eps, lambda_a=lam_a, lambda_b=lam_b,
            source_weights=np.full(Cb.shape[0], 1 / n), target_weights=np.full(Cb.shape[1], 1 / m),
            normalize_weights=False, max_iterations=100_000).coupling
        res.append(key | {"variant": "block_uot"} | scores(Pb, ret_s, ret_t, gs, gt, shared))
        tot = min(ret_s.sum() / n, ret_t.sum() / m)
        wa = np.full(Cb.shape[0], 1 / n) * tot / (ret_s.sum() / n)
        wb = np.full(Cb.shape[1], 1 / m) * tot / (ret_t.sum() / m)
        Pbb = np.zeros_like(C)
        Pbb[np.ix_(ret_s, ret_t)] = solve_fixed_bidirectional_balanced_ot(
            Cb, ones_s, ones_t, rejection_cost=c, epsilon=eps, source_weights=wa, target_weights=wb,
            normalize_weights=False, max_iterations=100_000).coupling
        res.append(key | {"variant": "block_bot (marginals to min(R_S, R_T))"} | scores(Pbb, ret_s, ret_t, gs, gt, shared))
        print(row["level"], row["biological_case"], "done")
    t = pd.DataFrame(res)
    t.to_csv(out / "PILOT_mass_mechanism.tsv", sep="\t", index=False)
    shutil.rmtree(out / "_scratch", ignore_errors=True)
    print(t[["level", "case", "variant", "total_transported", "M_eff", "mass_precision", "mass_recall", "mass_f1"]]
          .round(3).to_string())


if __name__ == "__main__":
    main()

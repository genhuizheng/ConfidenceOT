"""LOCAL PILOT (user 2026-12-21): why is ConfidenceOT-BOT's Mass-F1 below a standard BOT? Controlled cost, N = 200.
Mechanism check only; nothing in the Phase 2 benchmark, the ConfidenceOT code or any hyperparameter is changed, and the
numbers are not benchmark results.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_bot_mass_20261221.py [--out DIR]

Units (local Splatter N = 200 per side, replicate 1, results/splatter_local_20261103): L0_matched and
L5_batch_perturb_imbalance as stored, and L6 source keeps 0.25 built from L5 with l6_cellnumber_20261216/build_l6
.nested_subsets (stratified, seed as build_l6 for replicate 1); Case 1 all_shared, Case 2 lost, Case 2 emerged.
Per unit:
  B   ConfidenceOT-BOT: the production fit, unchanged (gate_diagnosis_20261218/wfull_min_rerun.run_task, selected
      configuration ranknm512-expected|none|scale|cos|pca50, W_full + min MNN gate, within-side calibration, backbone
      balanced via V3_BACKBONE), M4-E coupling and final gates (cell_confidence.csv.gz, M4-E), effective rule
  base cost C: the fit's coordinates rebuilt (W_full + min-gate correction, as wfull_min_rerun.run_task), cosine rows, squared Euclidean / the fit's cost_scale (median checked); eps and c from the fit
  A   standard BOT on C, every cell, a_i = 1/n, b_j = 1/m: confidenceot solve_fixed_bidirectional_balanced_ot with all
      gates 1 (consistency check: equal to POT sinkhorn_log on the same C, eps)
  C   A's coupling with B's final gates applied: retained x retained block of A, no refit, no renormalisation
  D   fixed-gate BOT: B's final gates fixed, the filtered cost (C inside retained x retained, c elsewhere), one solve;
      compared entry by entry with B's coupling
Readouts (frozen definitions, unified_metrics / p2_mass_f1): Rejection F1 (ConfidenceOT effective gate; A by r < 0.5),
Mass-F1 = 2 TP_m / (M_eff + M*), Mass precision TP_m / M_eff, Mass recall TP_m / M*, correctly matched mass TP_m
(and the uncapped sum of m_g), ground-truth matchable mass M*, total transported mass, effective retained mass M_eff
(A: whole coupling; B, C, D: retained x retained), and the blocks M_RR, M_RJ, M_JR, M_JJ under B's final gates.
Writes OUT/PILOT_bot_mass.tsv and OUT/fits/<unit>/.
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
sys.path.insert(0, str(HERE))
import pilot_mass_mechanism_20261221 as pm  # noqa: E402  (path setup, coordinate rebuild)

ROOT = pm.ROOT
LOCAL = ROOT / "results/splatter_local_20261103/conditions/rep1"
LEVELS = ("L0_matched", "L5_batch_perturb_imbalance", "L6_cells0p25_source")
CASES = ("all_shared", "population_lost", "population_emerged")
READ_SIDE = {"population_lost": "source", "population_emerged": "target"}


def units(out: Path) -> list[dict]:
    import anndata as ad
    import build_l6 as b6
    rows = []
    for lv in LEVELS:
        src_lv = "L5_batch_perturb_imbalance" if lv.startswith("L6") else lv
        man = pd.read_csv(LOCAL / src_lv / "manifest.csv")
        for case in CASES:
            i = int(np.flatnonzero(man.biological_case.to_numpy() == case)[0])
            r = man.iloc[i]
            truth = LOCAL / src_lv / str(r.pair_id) / "truth" / "population_truth.tsv"
            manifest = LOCAL / src_lv / "manifest.csv"
            if lv.startswith("L6"):
                ci = ("all_shared", "population_lost", "population_emerged", "populations_disjoint").index(case)
                pdir = out / "data" / lv / str(r.pair_id)
                if not (pdir / "DONE").exists():
                    (pdir / "truth").mkdir(parents=True, exist_ok=True)
                    S = ad.read_h5ad(ROOT / str(r.source_h5ad).replace("\\", "/"))
                    T = ad.read_h5ad(ROOT / str(r.target_h5ad).replace("\\", "/"))
                    tr = pd.read_csv(truth, sep="\t")
                    ids = [n if str(n).startswith(f"{r.source_sample}:") else f"{r.source_sample}:{n}" for n in S.obs_names]
                    grp = tr[tr.side == "source"].set_index("observation_id").loc[ids, "group"].to_numpy()
                    keep = b6.nested_subsets(grp, b6.SEED + 1000 * 1 + ci + 10 * 0)[0.25]
                    S[keep].copy().write_h5ad(pdir / "source.h5ad"); T.write_h5ad(pdir / "target.h5ad")
                    kept = set(np.asarray(ids)[keep])
                    tr[(tr.side != "source") | tr.observation_id.isin(kept)].to_csv(pdir / "truth" / "population_truth.tsv",
                                                                                     sep="\t", index=False)
                    (pdir / "DONE").write_text("")
                m2 = man.copy(); m2.loc[i, "source_h5ad"] = str(pdir / "source.h5ad"); m2.loc[i, "target_h5ad"] = str(pdir / "target.h5ad")
                manifest = out / "data" / lv / f"manifest_{case}.csv"; m2.to_csv(manifest, index=False)
                truth = pdir / "truth" / "population_truth.tsv"
            rows.append({"level": lv, "replicate": 1, "pair_id": r.pair_id, "biological_case": case,
                         "case": pm.CASE_KEY[case], "manifest": str(manifest), "index": i, "config_id": pm.SELECTED,
                         "truth": str(truth), "out": str(out / "fits" / f"{lv}__{case}")})
    return rows


def rejection_f1(rej: np.ndarray, pos: np.ndarray) -> float:
    tp = int((rej & pos).sum()); fp = int((rej & ~pos).sum()); fn = int((~rej & pos).sum())
    return 2 * tp / (2 * tp + fp + fn) if pos.any() else np.nan


def readout(P, ret_s, ret_t, gs, gt, pos_s, pos_t, shared, case, eff_block: bool, rej_s, rej_t) -> dict:
    n, m = P.shape
    A = {g: np.mean(gs == g) for g in shared}; B = {g: np.mean(gt == g) for g in shared}
    blocks = {"M_RR": P[np.ix_(ret_s, ret_t)].sum(), "M_RJ": P[np.ix_(ret_s, ~ret_t)].sum(),
              "M_JR": P[np.ix_(~ret_s, ret_t)].sum(), "M_JJ": P[np.ix_(~ret_s, ~ret_t)].sum()}
    rs = ret_s if eff_block else np.ones(n, bool); rt = ret_t if eff_block else np.ones(m, bool)
    m_eff = float(P[np.ix_(rs, rt)].sum())
    tp = mstar = unc = 0.0
    for g in shared:
        mg = float(P[np.ix_(rs & (gs == g), rt & (gt == g))].sum())
        tp += min(mg, A[g], B[g]); mstar += min(A[g], B[g]); unc += mg
    side = READ_SIDE.get(case)
    f1 = (rejection_f1(rej_s, pos_s) if side == "source" else rejection_f1(rej_t, pos_t)) if side else np.nan
    return {"rejection_f1": f1, "mass_f1": 2 * tp / (m_eff + mstar) if m_eff + mstar > 0 else np.nan,
            "mass_precision": tp / m_eff if m_eff > 0 else np.nan, "mass_recall": tp / mstar if mstar > 0 else np.nan,
            "correct_mass_TP_m": tp, "correct_mass_uncapped": unc, "matchable_mass_M_star": mstar,
            "total_transported": float(P.sum()), "effective_retained_mass_M_eff": m_eff,
            **{k: float(v) for k, v in blocks.items()}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/"
                                         "pilot_bot_mass_20261221"))
    ap.add_argument("--fit-workers", type=int, default=4)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    os.environ["DIAG_SCRATCH"] = str(out / "_scratch"); os.environ["V3_BACKBONE"] = "balanced"
    os.chdir(ROOT)
    import ot
    import wfull_min_rerun as wm
    from confidenceot._cpu_balanced import solve_fixed_bidirectional_balanced_ot
    res = []
    for row in units(out):
        wm.run_task(row, a.fit_workers)
        fd = Path(row["out"]); assert (fd / "DONE").exists(), fd
        rec = json.loads((fd / "record.json").read_text()); run = json.loads((fd / "run.json").read_text())
        assert "--backbone" in rec["fit_args"] and rec["fit_args"][rec["fit_args"].index("--backbone") + 1] == "balanced"
        pmx = pd.read_csv(fd / "pair_metrics.csv"); pmx = pmx[pmx.method == "M4-E"].iloc[0]
        cc = pd.read_csv(fd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
        cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
        tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
        trs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))]
        trt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))]
        gs, gt = trs.group.to_numpy(), trt.group.to_numpy()
        pos_s, pos_t = trs.should_reject.astype(bool).to_numpy(), trt.should_reject.astype(bool).to_numpy()
        shared = sorted(set(gs[~pos_s]) & set(gt[~pos_t]))
        g_s, g_t = cs_.retained.astype(bool).to_numpy(), ct_.retained.astype(bool).to_numpy()
        empty = not g_s.any() or not g_t.any()
        ret_s, ret_t = (np.zeros_like(g_s), np.zeros_like(g_t)) if empty else (g_s, g_t)   # effective rule
        PB = np.load(fd / "coupling_m4e.npz")["coupling"].astype(np.float64)
        XE, Yf, cos, is_open = pm.coordinates(row)
        X, Y = XE.copy(), Yf.copy()
        if cos:
            X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
        C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
        assert abs(float(np.median(C)) - float(run["cost_median"])) < 1e-6 * max(1.0, abs(run["cost_median"]))
        fa = rec["fit_args"]; eps = float(fa[fa.index("--epsilon") + 1]); c = float(run["rejection_cost"])
        n, m = C.shape
        ones_s, ones_t = np.ones(n, bool), np.ones(m, bool)
        PA = solve_fixed_bidirectional_balanced_ot(C, ones_s, ones_t, rejection_cost=c, epsilon=eps,
                                                   max_iterations=200_000).coupling
        PA_pot = ot.bregman.sinkhorn_log(np.full(n, 1 / n), np.full(m, 1 / m), C, reg=eps, numItermax=200_000,
                                         stopThr=1e-12)
        PD = solve_fixed_bidirectional_balanced_ot(C, g_s, g_t, rejection_cost=c, epsilon=eps,
                                                   max_iterations=200_000).coupling
        key = {"level": row["level"], "case": row["biological_case"], "n_source": n, "n_target": m,
               "gate_open": is_open, "outer_converged": bool(pmx.outer_converged),
               "effective_coupling_empty": empty, "epsilon": eps, "rejection_cost": c,
               "source_rejected": int((~g_s).sum()), "target_rejected": int((~g_t).sum()),
               "A_vs_POT_maxabs": float(np.abs(PA - PA_pot).max()), "D_vs_B_maxabs": float(np.abs(PD - PB).max())}
        rA_s, rA_t = PA.sum(1) * n < 0.5, PA.sum(0) * m < 0.5
        res.append(key | {"experiment": "A standard BOT"} | readout(PA, ret_s, ret_t, gs, gt, pos_s, pos_t, shared,
                                                                   row["biological_case"], False, rA_s, rA_t))
        for name, P in (("B ConfidenceOT-BOT (M4-E)", PB), ("C A + B's final mask", PA), ("D fixed-gate BOT", PD)):
            res.append(key | {"experiment": name} | readout(P, ret_s, ret_t, gs, gt, pos_s, pos_t, shared,
                                                            row["biological_case"], True, ~ret_s, ~ret_t))
        print(row["level"], row["biological_case"], "done", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(out / "PILOT_bot_mass.tsv", sep="\t", index=False)
    shutil.rmtree(out / "_scratch", ignore_errors=True)
    pd.set_option("display.width", 250)
    print(t[["level", "case", "experiment", "rejection_f1", "mass_f1", "mass_precision", "mass_recall",
             "total_transported", "effective_retained_mass_M_eff", "M_RR", "M_RJ", "M_JR", "M_JJ"]].round(3).to_string())
    print(t.drop_duplicates(["level", "case"])[["level", "case", "gate_open", "outer_converged",
                                                 "source_rejected", "target_rejected", "A_vs_POT_maxabs",
                                                 "D_vs_B_maxabs"]].to_string())


if __name__ == "__main__":
    main()

"""MNN correction-DECISION diagnostic on the frozen production OT representation (user 2026-12-18). Diagnostic only:
production code (v3 grid snapshot 247d0a6) imported read-only; isolated output; nothing existing overwritten.

    python decision_diag.py worklist --out OUT --stage1 STAGE1_OUT
    python decision_diag.py run --out OUT --procs 36 [--fit-workers 4]

Frozen for every task: the production OT coordinates C = (X, Y) of gate_diag.coordinates (the grid's encoding, gene
selection, scaling, PCA with the grid seed, unit rows); MNN k = 20 and the production anchor search; the production local
correction (anchors, shift, kernel); within_side_split calibration and the grid's fit arguments; cell sets and order.
Before anything is computed, the SHA-1 of X, Y (float32) and of the cell ids are asserted equal to the fingerprints the
stage-1 job (1248320) recorded for the same unit; a mismatch marks the task INVALID and nothing is fitted. The
uncorrected base cost (squared Euclidean on the coordinates as 02_run_pair reads them: float32, rows re-normalised for
cos) is hashed in every task, so equality across arms is checked afterwards. The corrected coordinates are recorded
separately (their hash, displacement sizes), never as the base cost.

Units: L5, L6 S25, L6 T25 x Case 1, Case 2 lost, Case 2 emerged, Case 3 x replicates 1-3 x the two representations of
gate_diag.py (72 units).

Tasks
  gate   no fit. Label-free statistics, all on C:
         G0 production gate (obs, shared ref, disjoint ref, score, w; per-side coverage; MNN and credible pair counts)
         G1 reference-construction variability: ref over 10 random-half seeds, dis over 10 k-means seeds (0 = production)
         G2 finite-sample variability: 20 label-blind draws keeping 80 % of each side, full production gate on each
         G3 size-matched two-sided references: 5 draws, every statistic at h = floor(min(nS, nT) / 2) cells per set
            (obs between h source and h target cells; shared ref = two disjoint random h-sets of one side; disjoint ref
            = the side's k-means halves, each cut to at most h cells), computed on the source and on the target side
         G4 cross-fitted correction quality: 3 label-blind half splits of each side; the production correction is
            estimated on fold A only and applied to fold-B target cells (the production kernel formula evaluated at the
            fold-B positions); on fold B, size-matched (larger side subsampled label-blind): share of cells whose
            nearest other-side cell is closer than their own 20th same-side neighbour (before / global shift / local),
            other-side share of the 20 nearest neighbours of the pooled set, held-out MNN residual ratio; split-half
            reliability of the shift (fold A vs fold B). This is the production procedure at half the cells (radii and
            bandwidth from fold A), not the full-data production correction itself
         G5 the full production correction (forced on): target 20-NN set preservation (Jaccard), displacement sizes
         G6 regional consistency of the credible displacements (8 k-means regions of the source, regions with >= 5
            credible anchors): |mean V_r|^2 / mean |V_r|^2
         E  (evaluation only, uses the truth; never part of any decision) anchor group purity, nearest-neighbour group
            agreement and unshared-cell alignment before / after the forced-on correction, held-out alignment split by
            shared / unshared cells
  fit_on / fit_off   the gate state production did NOT take, for Case 2 and Case 3 units (Case 1 both states exist
         from job 1246710): fit_on = the production local correction with the production anchors whatever the gate
         says; fit_off = uncorrected. With the grid's production fit this gives both states for every unit.
  fit_w<w>  partial strength Y - w * disp (disp = the production local displacement), w = 0.25 / 0.5 / 0.75, for
         replicate 1, Case 1 and Case 3, L5 and S25, both representations (dose-response of the correction strength)
         Forced on with fewer than 5 credible anchors follows production's open-gate fallback, Y - shift (global).
  prod_mass  no fit, read-only: Case 2 units, the grid's own production fit (couplings saved by the grid) -> retained-block
         group mass and Correct-group Mass Recovery (ot_depth_benchmark_20261117/mass_recovery.py, A_g = n_g / n,
         B_g = m_g / m); every Case 2 fit here writes the same from its own coupling before the run directory is removed
Every fit: v3.fit (02_run_pair, coord_allgenes_nopca_noscale[_cos], --allow-precomputed), wk.fit_args('splatter'),
production lb.score; the source is never moved.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
import hashlib
import json
import shutil
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gate_diag as gd  # noqa: E402  (puts the production snapshot on the path)
import fixed_cost as fc  # noqa: E402  (credible(): the production refinement with pairs and the final credible mask)

LEVELS = ["L5_batch_perturb_imbalance", "L6_cells0p25_source", "L6_cells0p25_target"]
CASES = fc.CASES
DOSES = (0.25, 0.5, 0.75)
GRID_L5 = "/scratch/10119/ghzheng/OT_project/v3_grid_20261104/splatter/rows"
GRID_L6 = "/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/uot_l6/splatter/rows"
K = 20


def sha(a) -> str:
    return fc.sha(a)


def ids_sha(names) -> str:
    return hashlib.sha1("|".join(names).encode()).hexdigest()[:16]


# ---------------------------------------------------------------------------------------------------------------------
def worklist(out: Path, stage1: Path) -> None:
    rows = []
    for level in LEVELS:
        for rep in (1, 2, 3):
            root = gd.L5_ROOT if level.startswith("L5") else gd.L6_ROOT
            man = f"{root}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(man)
            for i, (pid, bc) in enumerate(zip(m.pair_id, m.biological_case)):
                case = CASES[bc]
                for cid in gd.CONFIGS:
                    s1 = json.loads((stage1 / "rows" / f"{level}__rep{rep}__{bc}" / cid.replace("|", "__") / "record.json").read_text())
                    assert s1["pair_id"] == pid and s1["config_id"] == cid
                    w_prod = float(s1["production_gate"]["mnncred_weight"])
                    tasks = ["gate"]
                    if case != "Case1_all_shared":
                        tasks.append("fit_on" if w_prod == 0 else "fit_off")
                    if case.startswith("Case2"):
                        tasks.append("prod_mass")
                    if rep == 1 and case in ("Case1_all_shared", "Case3_none_shared") and level != "L6_cells0p25_target":
                        tasks += [f"fit_w{w}" for w in DOSES]
                    for task in tasks:
                        rows.append({"level": level, "replicate": rep, "pair_id": pid, "manifest": man, "index": i,
                                     "truth": f"{root}/rep{rep}/{level}/{pid}/truth/population_truth.tsv", "config_id": cid,
                                     "case": case, "task": task, "w_prod": w_prod,
                                     "exp_X_sha": s1["base_X_sha"], "exp_Y_sha": s1["base_Y_sha"],
                                     "exp_src_ids": s1["source_ids_sha"], "exp_tgt_ids": s1["target_ids_sha"],
                                     "out": str(out / "rows" / f"{level}__rep{rep}__{bc}" / cid.replace("|", "__") / task)})
    out.mkdir(parents=True, exist_ok=False)
    d = pd.DataFrame(rows)
    d.to_csv(out / "WORKLIST.tsv", sep="\t", index=False)
    print(len(d), "tasks;", d.task.value_counts().to_dict())


# ---------------------------------------------------------------------------------------------------------------------
def base_cost_sha(X, Y, cos: bool) -> str:
    """Uncorrected base cost as 02_run_pair builds it from the written coordinates (float32 in the h5ad; cos rows
    re-normalised), before the median-pair scale: squared Euclidean."""
    from confidenceot.preprocessing import squared_euclidean, unit_rows
    a = np.asarray(X, np.float32).astype(np.float64); b = np.asarray(Y, np.float32).astype(np.float64)
    if cos:
        a, b = unit_rows(a), unit_rows(b)
    return hashlib.sha1(np.ascontiguousarray(squared_euclidean(a, b)).tobytes()).hexdigest()[:16]


def gate_stats(X, Y, ref_seed: int = 0, km_seed: int = 0) -> dict:
    """The production gate arithmetic (lb.correct 'mnncovlocal'): ref_seed = km_seed = 0 is production exactly."""
    from sklearn.cluster import KMeans
    c = fc.credible(X, Y)
    obs = 0.0 if c is None else c["obs"]
    rng = np.random.default_rng(ref_seed); o = rng.permutation(len(X)); h = len(X) // 2
    r = fc.credible(X[o[:h]], X[o[h:2 * h]]); ref = 0.0 if r is None else r["obs"]
    lab = KMeans(n_clusters=2, n_init=10, random_state=km_seed).fit(X).labels_
    if min((lab == 0).sum(), (lab == 1).sum()) > 21:
        dd = fc.credible(X[lab == 0], X[lab == 1]); dis = 0.0 if dd is None else dd["obs"]
    else:
        dis = 0.0
    score = float(np.clip((obs - dis) / (ref - dis), 0.0, 1.0)) if ref > dis else 0.0
    out = {"obs": obs, "ref": ref, "dis": dis, "score": score, "w": float(score > 0), "margin": obs - dis}
    if c is not None:
        ok = c["ok"]
        out |= {"cov_source": len(set(c["i"][ok])) / len(X), "cov_target": len(set(c["j"][ok])) / len(Y),
                "mnn_pairs": int(len(c["i"])), "credible_pairs": int(ok.sum()), "shift_norm": float(np.linalg.norm(c["shift"]))}
    return out


def kernel_disp(Yq, Ya, Da, shift, h):
    """The production local displacement formula, evaluated at query positions Yq from anchors (Ya, Da)."""
    disp = np.empty_like(Yq)
    step = max(1, int(2e7 // max(1, len(Ya) * Yq.shape[1])))
    for b in range(0, len(Yq), step):
        d2 = ((Yq[b:b + step, None, :] - Ya[None, :, :]) ** 2).sum(-1)
        Kb = np.exp(-d2 / (2 * h * h))
        disp[b:b + step] = (Kb @ Da + shift[None, :]) / (Kb.sum(1, keepdims=True) + 1.0)
    return disp


def radius_k(A, k=K):
    from sklearn.neighbors import NearestNeighbors
    kk = min(k, len(A) - 1)
    return NearestNeighbors(n_neighbors=kk + 1).fit(A).kneighbors(A)[0][:, kk]


def alignment(Xm, Ym, gX=None, gY=None, shX=None, shY=None) -> dict:
    """Size-matched alignment of two equal-size sets: share of cells whose nearest other-side cell is closer than their
    own 20th same-side neighbour; other-side share among the 20 nearest neighbours in the pooled set. With truth
    (evaluation only): the same share split by shared / unshared cells, and nearest-neighbour group agreement."""
    from sklearn.neighbors import NearestNeighbors
    rX, rY = radius_k(Xm), radius_k(Ym)
    dXY, iXY = NearestNeighbors(n_neighbors=1).fit(Ym).kneighbors(Xm)
    dYX, iYX = NearestNeighbors(n_neighbors=1).fit(Xm).kneighbors(Ym)
    aX, aY = dXY[:, 0] < rX, dYX[:, 0] < rY
    P = np.vstack([Xm, Ym]); side = np.r_[np.zeros(len(Xm)), np.ones(len(Ym))]
    nn = NearestNeighbors(n_neighbors=K + 1).fit(P).kneighbors(P, return_distance=False)[:, 1:]
    other = (side[nn] != side[:, None]).mean(1)
    o = {"aligned_source": float(aX.mean()), "aligned_target": float(aY.mean()),
         "mix_source": float(other[: len(Xm)].mean()), "mix_target": float(other[len(Xm):].mean())}
    if gX is not None:
        for nm, a, sh in (("source", aX, shX), ("target", aY, shY)):
            if sh.any():
                o[f"eval_aligned_{nm}_shared"] = float(a[sh].mean())
            if (~sh).any():
                o[f"eval_aligned_{nm}_unshared"] = float(a[~sh].mean())
        agreeY = gX[iYX[:, 0]] == gY
        if shY.any():
            o["eval_nn_group_agree_target_shared"] = float(agreeY[shY].mean())
    return o


def crossfit(X, Y, gX, gY, shX, shY, split_seed: int) -> dict:
    """Production correction estimated on fold A, evaluated on fold B (held out)."""
    from sklearn.neighbors import NearestNeighbors
    rng = np.random.default_rng(split_seed)
    pX, pY = rng.permutation(len(X)), rng.permutation(len(Y))
    A_x, B_x = pX[: len(X) // 2], pX[len(X) // 2:]
    A_y, B_y = pY[: len(Y) // 2], pY[len(Y) // 2:]
    cA, cB = fc.credible(X[A_x], Y[A_y]), fc.credible(X[B_x], Y[B_y])
    o = {"split_seed": split_seed}
    if cA is None or cA["ok"].sum() < 5:
        o["foldA_anchors"] = 0 if cA is None else int(cA["ok"].sum()); return o
    ok = cA["ok"]; ja = cA["j"][ok]; Da = Y[A_y][ja] - X[A_x][cA["i"][ok]]; hA = float(np.median(cA["rb"]))
    shiftA = cA["shift"]
    o["foldA_anchors"] = int(ok.sum()); o["shiftA_norm"] = float(np.linalg.norm(shiftA))
    if cB is not None and cB["ok"].sum() >= 5:
        sB = cB["shift"]
        o["shiftB_norm"] = float(np.linalg.norm(sB))
        o["shift_split_cosine"] = float(shiftA @ sB / (np.linalg.norm(shiftA) * np.linalg.norm(sB) + 1e-30))
        o["shift_split_rel_diff"] = float(np.linalg.norm(shiftA - sB) / (0.5 * (np.linalg.norm(shiftA) + np.linalg.norm(sB)) + 1e-30))
    XB, YB = X[B_x], Y[B_y]
    dispB = kernel_disp(YB, Y[A_y][ja], Da, shiftA, hA)
    variants = {"none": YB, "global": YB - shiftA[None, :], "local": YB - dispB}
    # held-out raw MNN pairs of fold B (found before any correction; not used to estimate anything)
    if cB is not None:
        D = YB[cB["j"]] - XB[cB["i"]]
        base = np.median(np.linalg.norm(D, axis=1))
        o["heldout_mnn_pairs"] = int(len(D))
        o["heldout_mnn_resid_ratio_global"] = float(np.median(np.linalg.norm(D - shiftA, axis=1)) / base)
        o["heldout_mnn_resid_ratio_local"] = float(np.median(np.linalg.norm(D - dispB[cB["j"]], axis=1)) / base)
    # size-matched alignment on fold B
    m = min(len(XB), len(YB)); r2 = np.random.default_rng(split_seed + 1000)
    sx = np.sort(r2.choice(len(XB), m, replace=False)) if len(XB) > m else np.arange(len(XB))
    sy = np.sort(r2.choice(len(YB), m, replace=False)) if len(YB) > m else np.arange(len(YB))
    for nm, YV in variants.items():
        a = alignment(XB[sx], YV[sy], gX[B_x][sx], gY[B_y][sy], shX[B_x][sx], shY[B_y][sy])
        o |= {(f"eval_{nm}_{k[5:]}" if k.startswith("eval_") else f"{nm}_{k}"): v for k, v in a.items()}
    return o


def size_matched_refs(X, Y, draw: int) -> dict:
    """G3: every statistic at h cells per set; references from the source and from the target."""
    from sklearn.cluster import KMeans
    rng = np.random.default_rng(500 + draw)
    h = min(len(X), len(Y)) // 2
    o = {"h": h}
    xs = rng.choice(len(X), h, replace=False); ys = rng.choice(len(Y), h, replace=False)
    c = fc.credible(X[xs], Y[ys]); o["obs"] = 0.0 if c is None else c["obs"]
    for nm, A in (("S", X), ("T", Y)):
        p = rng.permutation(len(A))
        r = fc.credible(A[p[:h]], A[p[h:2 * h]]); o[f"{nm}_ref"] = 0.0 if r is None else r["obs"]
        lab = KMeans(n_clusters=2, n_init=10, random_state=0).fit(A).labels_
        i0, i1 = np.flatnonzero(lab == 0), np.flatnonzero(lab == 1)
        if min(len(i0), len(i1)) > 21:
            i0 = rng.choice(i0, min(h, len(i0)), replace=False); i1 = rng.choice(i1, min(h, len(i1)), replace=False)
            o[f"{nm}_dis_sizes"] = sorted([int(len(i0)), int(len(i1))])
            dd = fc.credible(A[i0], A[i1]); o[f"{nm}_dis"] = 0.0 if dd is None else dd["obs"]
        else:
            o[f"{nm}_dis"] = 0.0
        ref, dis = o[f"{nm}_ref"], o[f"{nm}_dis"]
        o[f"{nm}_w"] = float(ref > dis and o["obs"] > dis)
    return o


def regional_consistency(X, Y, c) -> dict:
    from sklearn.cluster import KMeans
    reg = KMeans(n_clusters=min(8, len(X)), n_init=10, random_state=0).fit(X).labels_
    o = {}
    for nm, mask in (("credible", c["ok"]), ("mnn", np.ones(len(c["i"]), bool))):
        D = Y[c["j"][mask]] - X[c["i"][mask]]; r = reg[c["i"][mask]]
        V = np.array([np.median(D[r == q], axis=0) for q in np.unique(r) if (r == q).sum() >= 5])
        o[f"{nm}_regions"] = int(len(V))
        o[f"{nm}_consistency"] = float(np.sum(V.mean(0) ** 2) / max(np.mean(np.sum(V ** 2, axis=1)), 1e-30)) if len(V) >= 2 else None
    return o


def truth_arrays(truth: pd.DataFrame, S, T):
    out = []
    for side, A in (("source", S), ("target", T)):
        t = truth[truth.side == side]
        key = "observation_id" if set(A.obs_names) <= set(t.observation_id) else "cell_id"
        t = t.set_index(key).loc[list(A.obs_names)]
        out += [t.group.astype(str).to_numpy(), t.shared.astype(str).str.lower().eq("true").to_numpy()]
    return out  # gX, shX, gY, shY


# ---------------------------------------------------------------------------------------------------------------------
def run_task(row: dict, fit_workers: int) -> None:
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    import v3_common as v3
    import worker as wk
    lb = v3.lb
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == row["pair_id"]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    t0 = time.perf_counter()
    X, Y, cos = gd.coordinates(row["config_id"], S, T, seed, v3)
    rec = {k: row[k] for k in ("level", "replicate", "case", "pair_id", "config_id", "task", "w_prod")} | {
        "n_source": len(X), "n_target": len(Y), "base_X_sha": sha(X), "base_Y_sha": sha(Y),
        "source_ids_sha": ids_sha(S.obs_names), "target_ids_sha": ids_sha(T.obs_names)}
    checks = {"X": rec["base_X_sha"] == row["exp_X_sha"], "Y": rec["base_Y_sha"] == row["exp_Y_sha"],
              "src_ids": rec["source_ids_sha"] == row["exp_src_ids"], "tgt_ids": rec["target_ids_sha"] == row["exp_tgt_ids"]}
    rec["frozen_checks"] = checks
    if not all(checks.values()):
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float)); (out / "INVALID").write_text(json.dumps(checks))
        (out / "DONE").write_text(""); return
    rec["base_cost_sha"] = base_cost_sha(X, Y, cos)
    truth = pd.read_csv(row["truth"], sep="\t")
    gX, shX, gY, shY = truth_arrays(truth, S, T)
    task = row["task"]
    if task == "prod_mass":
        enc = row["config_id"].split("|")[0]
        grid = (f"{GRID_L5}/{row['level']}__rep{row['replicate']}__{row['pair_id']}" if row["level"].startswith("L5")
                else f"{GRID_L6}/{row['level']}__rep{row['replicate']}__{row['pair_id']}")
        run = Path(grid) / f"{enc}__none" / row["config_id"].replace("|", "__")
        rec["grid_row"] = str(run)
        rec["mass"] = group_mass_cmr(run, truth, out)
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
        (out / "DONE").write_text(json.dumps({"seconds": round(time.perf_counter() - t0, 1)})); return
    if task == "gate":
        _, _, dprod = gd.prod_correct(lb, X, Y)
        g0 = gate_stats(X, Y)
        rec["G0"] = g0; rec["G0_production_lastdiag"] = dprod
        rec["G0_equals_production"] = bool(np.isclose(g0["obs"], dprod["mnncred_share"], atol=1e-12) and np.isclose(g0["ref"], dprod["mnncred_reference"], atol=1e-12)
                                           and np.isclose(g0["dis"], dprod["mnncred_disjoint_reference"], atol=1e-12) and g0["w"] == dprod["mnncred_weight"])
        rec["G1_ref"] = [gate_stats_ref(X, s) for s in range(10)]
        rec["G1_dis"] = [gate_stats_dis(X, s) for s in range(10)]
        g2 = []
        for d in range(20):
            rng = np.random.default_rng(1000 + d)
            xs = np.sort(rng.choice(len(X), int(round(0.8 * len(X))), replace=False))
            ys = np.sort(rng.choice(len(Y), int(round(0.8 * len(Y))), replace=False))
            g2.append(gate_stats(X[xs], Y[ys]))
        rec["G2"] = g2
        rec["G3"] = [size_matched_refs(X, Y, d) for d in range(5)]
        rec["G4"] = [crossfit(X, Y, gX, gY, shX, shY, 100 + s) for s in range(3)]
        shift, anchors, gcopy = gd.gate_copy(X, Y)
        c = fc.credible(X, Y)
        if anchors is not None and len(anchors[0]) >= 5:
            Yc = gd.local_shift(Y, shift, anchors)
            from sklearn.neighbors import NearestNeighbors
            n0 = NearestNeighbors(n_neighbors=K + 1).fit(Y).kneighbors(Y, return_distance=False)[:, 1:]
            n1 = NearestNeighbors(n_neighbors=K + 1).fit(Yc).kneighbors(Yc, return_distance=False)[:, 1:]
            jac = np.array([len(set(a) & set(b)) / len(set(a) | set(b)) for a, b in zip(n0, n1)])
            disp = np.linalg.norm(Y - Yc, axis=1)
            rec["G5"] = {"anchors": int(len(anchors[0])), "target_knn_jaccard_median": float(np.median(jac)),
                         "target_knn_jaccard_q10": float(np.quantile(jac, 0.1)), "disp_median": float(np.median(disp)),
                         "disp_q10": float(np.quantile(disp, 0.1)), "disp_q90": float(np.quantile(disp, 0.9)),
                         "shift_norm": float(np.linalg.norm(shift)), "median_r20_source": float(np.median(radius_k(X))),
                         "median_r20_target": float(np.median(radius_k(Y)))}
            # evaluation only: full-data effect of the forced-on correction
            ev = {}
            ok = c["ok"]
            ev["anchor_group_purity"] = float(np.mean(gX[c["i"][ok]] == gY[c["j"][ok]]))
            ev["mnn_group_purity"] = float(np.mean(gX[c["i"]] == gY[c["j"]]))
            for nm, YV in (("before", Y), ("after", Yc)):
                dYX, iYX = NearestNeighbors(n_neighbors=1).fit(X).kneighbors(YV)
                dXY, _ = NearestNeighbors(n_neighbors=1).fit(YV).kneighbors(X)
                rY, rX = radius_k(YV), radius_k(X)
                agree = gX[iYX[:, 0]] == gY
                if shY.any():
                    ev[f"{nm}_nn_agree_target_shared"] = float(agree[shY].mean())
                    ev[f"{nm}_aligned_target_shared"] = float((dYX[:, 0] < rY)[shY].mean())
                if (~shY).any():
                    ev[f"{nm}_aligned_target_unshared"] = float((dYX[:, 0] < rY)[~shY].mean())
                if (~shX).any():
                    ev[f"{nm}_aligned_source_unshared"] = float((dXY[:, 0] < rX)[~shX].mean())
                if shX.any():
                    ev[f"{nm}_aligned_source_shared"] = float((dXY[:, 0] < rX)[shX].mean())
            rec["E_full"] = ev
        if c is not None:
            rec["G6"] = regional_consistency(X, Y, c)
        (out / "gate.json").write_text(json.dumps(rec, indent=1, default=float))
    else:
        shift, anchors, gcopy = gd.gate_copy(X, Y)
        assert float(gcopy["w"]) == float(row["w_prod"]), "production gate differs from stage 1"
        if anchors is None or len(anchors[0]) < 5:
            # production with the gate open and < 5 anchors: Y - w * shift (global); shift = zeros when no MNN pair
            disp = np.broadcast_to(np.asarray(shift, Y.dtype), Y.shape).copy(); rec["global_fallback"] = True
            Ylocal = Y - disp
        else:
            Ylocal = gd.local_shift(Y, shift, anchors); disp = Y - Ylocal
        if task == "fit_off":
            wt = 0.0
        elif task == "fit_on":
            wt = 1.0
        else:
            wt = float(task[5:])
        Yf = Ylocal if wt == 1.0 else (Y - wt * disp if wt > 0 else Y.copy())
        Xf = X
        rec |= {"applied_strength": wt, "anchors": 0 if anchors is None else int(len(anchors[0])),
                "corrected_Y_sha": sha(Yf), "source_unchanged": bool(np.array_equal(Xf, X)),
                "disp_norm_median": float(np.median(np.linalg.norm(wt * disp, axis=1))),
                "base_X_sha_before_fit": sha(X), "base_Y_sha_before_fit": sha(Y)}
        assert rec["base_X_sha_before_fit"] == row["exp_X_sha"] and rec["base_Y_sha_before_fit"] == row["exp_Y_sha"]
        args = wk.fit_args("splatter", "cpu", fit_workers); rec["fit_args"] = args
        work = Path(os.environ.get("DIAG_SCRATCH", "/tmp")) / f"dd_{os.getpid()}"
        code, log, run = v3.fit(Xf, Yf, cos, {"source": S.obs.copy(), "target": T.obs.copy()}, man, i, args, work)
        if code != 0 or run is None:
            (out / "fit.log").write_text(log[-20000:]); (out / "FAILED").write_text("")
            (out / "record.json").write_text(json.dumps(rec, indent=1, default=float)); shutil.rmtree(work, ignore_errors=True); return
        base = {"stage": "decision_diag", "level": row["level"], "replicate": int(row["replicate"]), "case": row["case"],
                "pair_id": row["pair_id"], "config_id": row["config_id"], "arm": task, "seconds": round(time.perf_counter() - t0, 2),
                "applied_strength": wt}
        pd.DataFrame(lb.score(run, truth, base)).to_csv(out / "score.tsv", sep="\t", index=False)
        rec["mass"] = group_mass_cmr(run, truth, out)
        for f in ("pair_metrics.csv", "run.json"):
            shutil.copy2(run / f, out / f)
        shutil.rmtree(work, ignore_errors=True)
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text(json.dumps({"seconds": round(time.perf_counter() - t0, 1)}))


def group_mass_cmr(run: Path, truth: pd.DataFrame, out: Path) -> dict:
    """M4-E retained-block group mass (coupling x outer(retained source, retained target), the block lb.score uses for
    asserted mass) and Correct-group Mass Recovery with A_g = n_g / n, B_g = m_g / m (Figure 2's metric 2)."""
    from mass_recovery import group_mass_matrix, recovery_from_group_mass
    f = run / "cell_confidence.csv"
    cells = pd.read_csv(f if f.exists() else run / "cell_confidence.csv.gz")
    c = cells[cells.method == "M4-E"]
    tr = truth.set_index(["side", "observation_id"])
    sc, tc = c[c.side == "source"], c[c.side == "target"]
    gs = tr.reindex(pd.MultiIndex.from_frame(sc[["side", "observation_id"]])).group.astype(str).to_numpy()
    gt = tr.reindex(pd.MultiIndex.from_frame(tc[["side", "observation_id"]])).group.astype(str).to_numpy()
    P = np.load(run / "coupling_m4e.npz")["coupling"]
    assert P.shape == (len(sc), len(tc))
    blk = P * np.outer(sc.retained.to_numpy(bool), tc.retained.to_numpy(bool))
    M = group_mass_matrix(blk, gs, gt)
    A = pd.Series(1.0 / len(gs), index=range(len(gs))).groupby(gs).sum()
    B = pd.Series(1.0 / len(gt), index=range(len(gt))).groupby(gt).sum()
    cmr, tab = recovery_from_group_mass(M, A, B)
    M.to_csv(out / "group_mass_m4e_block.tsv", sep="\t")
    return {"cmr": cmr, "transported_mass": float(P.sum()), "asserted_mass": float(blk.sum()),
            "correct_group_mass": float(tab.correct_mass.sum()) if len(tab) else 0.0}


def gate_stats_ref(X, s: int) -> float:
    rng = np.random.default_rng(s); o = rng.permutation(len(X)); h = len(X) // 2
    r = fc.credible(X[o[:h]], X[o[h:2 * h]]); return 0.0 if r is None else r["obs"]


def gate_stats_dis(X, s: int) -> dict:
    from sklearn.cluster import KMeans
    lab = KMeans(n_clusters=2, n_init=10, random_state=s).fit(X).labels_
    n0, n1 = int((lab == 0).sum()), int((lab == 1).sum())
    if min(n0, n1) <= 21:
        return {"dis": 0.0, "sizes": [n0, n1]}
    dd = fc.credible(X[lab == 0], X[lab == 1])
    return {"dis": 0.0 if dd is None else dd["obs"], "sizes": sorted([n0, n1])}


def _one(args):
    row, fw = args
    try:
        run_task(row, fw)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("worklist", "run"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--stage1", type=Path)
    p.add_argument("--procs", type=int, default=36)
    p.add_argument("--fit-workers", type=int, default=4)
    a = p.parse_args()
    if a.stage == "worklist":
        worklist(a.out, a.stage1); return
    from multiprocessing import get_context
    rows = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t").to_dict("records")
    rows = [r for r in rows if not (Path(r["out"]) / "DONE").exists()]
    rows.sort(key=lambda r: r["task"] == "gate")  # fits first (longer), gate tasks fill in
    with get_context("spawn").Pool(a.procs, maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(_one, [(r, a.fit_workers) for r in rows]):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()

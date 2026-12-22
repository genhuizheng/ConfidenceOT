"""LOCAL PILOT (user 2026-12-21): Post-OT on the C2 standard cost after ConfidenceOT rejection. N = 200; diagnostic.
Stage 1 is unchanged (the selected-configuration ConfidenceOT fits and their gates); only the stage-2 matching uses the
C2 standard preprocessing of the Phase 2 Standard OT. ConfidenceOT code, gates, c and metrics are unchanged.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_post_ot_c2_20261221.py

C2 cost: otdb_common.coordinates(S, T, 20260925 + manifest index, "C2") (normalize_total 1e4, log1p, 2,000 HVG seurat
joint, scale max 10, PCA 50 arpack) and otdb_common.cost_matrix(..., cosine False, index) (squared Euclidean / median
pair scale): exactly the Phase 2 Standard OT path (p2_run.run_classical). eps = otdb_common.EPSILON (0.1) and
lambda = otdb_common.LAMBDA (1.0), as for the Phase 2 Entropic BOT / UOT; solved with confidenceot's fixed-gate
solvers (all gates open on the matrix passed).
Methods (gates: 'actual' = the selected-config fit's final M4-E gates; 'oracle' = ground truth, diagnostic only):
  Standard BOT (C2), Standard UOT (C2)          every cell; rejection by r < 0.5; whole coupling
  Original ConfidenceOT-BOT / -UOT              RR block on the selected-config cost (stored; oracle: one fixed-gate
                                                M4-E transport solve, as in PLAN sections 12-16)
  CoT-BOT + Post-BOT (C2)                       BOT-fit gates; balanced on C2[retained, retained], a' = a M_R / R_S,
                                                b' = b M_R / R_T, M_R = min(R_S, R_T)
  CoT-UOT + Post-UOT (C2)                       UOT-fit gates; KL-UOT on C2[retained, retained], nominal a, b
  CoT-UOT + Post-BOT (C2)                       UOT-fit gates; balanced as above
Cell order of the C2 coordinates is checked against the fits' cell_confidence order. Readouts as pilot_post_ot.
Writes results/.../pilot_bot_mass_20261221/post_ot_c2/PILOT_post_ot_c2.tsv and prob_*.npz.
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pilot_bot_mass_20261221 as pb  # noqa: E402
import pilot_mass_mechanism_20261221 as pm  # noqa: E402
from pilot_post_est_20261221 import mass_readout  # noqa: E402
from pilot_post_est_v2_20261221 import normalise  # noqa: E402
from pilot_post_ot_20261221 import fit_info  # noqa: E402

ROOT = pm.ROOT
OUT = ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_bot_mass_20261221"
DEST = OUT / "post_ot_c2"


def c2_cost(row):
    import anndata as ad
    import otdb_common as oc
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    path = lambda p: Path(str(p).replace("\\", "/")) if Path(str(p)).is_absolute() else ROOT / str(p).replace("\\", "/")  # noqa: E731
    S, T = ad.read_h5ad(path(r.source_h5ad)), ad.read_h5ad(path(r.target_h5ad))
    X, Y, _, cos = oc.coordinates(S, T, 20260925 + i, "C2")
    C, *_ = oc.cost_matrix(X, Y, cos, i)
    pre = lambda smp, n: n if str(n).startswith(f"{smp}:") else f"{smp}:{n}"  # noqa: E731
    ids_s = [pre(r.source_sample, n) for n in S.obs_names]; ids_t = [pre(r.target_sample, n) for n in T.obs_names]
    return np.asarray(C, np.float64), ids_s, ids_t, oc.EPSILON, oc.LAMBDA


def main():
    os.chdir(ROOT)
    DEST.mkdir(parents=True, exist_ok=True)
    from confidenceot._cpu_balanced import solve_fixed_bidirectional_balanced_ot as sbal
    from confidenceot._cpu_uot import solve_fixed_bidirectional_uot as suot
    res = []
    for row in pb.units(OUT):
        info = {"BOT": fit_info(row, "fits"), "UOT": fit_info(row, "fits_uot")}
        cc0 = info["BOT"]["cc"]
        cs_, ct_ = cc0[cc0.side == "source"], cc0[cc0.side == "target"]
        C2, ids_s, ids_t, eps2, lam2 = c2_cost(row)
        assert list(cs_.observation_id) == ids_s and list(ct_.observation_id) == ids_t, "cell order differs"
        for bb in ("UOT",):
            cu = info[bb]["cc"]
            assert list(cu[cu.side == "source"].observation_id) == ids_s and list(cu[cu.side == "target"].observation_id) == ids_t
        tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
        trs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))]; trt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))]
        gs, gt = trs.group.to_numpy(), trt.group.to_numpy()
        pos_s, pos_t = trs.should_reject.astype(bool).to_numpy(), trt.should_reject.astype(bool).to_numpy()
        shared = sorted(set(gs[~pos_s]) & set(gt[~pos_t]))
        n, m = len(gs), len(gt)
        a, b = np.full(n, 1 / n), np.full(m, 1 / m)
        case = row["biological_case"]
        same = gs[:, None] == gt[None, :]

        def rej_metrics(rs, rt):
            f1 = pb.rejection_f1(rs, pos_s) if case == "population_lost" else (pb.rejection_f1(rt, pos_t) if case == "population_emerged" else np.nan)
            frr = float(np.mean([(rs & ~pos_s).sum() / max(1, (~pos_s).sum()), (rt & ~pos_t).sum() / max(1, (~pos_t).sum())])) if case == "all_shared" else np.nan
            return f1, frr

        def add(method, gate, Q, sg, tg, rs, rt, secs, full=False):
            f1, frr = rej_metrics(rs, rt)
            ro = mass_readout(Q, np.ones(n, bool) if full else sg, np.ones(m, bool) if full else tg, gs, gt, shared, a, b)
            res.append({"level": row["level"], "case": case, "gate": gate, "method": method,
                        "mnn_gate_open": info["BOT"]["open"], "source_rejected": int(rs.sum()), "target_rejected": int(rt.sum()),
                        "rejection_f1": f1, "case1_frr": frr, **ro, "off_group_mass": float(Q.sum() - Q[same].sum()),
                        "extra_seconds": secs})
            return f1, frr

        ones_n, ones_m = np.ones(n, bool), np.ones(m, bool)
        t0 = time.perf_counter()
        PB = np.asarray(sbal(C2, ones_n, ones_m, rejection_cost=1.0, epsilon=eps2, max_iterations=200_000).coupling, float)
        tb = time.perf_counter() - t0; t0 = time.perf_counter()
        PU = np.asarray(suot(C2, ones_n, ones_m, rejection_cost=1.0, epsilon=eps2, lambda_a=lam2, lambda_b=lam2,
                             max_iterations=200_000).coupling, float)
        tu = time.perf_counter() - t0
        for gate in ("actual", "oracle"):
            add("Standard BOT (C2)", gate, PB, None, None, PB.sum(1) * n < 0.5, PB.sum(0) * m < 0.5, tb, full=True)
            add("Standard UOT (C2)", gate, PU, None, None, PU.sum(1) * n < 0.5, PU.sum(0) * m < 0.5, tu, full=True)
            stage = {}
            for bb in ("BOT", "UOT"):
                I = info[bb]
                if gate == "actual":
                    sg = I["cc"][I["cc"].side == "source"].retained.astype(bool).to_numpy()
                    tg = I["cc"][I["cc"].side == "target"].retained.astype(bool).to_numpy()
                    P = I["P"]
                else:
                    sg, tg = ~pos_s, ~pos_t
                    P = np.asarray((sbal(I["C"], sg, tg, rejection_cost=I["c"], epsilon=I["eps"], max_iterations=200_000)
                                    if bb == "BOT" else suot(I["C"], sg, tg, rejection_cost=I["c"], epsilon=I["eps"],
                                                             lambda_a=I["lam"][0], lambda_b=I["lam"][1], max_iterations=200_000)).coupling, float)
                if not sg.any() or not tg.any():
                    sg, tg = np.zeros(n, bool), np.zeros(m, bool)
                O = np.zeros_like(P); O[np.ix_(sg, tg)] = P[np.ix_(sg, tg)]
                f1, frr = add(f"Original ConfidenceOT-{bb}", gate, O, sg, tg, ~sg, ~tg, 0.0)
                stage[bb] = (sg, tg, f1, frr)
            for gb, post in (("BOT", "BOT"), ("UOT", "UOT"), ("UOT", "BOT")):
                sg, tg, f1_0, frr_0 = stage[gb]
                Q = np.zeros((n, m)); t0 = time.perf_counter()
                if sg.any() and tg.any():
                    Cb = C2[np.ix_(sg, tg)]
                    os_, ot_ = np.ones(sg.sum(), bool), np.ones(tg.sum(), bool)
                    if post == "BOT":
                        RS, RT = sg.sum() / n, tg.sum() / m; MR = min(RS, RT)
                        Qb = sbal(Cb, os_, ot_, rejection_cost=1.0, epsilon=eps2, source_weights=a[sg] * MR / RS,
                                  target_weights=b[tg] * MR / RT, normalize_weights=False, max_iterations=200_000).coupling
                    else:
                        Qb = suot(Cb, os_, ot_, rejection_cost=1.0, epsilon=eps2, lambda_a=lam2, lambda_b=lam2,
                                  source_weights=a[sg], target_weights=b[tg], normalize_weights=False, max_iterations=200_000).coupling
                    Q[np.ix_(sg, tg)] = np.asarray(Qb, float)
                secs = time.perf_counter() - t0
                name = f"CoT-{gb} + Post-{post} (C2)"
                f1, frr = add(name, gate, Q, sg, tg, ~sg, ~tg, secs)
                assert (np.isnan(f1) and np.isnan(f1_0)) or f1 == f1_0
                assert (np.isnan(frr) and np.isnan(frr_0)) or frr == frr_0
                np.savez_compressed(DEST / f"prob_{row['level']}__{case}__CoT-{gb}_Post-{post}_C2__{gate}.npz",
                                    source_to_target=normalise(Q, 1), target_to_source=normalise(Q, 0),
                                    source_retained=sg, target_retained=tg)
        print(row["level"], case, "done", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(DEST / "PILOT_post_ot_c2.tsv", sep="\t", index=False)
    print("rows", len(t))


if __name__ == "__main__":
    main()

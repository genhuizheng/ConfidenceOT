"""LOCAL PILOT (user 2026-12-21): Post-OT refinement after ConfidenceOT rejection. N = 200; diagnostic only.
ConfidenceOT core code, objective, gates, preprocessing, cost scale, c and the metrics are unchanged; nothing is
overwritten.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_post_ot_20261221.py

Units: the 9 local units (N = 200, replicate 1; L0, L5, L6 S0.25 x Case 1 / lost / emerged). Per backbone the stored
production fit supplies the base cost C (rebuilt), the calibrated c, eps, lambda and the final M4-E gates.
Gates: 'actual' = the fit's final M4-E gates (effective rule); 'oracle' = ground truth (diagnostic only, not
ConfidenceOT; its 'original' ConfidenceOT coupling is one fixed-gate M4-E transport solve, as in PLAN sections 12-15).
Methods (each on the base cost of the corresponding ConfidenceOT fit):
  Standard BOT / Standard UOT        every cell; rejection by r < 0.5; Mass-F1 on the whole coupling (frozen rule)
  Original ConfidenceOT-BOT / -UOT   retained x retained block of the stage-1 coupling
  CoT-BOT + Post-BOT                 BOT gates; balanced OT on C[retained, retained] with a' = a M_R / R_S,
                                     b' = b M_R / R_T, M_R = min(R_S, R_T) (never scaled to 1)
  CoT-UOT + Post-UOT                 UOT gates; KL-UOT on C[retained, retained] with the truncated nominal a, b and
                                     the fit's eps and lambda (normalize_weights = False)
  CoT-UOT + Post-BOT                 UOT gates; balanced as above
  Post-OT couplings are mapped back to the full cell space with every rejected-related entry 0; an empty retained
  side returns the zero coupling. Rejection F1 / FRR of a Post-OT method are those of its stage-1 gates (asserted).
Readouts: Rejection F1, Case 1 FRR, Mass-F1 / precision / recall, TP_m, M*, total transported, off-group mass
(transported mass not between same-population cells, a diagnostic view of FP), source / target marginal deviation and
excess over nominal capacity on retained cells, extra seconds (the Post-OT solve only).
Writes results/.../pilot_bot_mass_20261221/post_ot/PILOT_post_ot.tsv and prob_<unit>_<method>_<gate>.npz
(row- and column-normalised matching probabilities of each Post-OT coupling).
"""
from __future__ import annotations

import json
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

ROOT = pm.ROOT
OUT = ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_bot_mass_20261221"
DEST = OUT / "post_ot"


def fit_info(row, sub):
    fd = OUT / sub / Path(row["out"]).name
    assert (fd / "DONE").exists(), fd
    rec = json.loads((fd / "record.json").read_text()); run = json.loads((fd / "run.json").read_text())
    fa = rec["fit_args"]
    XE, Yf, cos, is_open = pm.coordinates(row)
    X, Y = XE.copy(), Yf.copy()
    if cos:
        X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
    C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
    cc = pd.read_csv(fd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
    return {"C": C, "c": float(run["rejection_cost"]), "eps": float(fa[fa.index("--epsilon") + 1]),
            "lam": (float(fa[fa.index("--lambda-a") + 1]), float(fa[fa.index("--lambda-b") + 1])),
            "P": np.load(fd / "coupling_m4e.npz")["coupling"].astype(np.float64), "cc": cc, "open": is_open}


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
            off = float(Q.sum() - Q[same].sum())
            res.append({"level": row["level"], "case": case, "gate": gate, "method": method,
                        "mnn_gate_open": info["BOT"]["open"], "source_rejected": int(rs.sum()), "target_rejected": int(rt.sum()),
                        "rejection_f1": f1, "case1_frr": frr, **ro, "off_group_mass": off, "extra_seconds": secs})
            return f1, frr

        for bb in ("BOT", "UOT"):   # standard OT on that backbone's base cost, gate-independent
            I = info[bb]; C = I["C"]
            t0 = time.perf_counter()
            Ps = (sbal(C, np.ones(n, bool), np.ones(m, bool), rejection_cost=I["c"], epsilon=I["eps"], max_iterations=200_000)
                  if bb == "BOT" else suot(C, np.ones(n, bool), np.ones(m, bool), rejection_cost=I["c"], epsilon=I["eps"],
                                           lambda_a=I["lam"][0], lambda_b=I["lam"][1], max_iterations=200_000)).coupling
            Ps = np.asarray(Ps, float)
            for gate in ("actual", "oracle"):
                add(f"Standard {bb}", gate, Ps, None, None, Ps.sum(1) * n < 0.5, Ps.sum(0) * m < 0.5, time.perf_counter() - t0, full=True)
        for gate in ("actual", "oracle"):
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
                I = info[gb]; C = I["C"]
                Q = np.zeros((n, m))
                t0 = time.perf_counter()
                if sg.any() and tg.any():
                    Cb = C[np.ix_(sg, tg)]
                    ones_s, ones_t = np.ones(sg.sum(), bool), np.ones(tg.sum(), bool)
                    if post == "BOT":
                        RS, RT = sg.sum() / n, tg.sum() / m; MR = min(RS, RT)
                        Qb = sbal(Cb, ones_s, ones_t, rejection_cost=I["c"], epsilon=I["eps"], source_weights=a[sg] * MR / RS,
                                  target_weights=b[tg] * MR / RT, normalize_weights=False, max_iterations=200_000).coupling
                    else:
                        Qb = suot(Cb, ones_s, ones_t, rejection_cost=I["c"], epsilon=I["eps"], lambda_a=I["lam"][0],
                                  lambda_b=I["lam"][1], source_weights=a[sg], target_weights=b[tg], normalize_weights=False,
                                  max_iterations=200_000).coupling
                    Q[np.ix_(sg, tg)] = np.asarray(Qb, float)
                secs = time.perf_counter() - t0
                name = f"CoT-{gb} + Post-{post}"
                f1, frr = add(name, gate, Q, sg, tg, ~sg, ~tg, secs)
                assert (np.isnan(f1) and np.isnan(f1_0)) or f1 == f1_0
                assert (np.isnan(frr) and np.isnan(frr_0)) or frr == frr_0
                np.savez_compressed(DEST / f"prob_{row['level']}__{case}__{name.replace(' ', '').replace('+', '_')}__{gate}.npz",
                                    source_to_target=normalise(Q, 1), target_to_source=normalise(Q, 0),
                                    source_retained=sg, target_retained=tg)
        print(row["level"], case, "done", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(DEST / "PILOT_post_ot.tsv", sep="\t", index=False)
    print("rows", len(t))


if __name__ == "__main__":
    main()

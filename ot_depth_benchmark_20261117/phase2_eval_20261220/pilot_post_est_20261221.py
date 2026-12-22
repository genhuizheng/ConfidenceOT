"""LOCAL PILOT (user 2026-12-21): can the converged ConfidenceOT-BOT duals re-estimate retained-cell matching without
re-solving OT? N = 200, BOT, fixed gates. Diagnostic only; the objective, gates, c, preprocessing and metrics are unchanged.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_post_est_20261221.py

Under fixed gates, the library's balanced solver returns pi_ij = a_i b_j exp(u_i + v_j - Ctilde_ij / eps), with
Ctilde = C on retained x retained and c on pairs touching a rejected cell, and u, v the log scalings
(log_source_scaling, log_target_scaling). This convention is checked by rebuilding pi from (a, b, u, v, Ctilde, eps).
Readouts compared:
  original_RR     the retained x retained block of pi (the frozen ConfidenceOT readout)
  postest_source  Q_ij = a_i softmax_{j in retained targets}(log b_j + v_j - C_ij / eps), retained sources only:
                  the M4-R counterfactual row distribution (_counterfactual_losses) restricted to retained targets.
                  One pass, no iteration. Exact source marginal; the target marginal is NOT constrained (a
                  semi-coupling, not a coupling)
  postest_target  the same from the target side: Q_ij = b_j softmax_{i in retained sources}(log a_i + u_i - C_ij / eps)
  post_OT         one balanced Sinkhorn solve on the retained block, marginals = the retained a_i, b_j scaled to the
                  common total min(R_S, R_T) before solving (iterative: a full OT; control only)
Gates: 'fit' = the production fit's final M4-E gates; 'oracle' = ground truth (diagnostic only, not ConfidenceOT).
Readouts (frozen Mass-F1 definitions on the original scale; TP_m caps each group at min(A_g, B_g), so mass above a
target's capacity counts as FP): Mass-F1, precision, recall, TP_m, M_eff = total of the readout matrix, source /
target marginal deviation over retained cells (max |row - a_i|, max |col - b_j|, total excess over capacity),
RJ / JR of the original coupling, extra seconds.
Writes results/.../pilot_bot_mass_20261221/PILOT_post_est.tsv.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pilot_bot_mass_20261221 as pb  # noqa: E402
import pilot_mass_mechanism_20261221 as pm  # noqa: E402

ROOT = pm.ROOT
OUT = ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_bot_mass_20261221"


def mass_readout(Q, ret_s, ret_t, gs, gt, shared, a, b):
    A = {g: float(a[gs == g].sum()) for g in shared}; B = {g: float(b[gt == g].sum()) for g in shared}
    tp = mstar = 0.0
    for g in shared:
        mg = float(Q[np.ix_(ret_s & (gs == g), ret_t & (gt == g))].sum())
        tp += min(mg, A[g], B[g]); mstar += min(A[g], B[g])
    m_eff = float(Q.sum())
    row, col = Q.sum(1), Q.sum(0)
    return {"mass_f1": 2 * tp / (m_eff + mstar) if m_eff + mstar > 0 else np.nan,
            "mass_precision": tp / m_eff if m_eff > 0 else np.nan, "mass_recall": tp / mstar if mstar > 0 else np.nan,
            "correct_mass_TP_m": tp, "matchable_mass_M_star": mstar, "effective_mass_M_eff": m_eff,
            "src_marg_maxdev": float(np.abs(row[ret_s] - a[ret_s]).max()) if ret_s.any() else np.nan,
            "tgt_marg_maxdev": float(np.abs(col[ret_t] - b[ret_t]).max()) if ret_t.any() else np.nan,
            "src_excess_over_capacity": float(np.clip(row[ret_s] - a[ret_s], 0, None).sum()),
            "tgt_excess_over_capacity": float(np.clip(col[ret_t] - b[ret_t], 0, None).sum()),
            "mass_on_rejected": float(Q[~ret_s].sum() + Q[:, ~ret_t].sum() - Q[np.ix_(~ret_s, ~ret_t)].sum())}


def main():
    os.chdir(ROOT)
    from confidenceot._cpu_balanced import solve_fixed_bidirectional_balanced_ot
    res = []
    for row in pb.units(OUT):
        fd = Path(row["out"]); rec = json.loads((fd / "record.json").read_text()); run = json.loads((fd / "run.json").read_text())
        fa = rec["fit_args"]; assert fa[fa.index("--backbone") + 1] == "balanced"
        eps = float(fa[fa.index("--epsilon") + 1]); c = float(run["rejection_cost"])
        cc = pd.read_csv(fd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
        cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
        tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
        trs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))]; trt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))]
        gs, gt = trs.group.to_numpy(), trt.group.to_numpy()
        pos_s, pos_t = trs.should_reject.astype(bool).to_numpy(), trt.should_reject.astype(bool).to_numpy()
        shared = sorted(set(gs[~pos_s]) & set(gt[~pos_t]))
        XE, Yf, cos, is_open = pm.coordinates(row)
        X, Y = XE.copy(), Yf.copy()
        if cos:
            X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
        C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
        n, m = C.shape
        a, b = np.full(n, 1 / n), np.full(m, 1 / m)
        Pstored = np.load(fd / "coupling_m4e.npz")["coupling"].astype(np.float64)
        gates = {"fit": (cs_.retained.astype(bool).to_numpy(), ct_.retained.astype(bool).to_numpy()),
                 "oracle": (~pos_s, ~pos_t)}
        for gname, (sg, tg) in gates.items():
            if not sg.any() or not tg.any():
                res.append({"level": row["level"], "case": row["biological_case"], "gate": gname, "readout": "(empty gate)"}); continue
            t0 = time.perf_counter()
            sol = solve_fixed_bidirectional_balanced_ot(C, sg, tg, rejection_cost=c, epsilon=eps, max_iterations=200_000)
            t_base = time.perf_counter() - t0
            P = np.asarray(sol.coupling, float); u, v = np.asarray(sol.log_source_scaling), np.asarray(sol.log_target_scaling)
            Ct = np.where(sg[:, None] & tg[None, :], C, c)
            rebuilt = a[:, None] * b[None, :] * np.exp(u[:, None] + v[None, :] - Ct / eps)
            rebuild_err = float(np.abs(rebuilt - P).max())
            key = {"level": row["level"], "case": row["biological_case"], "gate": gname, "mnn_gate_open": is_open,
                   "source_rejected": int((~sg).sum()), "target_rejected": int((~tg).sum()),
                   "coupling_rebuild_maxabs": rebuild_err,
                   "vs_stored_maxabs": float(np.abs(P - Pstored).max()) if gname == "fit" else np.nan,
                   "orig_M_RJ": float(P[np.ix_(sg, ~tg)].sum()), "orig_M_JR": float(P[np.ix_(~sg, tg)].sum()),
                   "base_solve_seconds": t_base}
            QRR = np.zeros_like(P); QRR[np.ix_(sg, tg)] = P[np.ix_(sg, tg)]
            res.append(key | {"readout": "original_RR", "extra_seconds": 0.0} | mass_readout(QRR, sg, tg, gs, gt, shared, a, b))
            t0 = time.perf_counter()
            L = np.log(b[tg])[None, :] + v[tg][None, :] - C[np.ix_(sg, tg)] / eps
            Qs = np.zeros_like(P); Qs[np.ix_(sg, tg)] = a[sg][:, None] * np.exp(L - logsumexp(L, axis=1, keepdims=True))
            ts = time.perf_counter() - t0
            res.append(key | {"readout": "postest_source", "extra_seconds": ts} | mass_readout(Qs, sg, tg, gs, gt, shared, a, b))
            t0 = time.perf_counter()
            L = np.log(a[sg])[:, None] + u[sg][:, None] - C[np.ix_(sg, tg)] / eps
            Qt = np.zeros_like(P); Qt[np.ix_(sg, tg)] = b[tg][None, :] * np.exp(L - logsumexp(L, axis=0, keepdims=True))
            tt = time.perf_counter() - t0
            res.append(key | {"readout": "postest_target", "extra_seconds": tt} | mass_readout(Qt, sg, tg, gs, gt, shared, a, b))
            t0 = time.perf_counter()
            tot = min(sg.sum() / n, tg.sum() / m)
            wa = a[sg] * tot / (sg.sum() / n); wb = b[tg] * tot / (tg.sum() / m)
            Qo = np.zeros_like(P)
            Qo[np.ix_(sg, tg)] = solve_fixed_bidirectional_balanced_ot(
                C[np.ix_(sg, tg)], np.ones(sg.sum(), bool), np.ones(tg.sum(), bool), rejection_cost=c, epsilon=eps,
                source_weights=wa, target_weights=wb, normalize_weights=False, max_iterations=200_000).coupling
            to = time.perf_counter() - t0
            res.append(key | {"readout": "post_OT (iterative)", "extra_seconds": to} | mass_readout(Qo, sg, tg, gs, gt, shared, a, b))
        print(row["level"], row["biological_case"], "done", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(OUT / "PILOT_post_est.tsv", sep="\t", index=False)
    pd.set_option("display.width", 300)
    print(t[["level", "case", "gate", "readout", "mnn_gate_open", "source_rejected", "target_rejected", "mass_f1",
             "mass_precision", "mass_recall", "effective_mass_M_eff", "src_marg_maxdev", "tgt_marg_maxdev",
             "tgt_excess_over_capacity", "src_excess_over_capacity", "orig_M_RJ", "orig_M_JR", "extra_seconds"]].round(4).to_string())
    print("max coupling rebuild error", t.coupling_rebuild_maxabs.max(), "; fit vs stored", t.vs_stored_maxabs.max())


if __name__ == "__main__":
    main()

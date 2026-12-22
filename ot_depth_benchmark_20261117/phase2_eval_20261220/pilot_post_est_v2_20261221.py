"""LOCAL PILOT (user 2026-12-21): post-estimation evaluated on the N = 200 units, ConfidenceOT-BOT and -UOT.
No OT is re-solved for the post-estimate, no Post-OT, no cost modification; the algorithm, gates, preprocessing and
metrics are unchanged.

    python ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_post_est_v2_20261221.py

Units: the 9 local units (N = 200, replicate 1; L0, L5, L6 S0.25 x Case 1 / lost / emerged).
Couplings:
  actual gates  the stored production M4-E coupling and final gates of each backbone (BOT: fits/, UOT: fits_uot/);
                effective rule (a side with nothing retained -> nothing retained)
  oracle gates  ground truth (diagnostic only, not ConfidenceOT): the original M4-E transport step under fixed oracle
                gates, i.e. one fixed-gate solve on the filtered cost with the fit's C, c, eps (and lambda for UOT), as
                in PLAN sections 12 and 14. This produces the oracle 'original' coupling; it is not a retained-block
                Post-OT.
Outputs per unit / backbone / gate:
  original     O = the retained x retained block of the coupling (rejected rows and columns zero)
  row_prob     P_row[i, j] = O[i, j] / sum_j O[i, j] on retained rows with mass (others zero)
  col_prob     P_col[i, j] = O[i, j] / sum_i O[i, j] on retained columns with mass (others zero)
  postest      the smaller retained side (R_S = retained source count / n vs R_T = retained target count / m; source on
               a tie) carries its nominal mass: Q = a_i P_row (source smaller) or b_j P_col (target smaller). Rows or
               columns with no retained mass stay zero; no mass is invented
  postest_rowmass (UOT diagnostic only, labelled): the same conditional rescaled to the mass each cell actually
               transported in the full coupling (sum over ALL partners) instead of its nominal mass, so that it
               recovers only the mass that went to rejected cells and not the UOT marginal relaxation
Readouts: Rejection F1 and Case 1 FRR (unchanged by construction), Mass-F1 / precision / recall (frozen definitions,
original denominator and mass scale; post-estimated values are reported in their own rows and never replace the
original), TP_m, M_eff = total of the matrix, source / target marginal deviation and excess over capacity on retained
cells; recovered mass split (postest - original) into: from rejected-related transport (cell's full-coupling mass
minus its RR mass) and from marginal relaxation (nominal mass minus full-coupling mass; 0 for BOT up to tolerance).
Writes results/.../pilot_bot_mass_20261221/post_est_v2/PILOT_post_est_v2.tsv and prob_<unit>_<backbone>_<gate>.npz.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pilot_bot_mass_20261221 as pb  # noqa: E402
import pilot_mass_mechanism_20261221 as pm  # noqa: E402
from pilot_post_est_20261221 import mass_readout  # noqa: E402

ROOT = pm.ROOT
OUT = ROOT / "results/ot_depth_benchmark_20261117/phase2_eval_20261220/pilot_bot_mass_20261221"
DEST = OUT / "post_est_v2"


def normalise(O, axis):
    s = O.sum(axis=axis, keepdims=True)
    P = np.zeros_like(O)
    np.divide(O, s, out=P, where=s > 0)
    return P


def main():
    os.chdir(ROOT)
    DEST.mkdir(parents=True, exist_ok=True)
    from confidenceot._cpu_balanced import solve_fixed_bidirectional_balanced_ot
    from confidenceot._cpu_uot import solve_fixed_bidirectional_uot
    res = []
    for row in pb.units(OUT):
        for bb, sub in (("BOT", "fits"), ("UOT", "fits_uot")):
            fd = OUT / sub / Path(row["out"]).name
            assert (fd / "DONE").exists(), fd
            rec = json.loads((fd / "record.json").read_text()); run = json.loads((fd / "run.json").read_text())
            fa = rec["fit_args"]
            eps = float(fa[fa.index("--epsilon") + 1]); c = float(run["rejection_cost"])
            lam_a, lam_b = float(fa[fa.index("--lambda-a") + 1]), float(fa[fa.index("--lambda-b") + 1])
            cc = pd.read_csv(fd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
            cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
            tr = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
            trs = tr.loc[list(zip(["source"] * len(cs_), cs_.observation_id))]; trt = tr.loc[list(zip(["target"] * len(ct_), ct_.observation_id))]
            gs, gt = trs.group.to_numpy(), trt.group.to_numpy()
            pos_s, pos_t = trs.should_reject.astype(bool).to_numpy(), trt.should_reject.astype(bool).to_numpy()
            shared = sorted(set(gs[~pos_s]) & set(gt[~pos_t]))
            Pst = np.load(fd / "coupling_m4e.npz")["coupling"].astype(np.float64)
            n, m = Pst.shape
            a, b = np.full(n, 1 / n), np.full(m, 1 / m)
            for gname in ("actual", "oracle"):
                if gname == "actual":
                    sg, tg = cs_.retained.astype(bool).to_numpy(), ct_.retained.astype(bool).to_numpy()
                    P = Pst; is_open = None
                else:
                    sg, tg = ~pos_s, ~pos_t
                    XE, Yf, cos, is_open = pm.coordinates(row)
                    X, Y = XE.copy(), Yf.copy()
                    if cos:
                        X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
                    C = ((X[:, None, :] - Y[None, :, :]) ** 2).sum(-1) / float(run["cost_scale"])
                    if bb == "BOT":
                        P = solve_fixed_bidirectional_balanced_ot(C, sg, tg, rejection_cost=c, epsilon=eps, max_iterations=200_000).coupling
                    else:
                        P = solve_fixed_bidirectional_uot(C, sg, tg, rejection_cost=c, epsilon=eps, lambda_a=lam_a, lambda_b=lam_b,
                                                          max_iterations=200_000).coupling
                    P = np.asarray(P, float)
                empty = not sg.any() or not tg.any()
                if empty:
                    sg, tg = np.zeros(n, bool), np.zeros(m, bool)
                O = np.zeros_like(P); O[np.ix_(sg, tg)] = P[np.ix_(sg, tg)]
                Prow, Pcol = normalise(O, 1), normalise(O, 0)
                np.savez_compressed(DEST / f"prob_{row['level']}__{row['biological_case']}__{bb}__{gname}.npz",
                                    row_prob=Prow, col_prob=Pcol, source_retained=sg, target_retained=tg)
                RS, RT = sg.sum() / n, tg.sum() / m
                side = "source" if RS <= RT else "target"
                Q = a[:, None] * Prow if side == "source" else b[None, :] * Pcol
                f1 = pb.rejection_f1(~sg, pos_s) if row["biological_case"] == "population_lost" else \
                    (pb.rejection_f1(~tg, pos_t) if row["biological_case"] == "population_emerged" else np.nan)
                frr = float(np.mean([(~sg & ~pos_s).sum() / max(1, (~pos_s).sum()), (~tg & ~pos_t).sum() / max(1, (~pos_t).sum())])) \
                    if row["biological_case"] == "all_shared" else np.nan
                full_row, full_col = P.sum(1), P.sum(0)
                if side == "source":
                    has = sg & (O.sum(1) > 0)
                    from_rej = float((full_row[has] - O.sum(1)[has]).sum()); from_relax = float((a[has] - full_row[has]).sum())
                else:
                    has = tg & (O.sum(0) > 0)
                    from_rej = float((full_col[has] - O.sum(0)[has]).sum()); from_relax = float((b[has] - full_col[has]).sum())
                key = {"level": row["level"], "case": row["biological_case"], "backbone": bb, "gate": gname,
                       "mnn_gate_open": is_open, "effective_coupling_empty": empty, "source_rejected": int((~sg).sum()),
                       "target_rejected": int((~tg).sum()), "retained_mass_source": RS, "retained_mass_target": RT,
                       "postest_side": side, "rejection_f1": f1, "case1_frr": frr,
                       "M_RJ": float(P[np.ix_(sg, ~tg)].sum()), "M_JR": float(P[np.ix_(~sg, tg)].sum()),
                       "total_transported_full": float(P.sum())}
                res.append(key | {"readout": "original"} | mass_readout(O, sg, tg, gs, gt, shared, a, b))
                res.append(key | {"readout": "postest", "recovered_from_rejected": from_rej,
                                  "recovered_from_relaxation": from_relax} | mass_readout(Q, sg, tg, gs, gt, shared, a, b))
                if bb == "UOT":
                    Qr = full_row[:, None] * Prow if side == "source" else full_col[None, :] * Pcol
                    res.append(key | {"readout": "postest_rowmass (UOT diagnostic: rejected-related only)",
                                      "recovered_from_rejected": from_rej, "recovered_from_relaxation": 0.0}
                               | mass_readout(Qr, sg, tg, gs, gt, shared, a, b))
        print(row["level"], row["biological_case"], "done", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(DEST / "PILOT_post_est_v2.tsv", sep="\t", index=False)
    pd.set_option("display.width", 320)
    print(t[["level", "case", "backbone", "gate", "readout", "source_rejected", "target_rejected", "postest_side",
             "rejection_f1", "case1_frr", "mass_f1", "mass_precision", "mass_recall", "correct_mass_TP_m",
             "effective_mass_M_eff", "src_marg_maxdev", "tgt_marg_maxdev", "src_excess_over_capacity",
             "tgt_excess_over_capacity", "recovered_from_rejected", "recovered_from_relaxation"]].round(3).to_string())


if __name__ == "__main__":
    main()

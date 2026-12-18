"""L4 vs L5 read-only decomposition of the M4-E gate decision (user 2026-12-18). No OT fit, no truth change.

    python emerged_decomp.py run --out OUT --procs 18

Units: L4_batch_perturb and L5_batch_perturb_imbalance x rep 1-3 x all_shared / population_lost / population_emerged x the
two representations (36), each the grid's production fit (v3_grid_20261104, production gate state, production correction
re-applied by run_local_benchmark.correct on the recomputed frozen coordinates).

Mathematics (exact for the saved terminal coupling; verified per unit):
  KL-UOT with the filtered cost  Ct_ij = C_ij if (src_i and tgt_j retained) else c  gives
      pi_ij = A_i B_j exp(-Ct_ij / eps),   A_i = a_i u_i,  B_j = b_j v_j          (traditional_ot.unbalanced._solve_uot)
  so log pi_ij + Ct_ij / eps is additive (rank-1 check, residual reported) and log A_i is recovered up to a constant.
  Terminal (reported) target coefficient, M4-E:  K_j = sum_i pi_ij d_i (C_ij - c)            (d = source gate)
      = S_j (Cs_j - c) + X_j (Cx_j - c),   S_j / X_j = same- / cross-group partner mass,
        Cs_j / Cx_j = their mass-weighted mean costs;  K_j < 0 <=> retained (checked against the cell table).
  For a REJECTED target j the terminal column is solved at the flat cost c, so pi_.j is not proximity-weighted. The
  proximity form at the same terminal source potentials is
      q_ij = d_i A_i exp(-C_ij / eps) / Z_j,   L_j = sum_i q_ij C_ij = fs_j Cs'_j + (1 - fs_j) Cx'_j,
  which for a retained j equals pi_.j d / S_j exactly (B_j cancels), so retained and rejected cells are decomposed on the
  same footing. sign(L_j - c) is the M4-E coefficient sign j would have if it were retained at the terminal potentials.
  Attribution of a target cell with L_j > c:  same-group cost alone exceeds c (Cs'_j > c)  vs  cross-group transport
  flips it (Cs'_j <= c < L_j); threshold: compare L_j with the other level's c (same rep / case / representation).
  Marginals: actual column mass / initial b_j (full coupling and retained block), row mass / a_i likewise.
Truth (groups, perturbation_truth) is used only for this retrospective decomposition.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
import json
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gate_diag as gd  # noqa: E402

ROOT = Path("/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/gate_diagnosis_20261218")
GRID = "/scratch/10119/ghzheng/OT_project/v3_grid_20261104/splatter/rows"
LEVELS = ("L4_batch_perturb", "L5_batch_perturb_imbalance")
BCS = ("all_shared", "population_lost", "population_emerged")


def coords_with_hvg(cid, S, T, seed, v3):
    """gate_diag.coordinates, also returning the selected feature names."""
    import scipy.sparse as sp
    import rb_common as rb
    spec, n_pcs, scale, cos = gd.spec_of(cid, v3)
    se, te, _, _ = v3.fc.encode_sides(spec, S, T)
    joint = sp.vstack([sp.csr_matrix(se.X), sp.csr_matrix(te.X)], format="csr"); n = se.n_obs
    n_hvg = int(spec["H"]) if spec["encoding"] == "rankhvg" else v3.fc.N_HVG
    P, sel = rb.pca_coordinates(joint, n_hvg, n_pcs, scale, cos, seed)
    return P[:n], P[n:], cos, list(np.asarray(se.var_names)[sel])


def side_decomp(P, C, c, eps, logA_or_B, gate_other, g_own, g_other, axis):
    """Per cell of one side. axis=0: target cells (columns); axis=1: source cells (rows)."""
    if axis == 1:
        P, C = P.T, C.T                      # now columns = source cells, rows = target cells
    d = gate_other.astype(float)[:, None]
    same = (g_other[:, None] == g_own[None, :])
    Pd = P * d
    S = (Pd * same).sum(0); Xm = (Pd * ~same).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        Cs = (Pd * same * C).sum(0) / S; Cx = (Pd * ~same * C).sum(0) / Xm
    K = (Pd * (C - c)).sum(0)
    Ks = (Pd * same * (C - c)).sum(0); Kx = (Pd * ~same * (C - c)).sum(0)
    # proximity form at the terminal potentials of the other side
    lw = logA_or_B[:, None] - C / eps
    lw = np.where(gate_other[:, None], lw, -np.inf)
    lw -= lw.max(0, keepdims=True)
    W = np.exp(lw); W /= W.sum(0, keepdims=True)
    fs = (W * same).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        Cs2 = (W * same * C).sum(0) / fs; Cx2 = (W * ~same * C).sum(0) / (1 - fs)
    L2 = (W * C).sum(0)
    return pd.DataFrame({"S_mass": S, "X_mass": Xm, "partner_mass": S + Xm, "same_frac": S / (S + Xm), "Cs": Cs, "Cx": Cx,
                         "K": K, "K_same": Ks, "K_cross": Kx, "col_mass": P.sum(0),
                         "prox_same_frac": fs, "prox_Cs": Cs2, "prox_Cx": Cx2, "prox_L": L2})


def run_unit(row: dict) -> None:
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    import v3_common as v3
    from confidenceot.preprocessing import squared_euclidean, unit_rows
    lb = v3.lb
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == row["pair_id"]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    X, Y, cos, hvg = coords_with_hvg(row["config_id"], S, T, 20260925 + i, v3)
    Xc, Yc, dprod = gd.prod_correct(lb, X, Y)
    grid = Path(row["grid"]); rj = json.loads((grid / "run.json").read_text())
    c = float(rj["rejection_cost"]); scale = float(rj["cost_scale"]); eps = float(rj.get("epsilon", 0.1))
    a = np.asarray(Xc, np.float32).astype(np.float64); b = np.asarray(Yc, np.float32).astype(np.float64)
    if cos:
        a, b = unit_rows(a), unit_rows(b)
    C = squared_euclidean(a, b) / scale
    f = grid / "cell_confidence.csv"
    cells = pd.read_csv(f if f.exists() else grid / "cell_confidence.csv.gz")
    cc = cells[cells.method == "M4-E"]
    sc, tc = cc[cc.side == "source"], cc[cc.side == "target"]
    assert list(sc.observation_id) == list(S.obs_names) and list(tc.observation_id) == list(T.obs_names)
    ds, dt = sc.retained.to_numpy(bool), tc.retained.to_numpy(bool)
    P = np.load(grid / "coupling_m4e.npz")["coupling"].astype(np.float64)
    truth = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
    gS = truth.loc[[("source", x) for x in S.obs_names]].group.astype(str).to_numpy()
    gT = truth.loc[[("target", x) for x in T.obs_names]].group.astype(str).to_numpy()
    pT = truth.loc[[("target", x) for x in T.obs_names]].perturbed.astype(str).str.lower().eq("true").to_numpy()
    # rank-1 recovery of the potentials
    Ct = np.where(ds[:, None] & dt[None, :], C, c)
    with np.errstate(divide="ignore"):
        R = np.log(P) + Ct / eps
    fin = np.isfinite(R)
    logA = np.nanmean(np.where(fin, R, np.nan), 1)
    logB = np.nanmean(np.where(fin, R - logA[:, None], np.nan), 0)
    resid = np.where(fin, R - logA[:, None] - logB[None, :], 0.0)
    rec = {k: row[k] for k in ("level", "replicate", "bc", "config_id", "pair_id")}
    rec |= {"rejection_cost": c, "cost_scale": scale, "epsilon": eps, "lambda_a": rj.get("lambda_a"), "lambda_b": rj.get("lambda_b"),
            "cost_median_recomputed": float(np.median(C)), "cost_median_recorded": rj.get("cost_median"),
            "cost_max_recomputed": float(C.max()), "cost_max_recorded": rj.get("cost_max"),
            "mnn_weight": float(dprod.get("mnncred_weight", np.nan)), "rank1_resid_max": float(np.abs(resid).max()),
            "rank1_resid_q99": float(np.quantile(np.abs(resid), 0.99)), "zero_entries": int((~fin).sum()),
            "n_source": len(S), "n_target": len(T), "n_hvg": len(hvg), "hvg": hvg,
            "transported_mass": float(P.sum()), "block_mass": float((P * np.outer(ds, dt)).sum())}
    tdf = side_decomp(P, C, c, eps, logA, ds, gT, gS, axis=0)
    sdf = side_decomp(P, C, c, eps, logB, dt, gS, gT, axis=1)
    tdf.insert(0, "group", gT); tdf.insert(1, "perturbed", pT); tdf.insert(2, "retained", dt)
    sdf.insert(0, "group", gS); sdf.insert(1, "perturbed", False); sdf.insert(2, "retained", ds)
    for d, n_ in ((tdf, len(T)), (sdf, len(S))):
        d["col_over_initial"] = d.col_mass * n_; d["block_over_initial"] = d.partner_mass * n_
    # the recomputed terminal coefficient must reproduce the gate (tie = keep)
    rec["target_gate_reproduced"] = int(((tdf.K < 0) == dt).sum()); rec["target_gate_tie"] = int((tdf.K == 0).sum())
    rec["source_gate_reproduced"] = int(((sdf.K < 0) == ds).sum()); rec["source_gate_tie"] = int((sdf.K == 0).sum())
    # proximity form equals the actual partner distribution for retained cells
    rec["target_prox_vs_actual_samefrac_maxdiff_retained"] = float(np.nanmax(np.abs(tdf.same_frac - tdf.prox_same_frac)[dt])) if dt.any() else np.nan
    rec["source_logA_by_group"] = pd.Series(logA - np.median(logA)).groupby(gS).median().to_dict()
    rec["target_logB_by_group"] = pd.Series(logB - np.median(logB)).groupby(gT).median().to_dict()
    tdf.to_csv(out / "target_cells.tsv.gz", sep="\t", index=False)
    sdf.to_csv(out / "source_cells.tsv.gz", sep="\t", index=False)
    (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text("")


def worklist() -> list[dict]:
    rows = []
    for level in LEVELS:
        for rep in (1, 2, 3):
            man = f"{gd.L5_ROOT}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(man)
            for i, pid in enumerate(m.pair_id):
                bc = next((b for b in BCS if str(pid).endswith(b)), None)
                if bc is None:
                    continue
                for cid in gd.CONFIGS:
                    enc = cid.split("|")[0]; cd = cid.replace("|", "__")
                    rows.append({"level": level, "replicate": rep, "bc": bc, "pair_id": pid, "manifest": man, "index": i,
                                 "config_id": cid, "truth": f"{gd.L5_ROOT}/rep{rep}/{level}/{pid}/truth/population_truth.tsv",
                                 "grid": f"{GRID}/{level}__rep{rep}__{pid}/{enc}__none/{cd}",
                                 "out": str(ROOT / "out_decomp" / "rows" / f"{level}__rep{rep}__{bc}" / cd)})
    assert len(rows) == 36, len(rows)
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
    p.add_argument("--procs", type=int, default=18)
    a = p.parse_args()
    rows = worklist()
    if a.stage == "check":
        print(len(rows), sum(Path(r["grid"], "coupling_m4e.npz").exists() for r in rows)); return
    from multiprocessing import get_context
    with get_context("spawn").Pool(a.procs, maxtasksperchild=2) as pool:
        for _ in pool.imap_unordered(_one, rows):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()

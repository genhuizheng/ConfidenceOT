"""Potential-free geometry of the production cost, L4 vs L5 (user 2026-12-18). Read-only, no OT fit.

Same units and the same recomputed production cost as emerged_decomp.py. Per cell of each side, with NO potentials and
NO gates (pure geometry of C):
    geo_same_min, geo_same_k10     min / mean of the 10 smallest costs to other-side cells of the same group
    geo_cross_min                  min cost to other-side cells of a different group
    geo_prox_same, geo_prox_L      proximity form with uniform potentials over ALL other-side cells:
                                   q_i ~ exp(-C_i./eps), same-group share and mean cost
and with the production gate of the other side but still uniform potentials:
    gate_prox_same, gate_prox_L    q_i ~ g_other * exp(-C_i./eps)
so that, with emerged_decomp's prox_L (terminal potentials, gated), the change L4 -> L5 splits into
geometry -> + other side's gate -> + potentials. Truth groups used only for this evaluation.

    python emerged_geom.py run --procs 18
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
import emerged_decomp as ed  # noqa: E402


def per_side(C, g_own, g_other, gate_other, eps):
    """Rows of C = cells of this side; columns = other side."""
    same = g_own[:, None] == g_other[None, :]
    big = np.where(same, C, np.inf)
    k = min(10, int(same.sum(1).min()) if same.any() else 1)
    part = np.partition(big, k - 1, axis=1)[:, :k] if k >= 1 else np.full((len(C), 1), np.nan)
    geo_same_min = big.min(1); geo_same_k10 = np.where(np.isfinite(part).all(1), part.mean(1), np.nan)
    geo_cross_min = np.where(~same, C, np.inf).min(1)
    out = {"geo_same_min": geo_same_min, "geo_same_k10": geo_same_k10, "geo_cross_min": geo_cross_min}
    for tag, mask in (("geo", np.ones(C.shape[1], bool)), ("gate", gate_other)):
        lw = np.where(mask[None, :], -C / eps, -np.inf)
        lw -= lw.max(1, keepdims=True)
        W = np.exp(lw); W /= W.sum(1, keepdims=True)
        out[f"{tag}_prox_same"] = (W * same).sum(1); out[f"{tag}_prox_L"] = (W * C).sum(1)
    for k_, v in out.items():
        out[k_] = np.where(np.isfinite(v), v, np.nan)
    return pd.DataFrame(out)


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
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    X, Y, cos = gd.coordinates(row["config_id"], S, T, 20260925 + i, v3)
    Xc, Yc, _ = gd.prod_correct(lb, X, Y)
    grid = Path(row["grid"]); rj = json.loads((grid / "run.json").read_text())
    c = float(rj["rejection_cost"]); scale = float(rj["cost_scale"]); eps = 0.1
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
    truth = pd.read_csv(row["truth"], sep="\t").set_index(["side", "observation_id"])
    gS = truth.loc[[("source", x) for x in S.obs_names]].group.astype(str).to_numpy()
    gT = truth.loc[[("target", x) for x in T.obs_names]].group.astype(str).to_numpy()
    t = per_side(C.T, gT, gS, ds, eps); t.insert(0, "group", gT); t.insert(1, "retained", dt)
    s = per_side(C, gS, gT, dt, eps); s.insert(0, "group", gS); s.insert(1, "retained", ds)
    t.to_csv(out / "target_geom.tsv.gz", sep="\t", index=False); s.to_csv(out / "source_geom.tsv.gz", sep="\t", index=False)
    (out / "record.json").write_text(json.dumps({k: row[k] for k in ("level", "replicate", "bc", "config_id")} | {
        "rejection_cost": c, "cost_scale": scale, "cost_median_rel_err": abs(float(np.median(C)) - rj["cost_median"]) / rj["cost_median"]},
        indent=1, default=float))
    (out / "DONE").write_text("")


def _one(row):
    try:
        run_unit(row)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("run",))
    p.add_argument("--procs", type=int, default=18)
    a = p.parse_args()
    rows = ed.worklist()
    for r in rows:
        r["out"] = r["out"].replace("/out_decomp/", "/out_geom/")
    from multiprocessing import get_context
    with get_context("spawn").Pool(a.procs, maxtasksperchild=2) as pool:
        for _ in pool.imap_unordered(_one, rows):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()

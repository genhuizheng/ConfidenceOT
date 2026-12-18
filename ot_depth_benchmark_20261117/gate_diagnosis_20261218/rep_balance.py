"""Label-free representation balancing, diagnostic only (user 2026-12-18; stratified subsampling out of scope).

    python rep_balance.py worklist --out OUT --gate-diag-out GATE_DIAG_OUT
    python rep_balance.py run --out OUT --procs 36

Representation procedures (the encoding is per cell and unchanged; only the steps fitted on the joint cells change):
  orig  production: top-variance genes, scaling and PCA fitted on all cells (the existing grid fits are the control;
        not refitted here)
  A<d>  balanced random (gate_rep.balanced_coordinates, d = 0, 1, 2): fitted on every cell of the smaller side plus a
        uniform label-blind draw (seed d) of n_fit = min(n_S, n_T) cells of the larger side; every cell projected
  B     weighted: every cell, source weight 1 / (2 n_S), target weight 1 / (2 n_T), used in the gene variance of the
        top-variance selection, in the scaling mean / SD, and in the PCA (weighted mean centring, SVD of the
        sqrt(weight)-scaled centred matrix); every cell projected on the leading components
No cluster, population label, gate or OT outcome enters any procedure. Gate arithmetic unchanged: production correct()
(MNN k = 20, credible anchors, source-only references, production decision).

MNN embedding only (user 2026-12-18): this script computes the gate (anchors, credible coverage, source-only references,
production decision) on the weighted embedding B for the 21 Case 1 units of gate_diag.py; A was run by gate_rep.py (job
1248255). It fits no OT: the OT embedding and its cost are not touched here.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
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
import gate_rep as gr  # noqa: E402



def weighted_coordinates(cid, S, T, seed, v3):
    import scipy.sparse as sp
    from confidenceot.preprocessing import unit_rows
    spec, n_pcs, scale, cos = gd.spec_of(cid, v3)
    se, te, _, _ = v3.fc.encode_sides(spec, S, T)
    joint = sp.vstack([sp.csr_matrix(se.X), sp.csr_matrix(te.X)], format="csr"); n_s, n_t = se.n_obs, te.n_obs
    n_hvg = int(spec["H"]) if spec["encoding"] == "rankhvg" else v3.fc.N_HVG
    w = np.concatenate([np.full(n_s, 1.0 / (2 * n_s)), np.full(n_t, 1.0 / (2 * n_t))])  # sums to 1
    W = sp.diags(w)
    mean = np.asarray((W @ joint).sum(axis=0)).ravel(); mean2 = np.asarray((W @ joint.multiply(joint)).sum(axis=0)).ravel()
    sel = np.argsort(-(mean2 - mean * mean), kind="stable")[:min(n_hvg, joint.shape[1])]  # rb.top_variance, weighted
    dense = joint[:, sel].toarray().astype(np.float32)
    mu = (w @ dense).astype(np.float32)
    dense -= mu
    if scale:
        sd = np.sqrt(w @ (dense.astype(np.float64) ** 2)).astype(np.float32); dense /= np.where(sd > 1e-8, sd, 1.0)
    # weighted PCA: centred by the weighted mean, axes from the rows scaled by sqrt(N w) (= 1 for uniform weights), with
    # the solver production's sklearn PCA(random_state=seed) uses on this shape (randomized: same oversampling, power
    # iterations, normaliser, seed and sign convention), so uniform weights reproduce the production coordinates
    from sklearn.decomposition import PCA
    from sklearn.utils.extmath import randomized_svd, svd_flip
    N = dense.shape[0]; k = min(n_pcs, N - 1, dense.shape[1])
    M = (np.sqrt(N * w)[:, None] * dense).astype(np.float32)
    probe = PCA(n_components=k, random_state=seed); probe._fit_svd_solver = None
    solver = _auto_solver(M.shape, k)
    if solver == "randomized":
        U, _, Vt = randomized_svd(M, n_components=k, n_oversamples=probe.n_oversamples, n_iter=probe.iterated_power,
                                  power_iteration_normalizer=probe.power_iteration_normalizer, flip_sign=False, random_state=seed)
        U, Vt = svd_flip(U, Vt, u_based_decision=False)
    else:
        raise SystemExit(f"production PCA solver on {M.shape} would be {solver}; not reproduced here")
    C = dense @ Vt[:k].T
    C = unit_rows(C) if cos else C
    return C[:n_s].astype(np.float32), C[n_s:].astype(np.float32)


def _auto_solver(shape, k):
    """sklearn 1.7 PCA svd_solver='auto' (dense input), as production's PCA resolves it."""
    n, p = shape
    if p <= 1_000 and n >= 10 * p:
        return "covariance_eigh"
    if max(n, p) <= 500 or k >= 0.8 * min(n, p):
        return "full"
    return "randomized"


def embedding(proc, cid, S, T, seed, v3):
    if proc == "B":
        return weighted_coordinates(cid, S, T, seed, v3)
    if proc.startswith("A"):
        return gr.balanced_coordinates(cid, S, T, seed, v3, int(proc[1:]))
    if proc == "orig":
        return gd.coordinates(cid, S, T, seed, v3)[:2]
    raise ValueError(proc)


def worklist(out: Path, gate_diag_out: Path) -> None:
    rows = []
    for r in pd.read_csv(gate_diag_out / "WORKLIST.tsv", sep="\t").query("task == 'gate'").to_dict("records"):
        rows.append({**{k: r[k] for k in ("level", "replicate", "pair_id", "manifest", "index", "truth", "config_id")},
                     "case": "Case1_all_shared", "procedure": "B", "task": "gate",
                     "out": str(out / "gate" / f"{r['level']}__rep{r['replicate']}" / r["config_id"].replace("|", "__") / "B")})
    out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(rows).to_csv(out / "WORKLIST.tsv", sep="\t", index=False)
    print(len(rows), "tasks")


def run_task(row: dict, fit_workers: int) -> None:
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    import v3_common as v3
    lb = v3.lb
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == row["pair_id"]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    t0 = time.perf_counter()
    X, Y = embedding(row["procedure"], row["config_id"], S, T, seed, v3)
    spec, _, _, cos = gd.spec_of(row["config_id"], v3)
    _, obs, _, info = gd.evidence(X, Y)
    Xc, Yc, diag = gd.prod_correct(lb, X, Y)
    gate = {"credible_pairs": info.get("credible_pairs_round3", info.get("credible_pairs_round2")), "mnn_pairs": info["mnn_pairs"],
            "cover_source": info.get("cover_A"), "cover_target": info.get("cover_B"), **diag}
    if True:  # gate only
        rec = {k: row[k] for k in ("level", "replicate", "pair_id", "config_id", "procedure")} | gate
        if S.n_obs == T.n_obs:  # equal sides: weights are uniform, so B must reproduce the production gate
            Xo, Yo = gd.coordinates(row["config_id"], S, T, seed, v3)[:2]
            _, _, d0 = gd.prod_correct(lb, Xo, Yo); rec["original_gate"] = d0
        (out / "gate.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text(json.dumps({"seconds": round(time.perf_counter() - t0, 1)}))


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
    p.add_argument("--gate-diag-out", type=Path, default=None)
    p.add_argument("--procs", type=int, default=36)
    a = p.parse_args()
    if a.stage == "worklist":
        worklist(a.out, a.gate_diag_out); return
    from multiprocessing import get_context
    rows = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t").to_dict("records")
    rows = [r for r in rows if not (Path(r["out"]) / "DONE").exists()]
    rows.sort(key=lambda r: r["task"] != "gate")
    with get_context("spawn").Pool(a.procs, maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(_one, [(r, 0) for r in rows]):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()

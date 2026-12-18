"""Gate-only follow-up of job 1246710 (user 2026-12-18): (a) representation fitted on size-balanced cells, (b) source-only,
target-only and size-matched references on identical fixed embeddings. No OT fit; production code (snapshot 247d0a6)
imported read-only; the same 21 Case 1 units and two representations as gate_diag.py.

    python gate_rep.py run --diag OUT_OF_GATE_DIAG --out OUT --procs 36

Embeddings per unit x configuration (cells, encoding, distance, MNN parameters unchanged):
  original      the grid's coordinates (gate_diag.coordinates: top-variance genes, scaling, PCA fitted on all cells)
  balanced_d    d = 0, 1, 2: the fitting set is every cell of the smaller side plus a uniform, label-blind draw (seed d) of
                the same number of cells of the larger side (L5: every cell, so it equals the original up to float
                order); top-variance genes, scaling mean / SD and the PCA (same seed) are fitted on that set only, and
                every original cell is projected; unit rows for cos as in production
On each embedding, the production gate arithmetic (gate_diag.evidence, checked equal to production) with
  source_ref       production: obs(X, Y); ref = random halves of the source; dis = k-means halves of the source
  target_ref       the same obs; ref / dis from the target
  matched_source   every statistic at one group size h = floor(min(n_s, n_t) / 2): obs between h random source and h
                   random target cells; ref between two disjoint random h-subsets of the source; dis between the
                   source's k-means halves, each drawn down to at most h cells
  matched_target   as matched_source with the references from the target
decision w = 1[clip((obs - dis) / (ref - dis), 0, 1) > 0], the production rule; no new threshold.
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
import gate_diag as gd  # noqa: E402  (puts the production snapshot on the path)

DRAWS = (0, 1, 2)


def balanced_coordinates(cid, S, T, seed, v3, draw):
    import scipy.sparse as sp
    from sklearn.decomposition import PCA
    import rb_common as rb
    from confidenceot.preprocessing import unit_rows
    spec, n_pcs, scale, cos = gd.spec_of(cid, v3)
    se, te, _, _ = v3.fc.encode_sides(spec, S, T)
    joint = sp.vstack([sp.csr_matrix(se.X), sp.csr_matrix(te.X)], format="csr"); n_s, n_t = se.n_obs, te.n_obs
    n_hvg = int(spec["H"]) if spec["encoding"] == "rankhvg" else v3.fc.N_HVG
    m = min(n_s, n_t); rng = np.random.default_rng(draw)
    src = np.arange(n_s) if n_s == m else np.sort(rng.choice(n_s, m, replace=False))
    tgt = np.arange(n_t) if n_t == m else np.sort(rng.choice(n_t, m, replace=False))
    fit_rows = np.concatenate([src, n_s + tgt])
    sel = rb.top_variance(joint[fit_rows], min(n_hvg, joint.shape[1]))
    dense = joint[:, sel].toarray().astype(np.float32)
    if scale:
        mu = dense[fit_rows].mean(axis=0); sd = dense[fit_rows].std(axis=0)
        dense -= mu; dense /= np.where(sd > 1e-8, sd, 1.0)
    pca = PCA(n_components=min(n_pcs, len(fit_rows) - 1, dense.shape[1]), random_state=seed).fit(dense[fit_rows])
    C = pca.transform(dense)
    C = unit_rows(C) if cos else C
    return C[:n_s], C[n_s:]


def refs(R, draw_seed=0):
    """Shared / disjoint references from one side R, exactly as production builds them from the source."""
    from sklearn.cluster import KMeans
    rng = np.random.default_rng(draw_seed); o = rng.permutation(len(R)); h = len(R) // 2
    _, ref, _, _ = gd.evidence(R[o[:h]], R[o[h:2 * h]])
    lab = KMeans(n_clusters=2, n_init=10, random_state=0).fit(R).labels_
    dis = gd.evidence(R[lab == 0], R[lab == 1])[1] if min((lab == 0).sum(), (lab == 1).sum()) > 21 else 0.0
    return ref, dis


def matched(X, Y, side):
    """Every statistic at group size h = floor(min(n_s, n_t) / 2); references from `side`."""
    from sklearn.cluster import KMeans
    h = min(len(X), len(Y)) // 2; rng = np.random.default_rng(0)
    Xh, Yh = X[rng.choice(len(X), h, replace=False)], Y[rng.choice(len(Y), h, replace=False)]
    obs = gd.evidence(Xh, Yh)[1]
    R = X if side == "source" else Y
    o = rng.permutation(len(R))
    ref = gd.evidence(R[o[:h]], R[o[h:2 * h]])[1]
    lab = KMeans(n_clusters=2, n_init=10, random_state=0).fit(R).labels_
    a, b = np.flatnonzero(lab == 0), np.flatnonzero(lab == 1)
    a = a if len(a) <= h else rng.choice(a, h, replace=False); b = b if len(b) <= h else rng.choice(b, h, replace=False)
    dis = gd.evidence(R[a], R[b])[1] if min(len(a), len(b)) > 21 else 0.0
    return obs, ref, dis


def decide(obs, ref, dis):
    score = float(np.clip((obs - dis) / (ref - dis), 0.0, 1.0)) if ref > dis else 0.0
    return float(score > 0)


def run_unit(row: dict, out: Path) -> None:
    import anndata as ad
    import v3_common as v3
    lb = v3.lb
    f = out / f"{row['level']}__rep{row['replicate']}__{row['config_id'].replace('|', '__')}.json"
    if f.exists():
        return
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    embeddings = {"original": gd.coordinates(row["config_id"], S, T, seed, v3)[:2]}
    for d in DRAWS:
        embeddings[f"balanced_{d}"] = balanced_coordinates(row["config_id"], S, T, seed, v3, d)
    rec = {k: row[k] for k in ("level", "replicate", "pair_id", "config_id")} | {"n_source": S.n_obs, "n_target": T.n_obs, "embeddings": {}}
    for name, (X, Y) in embeddings.items():
        _, obs, _, info = gd.evidence(X, Y)
        e = {"obs": obs, "credible_pairs": info.get("credible_pairs_round3", info.get("credible_pairs_round2")), "mnn_pairs": info["mnn_pairs"],
             "cover_source": info.get("cover_A"), "cover_target": info.get("cover_B"), "stopped_early": info.get("stopped_early")}
        if name == "original":  # identity check against production on this embedding
            lb._LAST.clear(); lb.correct(X, Y, "mnncovlocal")
            e["production_w"] = lb._LAST["mnncred_weight"]; e["production_obs"] = lb._LAST["mnncred_share"]
        for side, R in (("source", X), ("target", Y)):
            ref, dis = refs(R)
            e[f"{side}_ref"] = {"ref": ref, "dis": dis, "w": decide(obs, ref, dis)}
            mo, mr, md = matched(X, Y, side)
            e[f"matched_{side}"] = {"obs": mo, "ref": mr, "dis": md, "w": decide(mo, mr, md)}
        rec["embeddings"][name] = e
    f.write_text(json.dumps(rec, indent=1, default=float))


def _one(args):
    row, out = args
    try:
        run_unit(row, out)
    except Exception:
        (out / f"ERROR_{row['level']}__rep{row['replicate']}__{row['config_id'].replace('|', '__')}.txt").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("run",))
    p.add_argument("--diag", type=Path, required=True, help="gate_diag.py OUT (its WORKLIST.tsv gives the units)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--procs", type=int, default=36)
    a = p.parse_args()
    rows = pd.read_csv(a.diag / "WORKLIST.tsv", sep="\t")
    rows = rows[rows.task == "gate"].to_dict("records")
    a.out.mkdir(parents=True, exist_ok=False)
    from multiprocessing import get_context
    with get_context("spawn").Pool(a.procs, maxtasksperchild=2) as pool:
        for _ in pool.imap_unordered(_one, [(r, a.out) for r in rows]):
            pass
    print("done", len(list(a.out.glob("*.json"))), "of", len(rows))


if __name__ == "__main__":
    main()

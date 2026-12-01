"""Post-hoc analyses of the finished application OT rows (research_20261130_ot_validation/REVIEW_AND_RECOMMENDATION.md,
section 4.2; user 2026-11-30). No OT is fitted. Everything is labelled post hoc and reported beside the frozen readouts
of 09_score_apps.py / larry_20261112/03_score.py, never instead of them. Best preprocessing only
(`ranknm256-midrank|none|scale|cos|pca50`), M4-E.

  coords   The OT's own coordinates are rebuilt exactly as realdata_benchmark/v3_grid/worker.py (route `larry`) built them:
           factorial_common.encode_sides -> rb_common.pca_coordinates(2,000 genes, 50 PCs, gene scaling, seed 20261112 +
           manifest index) -> unit rows -> run_local_benchmark.correct(mnncovlocal). Check against the row's run.json:
           cost = squared distance of L2-normalised rows (= 2 - 2 cos), max(cost) == cost_max * cost_scale and
           median(cost) / cost_scale == cost_median (relative tolerance 1e-4); a unit that fails is reported and skipped.
  knn      Nearest neighbours in that geometry (source -> target), gate-free unless stated:
           kang / zebrafish: share of 1-NN and 10-NN target cells with the source cell's type (all source cells, and
             retained source -> retained targets), beside the coupling's same-type mass (whole plan and retained block).
           larry (in vitro): Neu vs Mono AUROC / Spearman of the kNN-50 neutrophil share (over Neu + Mono target cells;
             all targets and retained targets) on the cells 03_score scored (per_cell rows with true_neu_share); sister
             readouts on the cells 03_score scored for clone mass (retained source cells with >= 1 retained sister):
             OT m / uniform (mean, median, share > 1) and top-10 hit from per_cell, kNN-10 sister share / uniform and
             kNN top-10 hit among retained targets.
           splintr: the same sister readouts (sister = shares >= 1 barcode), OT m / uniform recomputed from the saved
             coupling as in 09_score_apps.score_splintr.
  depth    For every application data set: rejected share by within-side quartile of log total counts, per unit and
           side. Stratified contrasts (same quartiles): kang (rejected share by cell type), zebrafish (by cell type),
           larry / splintr / larry_invivo (source cells with vs without a sister), sciplex2 (source G2M score AUROC for
           rejected vs retained), schiebinger (Pluripotency score AUROC, WOT gene_sets.gmx).

    python -I 11_posthoc_baselines.py --app $APP --larry-root $SCRATCH/OT_project/larry_20261112 --out $OUT \
        --parts coords_knn depth [--datasets kang zebrafish splintr larry]
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
CID = "ranknm256-midrank|none|scale|cos|pca50"
KEY = "ranknm256-midrank|none"
SEED_BASE = 20261112          # worker.py route 'larry'
APP_SETS = ["kang", "sciplex2", "schiebinger", "celegans", "pancreas", "larry_invivo", "splintr", "zebrafish"]


def auroc(score, lab):
    score = np.asarray(score, float); lab = np.asarray(lab, bool); ok = np.isfinite(score); score, lab = score[ok], lab[ok]
    n1 = lab.sum(); n0 = len(lab) - n1
    if not n1 or not n0:
        return np.nan
    r = rankdata(score)
    return float((r[lab].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def rows_of(root: Path, ds: str):
    """WORKLIST rows of the best-preprocessing key, with the row folder of the best configuration."""
    wl = pd.read_csv(root / "WORKLIST.tsv", sep="\t", dtype=str)
    wl = wl[wl.key == KEY].copy()
    wl["dir"] = [str(Path(o) / CID.replace("|", "__")) for o in wl.out]
    return wl


def rebuild(row, v3):
    """Return (S, T, X, Y, check) for one WORKLIST row; X / Y = corrected coordinates, rows aligned to S / T obs."""
    import anndata as ad
    from confidenceot.preprocessing import unit_rows
    import rb_common as rb
    man = pd.read_csv(row.manifest); i = int(row["index"]); r = man.iloc[i]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    S.obs_names = S.obs_names.astype(str); T.obs_names = T.obs_names.astype(str)
    spec = json.loads(row.spec)
    se, te, _, _ = v3.fc.encode_sides(spec, S, T)
    import scipy.sparse as sp
    joint = sp.vstack([sp.csr_matrix(se.X), sp.csr_matrix(te.X)], format="csr"); n = se.n_obs
    P, _ = rb.pca_coordinates(joint, v3.fc.N_HVG, 50, True, False, SEED_BASE + i)
    C = unit_rows(P)
    v3.lb._LAST.clear()
    X, Y = v3.lb.correct(C[:n], C[n:], "mnncovlocal")
    run = json.loads((Path(row.dir) / "run.json").read_text())
    Xn = X / np.linalg.norm(X, axis=1, keepdims=True); Yn = Y / np.linalg.norm(Y, axis=1, keepdims=True)
    cost = np.clip(2 - 2 * (Xn @ Yn.T), 0, None)
    chk = {"cost_max_rebuilt": float(cost.max()), "cost_max_run": run["cost_max"] * run["cost_scale"],
           "cost_median_rebuilt": float(np.median(cost) / run["cost_scale"]), "cost_median_run": run["cost_median"]}
    chk["ok"] = bool(np.isclose(chk["cost_max_rebuilt"], chk["cost_max_run"], rtol=1e-4) and
                     np.isclose(chk["cost_median_rebuilt"], chk["cost_median_run"], rtol=1e-4))
    return S, T, Xn, Yn, chk


def gates(d: Path):
    cc = pd.read_csv(d / "cell_confidence.csv.gz", usecols=["method", "side", "observation_id", "rejected"])
    cc = cc[cc.method == "M4-E"]; cc["observation_id"] = cc.observation_id.astype(str)
    return {s: cc[cc.side == s].set_index("observation_id").rejected.astype(bool) for s in ("source", "target")}


def knn_idx(Xq, Yref, k):
    sim = Xq @ Yref.T
    k = min(k, Yref.shape[0])
    part = np.argpartition(-sim, k - 1, axis=1)[:, :k]
    order = np.take_along_axis(sim, part, axis=1).argsort(axis=1)[:, ::-1]
    return np.take_along_axis(part, order, axis=1)


def coupling(d: Path, S, T):
    z = np.load(d / "coupling_m4e.npz")
    P = z["coupling"].astype(np.float64)
    ps = S.obs_names.get_indexer(z["source_ids"].astype(str)); pt = T.obs_names.get_indexer(z["target_ids"].astype(str))
    assert (ps >= 0).all() and (pt >= 0).all()
    return P, ps, pt


def knn_identity(ds, row, S, T, X, Y, rj, lab):
    ls = S.obs[lab].astype(str).to_numpy(); lt = T.obs[lab].astype(str).to_numpy()
    rs = rj["source"].reindex(S.obs_names).to_numpy(bool); rt = rj["target"].reindex(T.obs_names).to_numpy(bool)
    out = {"dataset": ds, "unit_id": row.unit_id}
    nn = knn_idx(X, Y, 10)
    out["knn1_same_type_all"] = float((lt[nn[:, 0]] == ls).mean())
    out["knn10_same_type_all"] = float((lt[nn] == ls[:, None]).mean())
    Xr, Yr = X[~rs], Y[~rt]
    nnr = knn_idx(Xr, Yr, 10)
    out["knn1_same_type_retained"] = float((lt[~rt][nnr[:, 0]] == ls[~rs]).mean())
    out["knn10_same_type_retained"] = float((lt[~rt][nnr] == ls[~rs][:, None]).mean())
    P, ps, pt = coupling(Path(row.dir), S, T)
    a, b = ls[ps], lt[pt]
    same = (a[:, None] == b[None, :])
    out["ot_same_type_mass_whole_plan"] = float((P * same).sum() / P.sum())
    ks, kt = ~rs[ps], ~rt[pt]
    Q = P[np.ix_(ks, kt)]
    out["ot_same_type_mass_retained_block"] = float((Q * same[np.ix_(ks, kt)]).sum() / Q.sum())
    # independent expectation of the retained block (as same_label.tsv)
    r_ = pd.Series(Q.sum(1), index=a[ks]).groupby(level=0).sum() / Q.sum(); c_ = pd.Series(Q.sum(0), index=b[kt]).groupby(level=0).sum() / Q.sum()
    out["independent_expectation_retained"] = float(sum(r_.get(k, 0) * c_.get(k, 0) for k in set(r_.index) & set(c_.index)))
    out["source_cells"], out["source_retained"] = len(ls), int((~rs).sum())
    return out


def sister_sets(cs, ct):
    where = {}
    for j, bs in enumerate(ct):
        for x in bs:
            where.setdefault(x, set()).add(j)
    return [set().union(*(where.get(x, set()) for x in bs)) if bs else set() for bs in cs]


def sister_readouts(ds, unit, X, Y, rs, rt, cs, ct, ot_ratio=None, ot_hit=None, scored_mask=None):
    """kNN-10 among retained targets for retained source cells with >= 1 retained sister; OT values passed in or None."""
    sis = sister_sets(cs, ct)
    tidx = np.flatnonzero(~rt); tpos = -np.ones(len(rt), int); tpos[tidx] = np.arange(len(tidx))
    rows = []
    src = np.flatnonzero(~rs) if scored_mask is None else np.flatnonzero(scored_mask)
    keep = [i for i in src if any(tpos[j] >= 0 for j in sis[i])]
    if not keep:
        return {"dataset": ds, "unit_id": unit, "scored_cells": 0}
    nn = knn_idx(X[keep], Y[tidx], 10)
    ratio, hit = [], []
    for q, i in enumerate(keep):
        T_ = {tpos[j] for j in sis[i] if tpos[j] >= 0}
        share = np.mean([x in T_ for x in nn[q]])
        ratio.append(share / (len(T_) / len(tidx))); hit.append(any(x in T_ for x in nn[q]))
    ratio = np.array(ratio)
    out = {"dataset": ds, "unit_id": unit, "scored_cells": len(keep),
           "knn10_ratio_median": float(np.median(ratio)), "knn10_ratio_mean": float(ratio.mean()),
           "knn10_share_ratio_gt1": float((ratio > 1).mean()), "knn10_top10_hit": float(np.mean(hit))}
    if ot_ratio is not None:
        out.update({"ot_ratio_median": float(np.median(ot_ratio)), "ot_ratio_mean": float(np.mean(ot_ratio)),
                    "ot_share_ratio_gt1": float(np.mean(np.asarray(ot_ratio) > 1)), "ot_top10_hit": float(np.mean(ot_hit))})
    return out


def part_coords_knn(a, v3, out):
    checks, ident, fate, sist = [], [], [], []
    for ds in a.datasets:
        root = (a.larry_root / "v3") if ds == "larry" else (a.app / ds / "ot_20261123")
        wl = rows_of(root, ds)
        per_cell = pd.read_csv(a.larry_root / "score" / "per_cell.tsv.gz", sep="\t") if ds == "larry" else None
        for _, row in wl.iterrows():
            if not (Path(row.dir) / "coupling_m4e.npz").exists():
                checks.append({"dataset": ds, "unit_id": row.unit_id, "ok": False, "note": "no coupling"}); continue
            S, T, X, Y, chk = rebuild(row, v3)
            checks.append({"dataset": ds, "unit_id": row.unit_id, **chk}); print(ds, row.unit_id, chk, flush=True)
            if not chk["ok"]:
                continue
            rj = gates(Path(row.dir))
            rs = rj["source"].reindex(S.obs_names).to_numpy(bool); rt = rj["target"].reindex(T.obs_names).to_numpy(bool)
            if ds in ("kang", "zebrafish"):
                ident.append(knn_identity(ds, row, S, T, X, Y, rj, "cell_type" if ds == "kang" else "Cell_type"))
            elif ds == "larry":
                pc = per_cell[(per_cell.unit_id == row.unit_id) & (per_cell.config == "l5best") & (per_cell.method == "M4-E")].set_index("cell")
                ct_ = T.obs["cell_type"].astype(str).to_numpy(); nm = np.isin(ct_, ["Neutrophil", "Monocyte"])
                f = pc.dropna(subset=["true_neu_share"])
                q = S.obs_names.get_indexer(f.index.astype(str)); assert (q >= 0).all()
                rec = {"dataset": ds, "unit_id": row.unit_id, "cells": len(f)}
                for tag, mask in (("all_targets", nm), ("retained_targets", nm & ~rt)):
                    idx = np.flatnonzero(mask); nn = knn_idx(X[q], Y[idx], 50)
                    pred = (ct_[idx][nn] == "Neutrophil").mean(1)
                    t_ = f.true_neu_share.to_numpy(); keep = t_ != 0.5
                    rec[f"knn50_auroc_{tag}"] = auroc(pred[keep], t_[keep] > 0.5)
                    rec[f"knn50_spearman_{tag}"] = float(spearmanr(pred, t_).correlation)
                t_ = f.true_neu_share.to_numpy(); keep = t_ != 0.5
                rec["ot_auroc"] = auroc(f.pred_neu_share.to_numpy()[keep], t_[keep] > 0.5)
                rec["ot_spearman"] = float(spearmanr(f.pred_neu_share, t_).correlation)
                fate.append(rec)
                cs = [{c} if c >= 0 else set() for c in S.obs["clone"].astype(int)]; ctl = [{c} if c >= 0 else set() for c in T.obs["clone"].astype(int)]
                m = pc.dropna(subset=["m"]); m = m[m.sisters >= 1]
                mask = np.zeros(S.n_obs, bool); mask[S.obs_names.get_indexer(m.index.astype(str))] = True
                sist.append(sister_readouts(ds, row.unit_id, X, Y, rs, rt, cs, ctl, (m.m / m.uniform).to_numpy(), m.top10_hit.astype(bool).to_numpy(), mask))
            elif ds == "splintr":
                cs = [set(x.split(";")) for x in S.obs["clones"].astype(str)]; ctl = [set(x.split(";")) for x in T.obs["clones"].astype(str)]
                P, ps, pt = coupling(Path(row.dir), S, T)
                assert (ps == np.arange(S.n_obs)).all() and (pt == np.arange(T.n_obs)).all(), "coupling order differs from obs"
                sis = sister_sets(cs, ctl); tidx = np.flatnonzero(~rt); tpos = -np.ones(T.n_obs, int); tpos[tidx] = np.arange(len(tidx))
                Q = P[np.ix_(~rs, ~rt)]; b = Q.sum(0)
                ratio, hit, mask = [], [], np.zeros(S.n_obs, bool)
                for qi, i in enumerate(np.flatnonzero(~rs)):
                    T_ = [tpos[j] for j in sis[i] if tpos[j] >= 0]
                    if not T_ or Q[qi].sum() <= 0:
                        continue
                    mask[i] = True
                    ratio.append((Q[qi, T_].sum() / Q[qi].sum()) / (len(T_) / len(tidx)))
                    top = np.argsort(-Q[qi])[:10]; hit.append(bool(set(top) & set(T_)))
                sist.append(sister_readouts(ds, row.unit_id, X, Y, rs, rt, cs, ctl, ratio, hit, mask))
    for name, t in (("coords_check", checks), ("knn_identity", ident), ("knn_fate_larry", fate), ("knn_sisters", sist)):
        pd.DataFrame(t).to_csv(out / f"{name}.tsv", sep="\t", index=False)


def part_depth(a, out):
    import anndata as ad
    sc = load("score09", HERE / "09_score_apps.py")
    sig = load("sig10", HERE / "10_score_schiebinger_signatures.py")
    gmx = a.app / "data/schiebinger_wot_tutorial/data/gene_sets.gmx"
    pluri = None
    if gmx.exists():
        g = pd.read_csv(gmx, sep="\t", header=None, dtype=str)
        sets = {g.iloc[0, j]: [x for x in g.iloc[2:, j].dropna().tolist() if x] for j in range(g.shape[1])}
        pluri = sets.get("Pluripotency")
    Q, C = [], []
    sets_ = [d for d in a.datasets if d in APP_SETS] + (["larry"] if "larry" in a.datasets else [])
    for ds in sets_:
        root = (a.larry_root / "v3") if ds == "larry" else (a.app / ds / "ot_20261123")
        wl = rows_of(root, ds)
        for _, row in wl.iterrows():
            d = Path(row.dir)
            if not (d / "cell_confidence.csv.gz").exists():
                continue
            man = pd.read_csv(row.manifest); r = man.iloc[int(row["index"])]
            A = {s: ad.read_h5ad(r[f"{s}_h5ad"]) for s in ("source", "target")}
            rj = gates(d)
            for s, X in A.items():
                X.obs_names = X.obs_names.astype(str)
                tot = np.asarray(X.X.sum(1)).ravel(); rej = rj[s].reindex(X.obs_names).to_numpy(bool)
                qd = pd.qcut(pd.Series(np.log1p(tot)).rank(method="first"), 4, labels=["Q1", "Q2", "Q3", "Q4"]).to_numpy()
                for qq in ("Q1", "Q2", "Q3", "Q4"):
                    m = qd == qq
                    Q.append({"dataset": ds, "unit_id": row.unit_id, "side": s, "depth_quartile": qq, "cells": int(m.sum()),
                              "median_total_counts": float(np.median(tot[m])), "rejected_share": float(rej[m].mean())})
                lab = {"kang": "cell_type", "zebrafish": "Cell_type"}.get(ds)
                if lab:
                    t = X.obs[lab].astype(str).to_numpy()
                    for v in np.unique(t):
                        for qq in ("Q1", "Q2", "Q3", "Q4"):
                            m = (t == v) & (qd == qq)
                            if m.sum():
                                C.append({"dataset": ds, "unit_id": row.unit_id, "side": s, "contrast": "cell_type", "group": v,
                                          "depth_quartile": qq, "cells": int(m.sum()), "rejected_share": float(rej[m].mean())})
                if s == "source" and ds in ("larry", "splintr", "larry_invivo"):
                    if ds == "splintr":
                        cs = [set(x.split(";")) for x in X.obs["clones"].astype(str)]; ct = [set(x.split(";")) for x in A["target"].obs["clones"].astype(str)]
                    else:
                        cs = [{c} if c >= 0 else set() for c in X.obs["clone"].astype(int)]; ct = [{c} if c >= 0 else set() for c in A["target"].obs["clone"].astype(int)]
                    has = np.array([len(x) > 0 for x in sister_sets(cs, ct)])
                    informative = np.array([len(x) > 0 for x in cs])
                    for grp, gm in (("with_sister", has), ("without_sister", informative & ~has)):
                        for qq in ("Q1", "Q2", "Q3", "Q4"):
                            m = gm & (qd == qq)
                            if m.sum():
                                C.append({"dataset": ds, "unit_id": row.unit_id, "side": s, "contrast": "sister", "group": grp,
                                          "depth_quartile": qq, "cells": int(m.sum()), "rejected_share": float(rej[m].mean())})
                prog = None
                if ds == "sciplex2" and s == "source":
                    prog, pname = sc.program(X, sc.G2M_GENES)[0], "G2M"
                if ds == "schiebinger" and pluri is not None:
                    prog, pname = sc.program(X, pluri)[0], "Pluripotency"
                if prog is not None:
                    C.append({"dataset": ds, "unit_id": row.unit_id, "side": s, "contrast": f"{pname}_auroc_rejected_higher", "group": "all",
                              "depth_quartile": "all", "cells": len(rej), "rejected_share": float(rej.mean()), "auroc": auroc(prog, rej)})
                    for qq in ("Q1", "Q2", "Q3", "Q4"):
                        m = qd == qq
                        C.append({"dataset": ds, "unit_id": row.unit_id, "side": s, "contrast": f"{pname}_auroc_rejected_higher", "group": "all",
                                  "depth_quartile": qq, "cells": int(m.sum()), "rejected_share": float(rej[m].mean()), "auroc": auroc(prog[m], rej[m])})
            print("depth", ds, row.unit_id, flush=True)
    pd.DataFrame(Q).to_csv(out / "depth_quartiles.tsv", sep="\t", index=False)
    pd.DataFrame(C).to_csv(out / "depth_stratified_contrasts.tsv", sep="\t", index=False)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--app", type=Path, required=True)
    p.add_argument("--larry-root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--parts", nargs="+", default=["coords_knn", "depth"])
    p.add_argument("--datasets", nargs="+", default=None)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    if "coords_knn" in a.parts:
        sys.path[:0] = [str(REPO / "realdata_benchmark" / "v3_grid")]
        v3 = load("v3_common", REPO / "realdata_benchmark" / "v3_grid" / "v3_common.py")
        a.datasets = a.datasets or ["kang", "zebrafish", "splintr", "larry"]
        part_coords_knn(a, v3, a.out)
        a.datasets = None
    if "depth" in a.parts:
        a.datasets = a.datasets or APP_SETS + ["larry"]
        part_depth(a, a.out)
    print("wrote", a.out, flush=True)


if __name__ == "__main__":
    main()

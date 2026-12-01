"""Read-only review analysis (2026-11-30): does the M4-E gate select better correspondences, and what does a plain
nearest-neighbour match give on the same cells?

Uses only existing local outputs (no OT is run):
  - Kang pilot   results/app_search_20261117/kang_pilot   (K0 natural, K1 B cells removed from stim, K2 FCGR3A+ removed
                 from ctrl; 3,000 cells per side, best preprocessing, M4-E coupling and gate saved)
  - LARRY pilot  results/app_search_20261117/larry_pilot  (4 in vitro units, 3,000 cells per side, best preprocessing)

The saved coupling_m4e.npz keeps rows / columns for rejected cells, but those rows are diffuse (close to the column
marginal; predicted Neu share constant), so the saved plan is NOT a no-gate counterfactual: retained-vs-rejected
comparisons of OT quality are uninformative on the rejected side; the kNN baseline is computed for both groups.

Baseline representation (generic, not ConfidenceOT's): counts -> CP10k -> log1p -> top 2,000 genes by joint variance ->
joint PCA 50 -> L2-normalised rows (cosine). kNN on that space.

Scoring follows lineage_validation/larry_20261112/03_score.py (Neu vs Mono: clones with >= 2 Neu + Mono sisters, AUROC of
predicted Neu share for clone majority Neu vs Mono, ties at 0.5 dropped; m / uniform = row mass on sisters / uniform).

Run:  D:/miniconda/python.exe -I research_20261130_ot_validation/gate_vs_baselines.py
Writes research_20261130_ot_validation/derived/{kang_gate_baselines.tsv, larry_gate_baselines.tsv}
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata, spearmanr
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

ROOT = Path(r"D:\Xia_lab\CellOT")
OUT = ROOT / "research_20261130_ot_validation" / "derived"
CFG = "ranknm256-midrank__none/ranknm256-midrank__none__scale__cos__pca50"
SEED = 20261130


def auroc(score, label):
    score = np.asarray(score, float); label = np.asarray(label, bool)
    r = rankdata(score); n1 = int(label.sum()); n0 = len(label) - n1
    return (r[label].sum() - n1 * (n1 + 1) / 2) / (n1 * n0) if n1 and n0 else np.nan


def load_run(pilot: str, unit: str):
    d = ROOT / "results/app_search_20261117" / pilot / "v3/rows" / unit / CFG
    z = np.load(d / "coupling_m4e.npz")
    P = z["coupling"].astype(np.float64)
    sid, tid = z["source_ids"].astype(str), z["target_ids"].astype(str)
    cc = pd.read_csv(d / "cell_confidence.csv.gz")
    cc = cc[cc.method == "M4-E"]
    cc["observation_id"] = cc.observation_id.astype(str)
    s = cc[cc.side == "source"].set_index("observation_id").reindex(sid)
    t = cc[cc.side == "target"].set_index("observation_id").reindex(tid)
    return P, sid, tid, s, t


def joint_embedding(src_h5, tgt_h5, sid, tid):
    import anndata as ad
    a, b = ad.read_h5ad(src_h5), ad.read_h5ad(tgt_h5)
    a, b = a[sid], b[tid]
    genes = a.var_names.intersection(b.var_names)
    X = sp.vstack([sp.csr_matrix(a[:, genes].X), sp.csr_matrix(b[:, genes].X)]).tocsr().astype(np.float64)
    lib = np.asarray(X.sum(1)).ravel(); lib[lib == 0] = 1
    X = sp.diags(1e4 / lib) @ X
    X.data = np.log1p(X.data)
    mu = np.asarray(X.mean(0)).ravel(); var = np.asarray(X.multiply(X).mean(0)).ravel() - mu ** 2
    hv = np.argsort(-var)[:2000]
    Xh = X[:, hv].toarray()
    Z = PCA(n_components=50, random_state=SEED).fit_transform(Xh - Xh.mean(0))
    Z /= np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12
    depth = np.asarray(sp.vstack([sp.csr_matrix(a[:, genes].X), sp.csr_matrix(b[:, genes].X)]).sum(1)).ravel()
    return Z[: len(sid)], Z[len(sid):], depth[: len(sid)], depth[len(sid):], a.obs, b.obs


def knn_score(Zq, Zself, Zother, k=10):
    """Cross-sample mean kNN distance / within-sample mean kNN distance (higher = fewer close counterparts)."""
    dc, ic = NearestNeighbors(n_neighbors=k).fit(Zother).kneighbors(Zq)
    dw, _ = NearestNeighbors(n_neighbors=k + 1).fit(Zself).kneighbors(Zq)
    return dc.mean(1) / (dw[:, 1:].mean(1) + 1e-12), ic


def kang():
    rows = []
    pil = ROOT / "results/app_search_20261117/kang_pilot"
    for unit, side_removed, removed in (("K0_ctrl_to_stim", None, None), ("K1_noB_in_stim", "source", "B cells"),
                                        ("K2_noFCGR3A_in_ctrl", "target", "FCGR3A+ Monocytes")):
        P, sid, tid, s, t = load_run("kang_pilot", unit)
        Zs, Zt, ds, dt, obs_s, obs_t = joint_embedding(pil / "inputs" / f"{unit}__source.h5ad", pil / "inputs" / f"{unit}__target.h5ad", sid, tid)
        ls, lt = obs_s.cell_type.astype(str).to_numpy(), obs_t.cell_type.astype(str).to_numpy()
        rs_, rt_ = s.rejected.to_numpy(bool), t.rejected.to_numpy(bool)
        same = ls[:, None] == lt[None, :]
        tot = P.sum()
        full_same = (P * same).sum() / tot
        B = P[~rs_][:, ~rt_]; ret_same = (B * same[~rs_][:, ~rt_]).sum() / B.sum()
        # random gate with the same number of rejected cells per side (mean of 200 draws)
        rng = np.random.default_rng(SEED); rnd = []
        for _ in range(200):
            ks = rng.permutation(len(sid)) >= rs_.sum(); kt = rng.permutation(len(tid)) >= rt_.sum()
            Bb = P[ks][:, kt]; rnd.append((Bb * same[ks][:, kt]).sum() / Bb.sum())
        # kNN baselines
        sc_s, ic_s = knn_score(Zs, Zs, Zt); sc_t, ic_t = knn_score(Zt, Zt, Zs)
        nn1 = NearestNeighbors(n_neighbors=1).fit(Zt).kneighbors(Zs, return_distance=False)[:, 0]
        knn10_same = float((lt[ic_s] == ls[:, None]).mean())
        rec = {"unit": unit, "removed_type": removed or "", "removed_side": side_removed or "",
               "gate_rejected_source": rs_.mean(), "gate_rejected_target": rt_.mean(),
               "same_label_mass_full_plan": full_same, "same_label_mass_retained_block": ret_same,
               "same_label_mass_random_gate_mean": float(np.mean(rnd)), "same_label_mass_random_gate_sd": float(np.std(rnd)),
               "knn1_same_label_source_to_target": float((lt[nn1] == ls).mean()), "knn10_same_label_source_to_target": knn10_same,
               "gate_depth_auroc_source": auroc(ds, rs_), "gate_depth_auroc_target": auroc(dt, rt_),
               "knnscore_depth_spearman_source": spearmanr(sc_s, ds)[0]}
        if removed:
            lab = (ls if side_removed == "source" else lt) == removed
            gate_score = (s if side_removed == "source" else t).normalized_rejection_score.to_numpy(float)
            gate_rej = rs_ if side_removed == "source" else rt_
            ks_ = sc_s if side_removed == "source" else sc_t
            n_rej = int(gate_rej.sum())
            top = np.argsort(-ks_)[:n_rej]; knn_flag = np.zeros(len(ks_), bool); knn_flag[top] = True
            Pm = P if side_removed == "source" else P.T
            other_l = lt if side_removed == "source" else ls
            m_removed_full = Pm[lab].sum() / tot
            keep_other = ~(rt_ if side_removed == "source" else rs_)
            keep_self = ~gate_rej
            Bm = Pm[keep_self][:, keep_other]
            m_removed_ret = Pm[lab & keep_self][:, keep_other].sum() / Bm.sum()
            dest = pd.Series(Pm[lab & keep_self][:, keep_other].sum(0), index=other_l[keep_other]).groupby(level=0).sum()
            dest = dest / dest.sum()
            rec.update({"auroc_gate_score_removed": auroc(gate_score, lab), "auroc_knn_score_removed": auroc(ks_, lab),
                        "gate_recall_removed": gate_rej[lab].mean(), "gate_precision_removed": lab[gate_rej].mean(),
                        "knn_recall_removed_same_n": knn_flag[lab].mean(), "knn_precision_removed_same_n": lab[knn_flag].mean(),
                        "false_asserted_mass_share_full_plan": m_removed_full, "false_asserted_mass_share_retained_block": m_removed_ret,
                        "retained_removed_mass_top_destination": f"{dest.idxmax()} {dest.max():.2f}"})
        rows.append(rec)
        print(unit, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in rec.items()}, flush=True)
    pd.DataFrame(rows).to_csv(OUT / "kang_gate_baselines.tsv", sep="\t", index=False)


def neumono(pred_neu_share, cs, ct, typ_t, cells):
    """AUROC / Spearman of a per-cell predicted Neu share against the clone's Neu share among Neu + Mono sisters."""
    iN, iM = typ_t == "Neutrophil", typ_t == "Monocyte"
    pn, tn = [], []
    for i in cells:
        T = ct == cs[i]
        nm = (T & (iN | iM)).sum()
        if cs[i] < 0 or nm < 2 or not np.isfinite(pred_neu_share[i]):
            continue
        pn.append(pred_neu_share[i]); tn.append((T & iN).sum() / nm)
    pn, tn = np.array(pn), np.array(tn)
    lab = tn != 0.5
    return (auroc(pn[lab], tn[lab] > 0.5) if lab.sum() >= 5 and len(set(tn[lab] > 0.5)) == 2 else np.nan,
            spearmanr(pn, tn)[0] if len(pn) >= 5 else np.nan, int(len(pn)), int(lab.sum()))


def larry():
    rows = []
    pil = ROOT / "results/app_search_20261117/larry_pilot"
    for unit in ("LARRY_LSK_d2_to_d4", "LARRY_LSK_d2_to_d6", "LARRY_LK_d2_to_d4", "LARRY_LK_d2_to_d6"):
        P, sid, tid, s, t = load_run("larry_pilot", unit)
        Zs, Zt, ds, dt, obs_s, obs_t = joint_embedding(pil / "inputs" / f"{unit}__source.h5ad", pil / "inputs" / f"{unit}__target.h5ad", sid, tid)
        cs, ct = obs_s.clone.to_numpy(int), obs_t.clone.to_numpy(int)
        typ_t = obs_t.cell_type.astype(str).to_numpy()
        rs_ = s.rejected.to_numpy(bool)
        iN, iM = typ_t == "Neutrophil", typ_t == "Monocyte"
        # OT predicted Neu share: full row of the plan (as 03_score.py)
        pn_ot = P[:, iN].sum(1) / np.maximum(P[:, iN].sum(1) + P[:, iM].sum(1), 1e-300)
        pn_ot[(P[:, iN].sum(1) + P[:, iM].sum(1)) <= 0] = np.nan
        # kNN predicted Neu share among the 50 nearest target cells that are Neu or Mono
        nnm = NearestNeighbors(n_neighbors=50).fit(Zt[iN | iM]).kneighbors(Zs, return_distance=False)
        pn_knn = (typ_t[iN | iM][nnm] == "Neutrophil").mean(1)
        tclones = set(ct[ct >= 0]); has_sis = np.array([c >= 0 and c in tclones for c in cs])
        ret, rej = np.flatnonzero(~rs_), np.flatnonzero(rs_)
        allc = np.arange(len(sid))
        rec = {"unit": unit, "gate_rejected_source": rs_.mean(), "gate_depth_auroc_source": auroc(ds, rs_),
               "rejected_with_sisters": rs_[has_sis].mean(), "rejected_without_sisters": rs_[~has_sis].mean()}
        for name, cells in (("retained", ret), ("rejected", rej), ("all", allc)):
            a, r, n, nl = neumono(pn_ot, cs, ct, typ_t, cells)
            rec.update({f"ot_auroc_{name}": a, f"ot_spearman_{name}": r, f"ot_cells_{name}": n})
            a, r, n, nl = neumono(pn_knn, cs, ct, typ_t, cells)
            rec.update({f"knn50_auroc_{name}": a, f"knn50_spearman_{name}": r})
        # sister mass over uniform: OT rows (retained vs rejected) and kNN-10 neighbourhood
        nn10 = NearestNeighbors(n_neighbors=10).fit(Zt).kneighbors(Zs, return_distance=False)
        rsum = P.sum(1)
        for name, cells in (("retained", ret), ("rejected", rej)):
            mo, mk, ho, hk = [], [], [], []
            for i in cells:
                if cs[i] < 0 or cs[i] not in tclones:
                    continue
                T = ct == cs[i]; uni = T.mean()
                mo.append((P[i, T].sum() / rsum[i]) / uni); mk.append(T[nn10[i]].mean() / uni)
                ho.append(bool(T[np.argpartition(-P[i], 10)[:10]].any())); hk.append(bool(T[nn10[i]].any()))
            rec.update({f"ot_sister_mass_over_uniform_median_{name}": float(np.median(mo)) if mo else np.nan,
                        f"ot_sister_mass_over_uniform_mean_{name}": float(np.mean(mo)) if mo else np.nan,
                        f"knn10_sister_share_over_uniform_median_{name}": float(np.median(mk)) if mk else np.nan,
                        f"knn10_sister_share_over_uniform_mean_{name}": float(np.mean(mk)) if mk else np.nan,
                        f"ot_top10_hit_{name}": float(np.mean(ho)) if ho else np.nan,
                        f"knn10_hit_{name}": float(np.mean(hk)) if hk else np.nan,
                        f"sister_scored_cells_{name}": len(mo)})
        rows.append(rec)
        print(unit, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in rec.items()}, flush=True)
    pd.DataFrame(rows).to_csv(OUT / "larry_gate_baselines.tsv", sep="\t", index=False)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    kang()
    larry()

"""Full real-data OT depth benchmark on Kang et al. 2018 (GSE96583 batch 2, PBMC control / IFN-beta 6 h), on TACC.

Same solvers, costs and external methods as the Splatter N = 5,000 benchmark (Figure 2), on real cells:
  internal  every solver of otdb_common.SOLVERS (independent, exact BOT, entropic BOT, entropic UOT, partial OT,
            ConfidenceOT-UOT, ConfidenceOT-BOT; the two ConfidenceOT versions are separate solvers) x costs C1-C4,
            one row = one unit x one cost (all solvers), metrics as run_splatter.fit_one plus per-cell top-1 partners
  external  every external method of the Splatter run (tacc/external_envs.json: WOT, moscot balanced / unbalanced /
            temporal, CINEMA-OT tutorial / default, CINEMA-OTW, OT-CFM, SB-CFM, CellOT), one row = one unit x one method,
            through run_external.py unchanged (authors' preprocessing)

    python run_kang_full.py prepare  --data KANG_DIR --root ROOT [--n 5000] [--reps 5]
    python run_kang_full.py worklist --root ROOT --envs external_envs.json
    python run_kang_full.py work     --worklist ROOT/WORKLIST_internal.tsv      (claim-based, any number of workers)
    python run_kang_full.py collect  --root ROOT
    python run_kang_full.py status   --root ROOT

Units (control lane unless stated; population = authors' cell type; replicate r changes every draw and thinning seed).
N = 5,000 cells per side, or the largest multiple of 100 below 95% of what the control lane can supply when 5,000
disjoint cells per side do not exist (rule applied to every unit, N written in UNITS.tsv):
  A_random            two disjoint random control samples
  A_donor             control cells of donor group G1 -> donor group G2 (the 4 / 4 donor split with the most even
                      cell numbers; different people, natural composition differences)
  B1_same_f           S -> its own binomially thinned copy, f = 1, 0.75, 0.5, 0.25, 0.1 (cell identity is a
                      controlled diagnostic only)
  B2_global_f         S -> disjoint T, all of T thinned at f = 0.75, 0.5, 0.25, 0.1 (f = 1 is A_random)
  B3_conflict_f       only the myeloid cells of T (CD14+ / FCGR3A+ monocytes, dendritic cells) thinned at f
                      (Splatter S2 'conflict': the high-depth populations get a lymphoid-like depth)
  B4_aligned_f        the same populations thinned on both sides (Splatter S2 'aligned')
  C_imbalance         T with CD4 T cells halved and CD14+ monocytes doubled (equal totals)
  D_ctrl_stim         S -> IFN-beta 6 h cells
  E_lost_<type>_f     the population <type> absent from T (its source cells have no counterpart), every one of the 8
                      types in turn, T thinned at f = 1 and 0.5 (Splatter L0 / L1 target depth)
  E_emerged_<type>_f  the population absent from S (its target cells have no counterpart), same types and f
  X_disjoint_f        lymphoid source (CD4 T, CD8 T, NK, B) -> myeloid target (CD14+ / FCGR3A+ monocytes, DC,
                      megakaryocytes), nothing shared, f = 1 and 0.5
Rejection F1 exists only in E and X (cells without a counterpart); everywhere else every rejection is a rejection of a
cell whose population is present on the other side.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import gzip
import importlib.util
import itertools
import json
import socket
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
REPO = Path(os.environ.get("CONFIDENCEOT_REPO", HERE.parent.parent))
BENCH = REPO / "ot_depth_benchmark_20261117"
sys.path[:0] = [str(BENCH)]

SEED = 20261201
N0 = 5000
COSTS = ["C1", "C2", "C3", "C4"]
TYPES = ["CD4 T cells", "CD8 T cells", "NK cells", "B cells", "CD14+ Monocytes", "FCGR3A+ Monocytes",
         "Dendritic cells", "Megakaryocytes"]
MYELOID = ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"]
LYMPHOID = ["CD4 T cells", "CD8 T cells", "NK cells", "B cells"]
MYELOID_MK = MYELOID + ["Megakaryocytes"]
F_THIN = [0.75, 0.5, 0.25, 0.1]
F_SAME = [1.0] + F_THIN
F_E = [1.0, 0.5]


def short(t: str) -> str:
    return {"CD4 T cells": "CD4T", "CD8 T cells": "CD8T", "NK cells": "NK", "B cells": "B", "CD14+ Monocytes": "CD14Mono",
            "FCGR3A+ Monocytes": "FCGR3AMono", "Dendritic cells": "DC", "Megakaryocytes": "Mk"}[t]


def ftag(f: float) -> str:
    return f"f{f:g}".replace(".", "p")


# --------------------------------------------------------------------------------------------------------- loading
def load_kang(d: Path):
    """Demuxlet singlets with an authors' cell type, both lanes, raw integer counts (barcode rule of 02_prepare_kang.py)."""
    import anndata as ad
    import scipy.io
    genes = pd.read_csv(d / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None)
    sym = pd.Index(ad.utils.make_index_unique(pd.Index(genes[1].astype(str).to_numpy())))
    lab = pd.read_csv(d / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t", index_col=0)
    def lane(gsm, mtx):
        X = scipy.io.mmread(gzip.open(d / mtx)).tocsr().T.tocsr()
        bc = pd.read_csv(d / f"{gsm}_barcodes.tsv.gz", header=None)[0].astype(str).to_numpy()
        return X, bc
    Xc, bc_c = lane("GSM2560248", "GSM2560248_2.1.mtx.gz")
    Xs, bc_s = lane("GSM2560249", "GSM2560249_2.2.mtx.gz")
    set_c = set(bc_c)
    key_s = np.array([b.replace("-1", "-11") if b in set_c else b for b in bc_s])
    parts, obs = [], []
    for name, X, keys in (("ctrl", Xc, bc_c), ("stim", Xs, key_s)):
        L = lab.reindex(keys)
        ok = (L.stim == name).to_numpy() & (L.multiplets == "singlet").to_numpy() & L.cell.notna().to_numpy()
        parts.append(sp.csr_matrix(X[ok], dtype=np.float32))
        obs.append(pd.DataFrame({"group": L.cell[ok].astype(str).to_numpy(), "donor": L.ind[ok].astype(str).to_numpy(),
                                 "condition": name}, index=[f"{name}_{k}" for k in keys[ok]]))
    A = ad.AnnData(X=sp.vstack(parts, format="csr"), obs=pd.concat(obs), var=pd.DataFrame(index=sym))
    assert np.allclose(A.X.data, np.round(A.X.data)), "counts are not integers"
    return A[:, np.asarray((A.X > 0).sum(0)).ravel() > 0].copy()


def thin_rows(X, mask, f: float, seed: int):
    """Binomial thinning X' ~ Binomial(X, f) of the rows in mask (integer counts, CSR)."""
    X = sp.csr_matrix(X, dtype=np.float64, copy=True)
    if f < 1.0 and mask.any():
        rng = np.random.default_rng(seed)
        for i in np.flatnonzero(mask):
            lo, hi = X.indptr[i], X.indptr[i + 1]
            X.data[lo:hi] = rng.binomial(X.data[lo:hi].astype(np.int64), f)
        X.eliminate_zeros()
    return X.astype(np.float32)


def feasible_n(bound: float) -> int:
    """N0, or the largest multiple of 100 below 95% of the bound when N0 disjoint cells per side do not exist."""
    return N0 if bound >= N0 / 0.95 else int(np.floor(0.95 * bound / 100) * 100)


# --------------------------------------------------------------------------------------------------------- prepare
def prepare(a) -> None:
    import anndata as ad
    root = a.root; inp = root / "units"; inp.mkdir(parents=True, exist_ok=True)
    global N0
    N0 = a.n
    A = load_kang(a.data)
    o = A.obs
    grp = o.group.to_numpy(); cond = o.condition.to_numpy(); don = o.donor.to_numpy()
    ctrl = np.flatnonzero(cond == "ctrl"); stim = np.flatnonzero(cond == "stim")
    cnt = pd.Series(grp[ctrl]).value_counts()
    p = cnt / cnt.sum()
    # donor split: the 4 / 4 split of the 8 donors with the most even control cell numbers (ties: lexicographic)
    dc = pd.Series(don[ctrl]).value_counts().sort_index()
    best = min((abs(dc[list(g)].sum() - dc.sum() / 2), g) for g in itertools.combinations(dc.index, 4)
               if dc.index[0] in g)[1]
    G1 = sorted(best); G2 = sorted(set(dc.index) - set(best))
    n_g = min(dc[G1].sum(), dc[G2].sum())
    # imbalance target proportions
    q = p.copy(); q["CD4 T cells"] *= 0.5; q["CD14+ Monocytes"] *= 2.0
    oth = [t for t in q.index if t not in ("CD4 T cells", "CD14+ Monocytes")]
    q[oth] *= (1 - q["CD4 T cells"] - q["CD14+ Monocytes"]) / q[oth].sum()
    N_unit = {
        "A_random": feasible_n(len(ctrl) / 2), "A_donor": feasible_n(n_g), "B": feasible_n(len(ctrl) / 2),
        "C_imbalance": feasible_n(min(cnt[t] / (p[t] + q[t]) for t in cnt.index)),
        "D_ctrl_stim": feasible_n(min(len(ctrl), len(stim))),
        "X_disjoint": feasible_n(min(cnt[LYMPHOID].sum(), cnt[MYELOID_MK].sum())),
    }
    for t in TYPES:   # one side with every type, the other without t, disjoint: (1 - p_t) N + N <= count(not t)
        N_unit[f"E_{short(t)}"] = feasible_n((cnt.sum() - cnt[t]) / (2 - p[t]))
    plan, truths = [], []

    def write(unit, r, family, f, s_idx, t_idx, s_mask, t_mask, s_f, t_f, rej_s, rej_t, seed, same=False):
        sp_, tp_ = inp / f"{unit}__r{r}__source.h5ad", inp / f"{unit}__r{r}__target.h5ad"
        tdir = inp / f"{unit}__r{r}"; tdir.mkdir(exist_ok=True)
        for side, idx, mask, ff, rej, path, sd in (("source", s_idx, s_mask, s_f, rej_s, sp_, seed + 1),
                                                   ("target", t_idx, t_mask, t_f, rej_t, tp_, seed)):
            X = thin_rows(A.X[idx], mask, ff, sd)
            ob = o.iloc[idx][["group", "donor", "condition"]].copy()
            ob["kang_cell"] = A.obs_names[idx]
            ob["thinned"] = mask & (ff < 1.0)
            B = ad.AnnData(X=X, obs=ob, var=pd.DataFrame(index=A.var_names))
            B.obs_names = [f"{side[0]}{k}" for k in range(len(idx))]
            B.write_h5ad(path, compression="gzip")
            truths.append(pd.DataFrame({"side": side, "observation_id": B.obs_names, "group": ob.group.to_numpy(),
                                        "should_reject": rej}).assign(_unit=f"{unit}__r{r}"))
        tr = pd.concat([x.drop(columns="_unit") for x in truths if x._unit.iloc[0] == f"{unit}__r{r}"])
        tr.to_csv(tdir / "population_truth.tsv", sep="\t", index=False)
        plan.append({"unit": unit, "rep": r, "family": family, "f": f, "same_cells": same, "n_source": len(s_idx),
                     "n_target": len(t_idx), "n_unmatched_source": int(rej_s.sum()), "n_unmatched_target": int(rej_t.sum()),
                     "source": str(sp_), "target": str(tp_), "truth": str(tdir / "population_truth.tsv")})
        truths.clear()

    for r in range(a.reps):
        rng = np.random.default_rng(SEED + r)
        base = SEED + 1000 * r
        none = lambda k: np.zeros(k, bool)   # noqa: E731
        allm = lambda k: np.ones(k, bool)    # noqa: E731
        # A_random and the B family share S, T
        n = N_unit["A_random"]
        perm = rng.permutation(ctrl); S, T = np.sort(perm[:n]), np.sort(perm[n:2 * n])
        write("A_random", r, "A", 1.0, S, T, none(n), none(n), 1, 1, none(n), none(n), base + 1)
        gd = ctrl[np.isin(don[ctrl], G1)]; hd = ctrl[np.isin(don[ctrl], G2)]; nd = N_unit["A_donor"]
        write("A_donor", r, "A", 1.0, np.sort(rng.choice(gd, nd, replace=False)), np.sort(rng.choice(hd, nd, replace=False)),
              none(nd), none(nd), 1, 1, none(nd), none(nd), base + 2)
        mS, mT = np.isin(grp[S], MYELOID), np.isin(grp[T], MYELOID)
        for k, f in enumerate(F_SAME):
            write(f"B1_same_{ftag(f)}", r, "B1", f, S, S, none(n), allm(n), 1, f, none(n), none(n), base + 10 + k, same=True)
        for k, f in enumerate(F_THIN):
            write(f"B2_global_{ftag(f)}", r, "B2", f, S, T, none(n), allm(n), 1, f, none(n), none(n), base + 20 + k)
            write(f"B3_conflict_{ftag(f)}", r, "B3", f, S, T, none(n), mT, 1, f, none(n), none(n), base + 30 + k)
            write(f"B4_aligned_{ftag(f)}", r, "B4", f, S, T, mS, mT, f, f, none(n), none(n), base + 40 + k)
        # C: S random, T from the rest with the imbalance proportions
        nc = N_unit["C_imbalance"]
        perm = rng.permutation(ctrl); Sc = np.sort(perm[:nc]); rest = perm[nc:]
        k_t = np.floor(q * nc).astype(int); k_t[k_t.idxmax()] += nc - k_t.sum()
        Tc = np.sort(np.concatenate([rng.choice(rest[grp[rest] == t], int(k), replace=False) for t, k in k_t.items() if k > 0]))
        write("C_imbalance", r, "C", 1.0, Sc, Tc, none(nc), none(nc), 1, 1, none(nc), none(nc), base + 50)
        nd2 = N_unit["D_ctrl_stim"]
        write("D_ctrl_stim", r, "D", 1.0, np.sort(rng.choice(ctrl, nd2, replace=False)), np.sort(rng.choice(stim, nd2, replace=False)),
              none(nd2), none(nd2), 1, 1, none(nd2), none(nd2), base + 60)
        # E: one population absent from one side
        for ti, t in enumerate(TYPES):
            ne = N_unit[f"E_{short(t)}"]
            for direction in ("lost", "emerged"):
                perm = rng.permutation(ctrl)
                full = np.sort(perm[:ne]); rest = perm[ne:]
                without = np.sort(rng.choice(rest[grp[rest] != t], ne, replace=False))
                Se, Te = (full, without) if direction == "lost" else (without, full)
                for k, f in enumerate(F_E):
                    rs_, rt_ = grp[Se] == t, grp[Te] == t
                    write(f"E_{direction}_{short(t)}_{ftag(f)}", r, f"E_{direction}", f, Se, Te, none(ne), allm(ne), 1, f,
                          rs_, rt_, base + 100 + 10 * ti + 5 * (direction == "emerged") + k)
        # X: lymphoid -> myeloid, nothing shared
        nx = N_unit["X_disjoint"]
        Sx = np.sort(rng.choice(ctrl[np.isin(grp[ctrl], LYMPHOID)], nx, replace=False))
        Tx = np.sort(rng.choice(ctrl[np.isin(grp[ctrl], MYELOID_MK)], nx, replace=False))
        for k, f in enumerate(F_E):
            write(f"X_disjoint_{ftag(f)}", r, "X", f, Sx, Tx, none(nx), allm(nx), 1, f, allm(nx), allm(nx), base + 200 + k)
        print(f"replicate {r}: {sum(1 for x in plan if x['rep'] == r)} units", flush=True)
    U = pd.DataFrame(plan)
    U.to_csv(root / "UNITS.tsv", sep="\t", index=False)
    info = {"n_cells_ctrl": int(len(ctrl)), "n_cells_stim": int(len(stim)), "n_genes": int(A.n_vars),
            "ctrl_counts_by_type": cnt.to_dict(), "donor_groups": {"G1": G1, "G2": G2}, "N_by_unit_family": N_unit,
            "imbalance_target_proportions": q.round(4).to_dict(), "seed": SEED, "reps": a.reps}
    (root / "PREPARE.json").write_text(json.dumps(info, indent=1, default=int))
    print(json.dumps(info, indent=1, default=int)); print(f"{len(U)} units -> {root / 'UNITS.tsv'}")


# -------------------------------------------------------------------------------------------------------- worklist
def safe(x: str) -> str:
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in str(x))


def worklist(a) -> None:
    U = pd.read_csv(a.root / "UNITS.tsv", sep="\t")
    envs = json.loads(Path(a.envs).read_text())
    internal, external = [], []
    for i, u in enumerate(U.itertuples()):
        uid = f"{u.unit}__r{u.rep}"
        meta = {"unit": u.unit, "replicate": int(u.rep), "family": u.family, "f": float(u.f)}
        size = int(u.n_source) * int(u.n_target)
        for cost in COSTS:
            job = {"index": i, "unit": u.unit, "rep": int(u.rep), "family": u.family, "f": float(u.f),
                   "same_cells": bool(u.same_cells), "source": u.source, "target": u.target, "truth": u.truth}
            internal.append({"dataset": "kang", "row_id": safe(f"{uid}__{cost}"), "stage": "internal", "cost": cost,
                             "size": size, "job": json.dumps(job)})
        for method, env in envs["methods"].items():
            job = {"method": method, "python": envs["envs"][env], "source": u.source, "target": u.target, "truth": u.truth,
                   "meta": meta | {"case": u.family, "level": u.unit, "pair_id": uid}, "extra": envs.get("extra", {}).get(method, [])}
            external.append({"dataset": "kang_ext", "row_id": safe(f"{uid}__{method}"), "stage": method, "cost": "own",
                             "size": size, "job": json.dumps(job)})
    for name, rows in (("internal", internal), ("external", [x for x in external if x["stage"] != "cellot"]),
                       ("cellot", [x for x in external if x["stage"] == "cellot"])):
        t = pd.DataFrame(rows)
        t["out"] = [str(a.root / "rows" / name / x) for x in t.row_id]
        t = t.sort_values("size", ascending=False, kind="stable").reset_index(drop=True)
        dest = a.root / f"WORKLIST_{name}.tsv"
        if dest.exists() and not pd.read_csv(dest, sep="\t").row_id.equals(t.row_id):
            sys.exit(f"{dest} exists and differs; not overwritten (use a new root)")
        t.to_csv(dest, sep="\t", index=False)
        print(f"{name}: {len(t)} rows -> {dest}")


# ------------------------------------------------------------------------------------------------------------- fit
_STATUS: list = []


def _patch():
    """Record solver convergence flags without changing any computation (the wrapped functions are called unchanged)."""
    import confidenceot
    import confidenceot._cpu_uot as cu
    if getattr(cu, "_kang_patched", False):
        return
    orig_uot = cu.solve_fixed_bidirectional_uot
    def uot(*args, **kw):
        res = orig_uot(*args, **kw); _STATUS.append(("uot", bool(getattr(res, "converged", True)))); return res
    cu.solve_fixed_bidirectional_uot = uot
    orig_fit = confidenceot.ConfidenceOT.fit
    def fit(self, *args, **kw):
        res = orig_fit(self, *args, **kw)
        _STATUS.append(("co", bool(getattr(res, "inner_converged", True)), bool(getattr(res, "outer_converged", True))))
        return res
    confidenceot.ConfidenceOT.fit = fit
    cu._kang_patched = True


def nc_nf(adata):
    X = sp.csr_matrix(adata.X)
    return np.asarray(X.sum(1)).ravel(), np.diff(X.indptr)


def top1(W, ok_rows):
    """Top-1 partner (column index) per row of W, -1 where the row is not assigned."""
    j = np.full(W.shape[0], -1)
    if ok_rows.any():
        j[ok_rows] = W[ok_rows].argmax(1)
    return j


def fit_unit(job: dict) -> dict:
    """One unit x one cost, every solver. Metrics as run_splatter.fit_one (same functions, same definitions), plus the
    convergence flag, B1 identity diagnostics and the per-cell top-1 partner table."""
    import anndata as ad
    import otdb_common as oc
    from scipy.stats import spearmanr
    _patch()
    rows, trans, gates, cells, err = [], [], [], [], []
    keys = {k: job[k] for k in ("unit", "rep", "family", "f")}
    try:
        S, T = ad.read_h5ad(job["source"]), ad.read_h5ad(job["target"])
        truth = pd.read_csv(job["truth"], sep="\t").set_index(["side", "observation_id"])
        gs = S.obs.group.astype(str).to_numpy(); gt = T.obs.group.astype(str).to_numpy()
        rs = truth.loc[[("source", x) for x in S.obs_names]].should_reject.to_numpy(bool)
        rt = truth.loc[[("target", x) for x in T.obs_names]].should_reject.to_numpy(bool)
        sc_, sf_ = nc_nf(S); tc_, tf_ = nc_nf(T)
        groups = sorted(set(gs) | set(gt))
        def eta2(lc, g):
            s = pd.Series(lc); m = s.groupby(g).transform("mean")
            return float(((m - s.mean()) ** 2).sum() / max(((s - s.mean()) ** 2).sum(), 1e-300))
        data_info = {"eta2_depth_group_source": eta2(np.log10(sc_), gs), "eta2_depth_group_target": eta2(np.log10(tc_), gt),
                     "median_ncount_source": float(np.median(sc_)), "median_ncount_target": float(np.median(tc_)),
                     "median_nfeature_source": float(np.median(sf_)), "median_nfeature_target": float(np.median(tf_))}
        cost = job["cost"]; idx = job["index"]
        X, Y, diag, cos = oc.coordinates(S, T, 20260925 + idx, cost)
        C, Xc, Yc, scale, rng = oc.cost_matrix(X, Y, cos, idx)
        for solver in oc.SOLVERS:
            _STATUS.clear(); t1 = time.time()
            # one solver per call gives the same couplings as one joint call (solvers share no generator state:
            # solve_all copies rng for both ConfidenceOT versions, the other solvers do not draw)
            r = oc.solve_all(C, Xc, Yc, scale, rng, idx, solvers=(solver,))[solver]
            key = keys | {"cost": cost, "solver": solver}
            if "error" in r:
                rows.append(key | {"status": r["error"]}); continue
            P = r["coupling"]; n, m = P.shape
            conv = "converged"
            if solver in ("emd", "sinkhorn"):
                me = r.get("marginal_error", np.nan)
                conv = "converged" if np.isfinite(me) and me <= 1e-3 else "not converged (marginal error)"
            elif solver == "uot":
                conv = "not converged (iteration cap)" if any(s[0] == "uot" and not s[1] for s in _STATUS) else "converged"
            elif solver in ("confidenceot", "confidenceot_bot"):
                co = [s for s in _STATUS if s[0] == "co"]
                if co and not (co[-1][1] and co[-1][2]):
                    conv = "not converged (" + " ".join(x for x, ok in (("inner", co[-1][1]), ("outer", co[-1][2])) if not ok) + ")"
            finite = bool(np.isfinite(P).all())
            row = key | {"status": "ok" if finite else "numerical failure (NaN/Inf)", "convergence": conv,
                         "seconds": round(time.time() - t1, 1), **data_info, "n_source": n, "n_target": m,
                         "n_unmatched_source": int(rs.sum()), "n_unmatched_target": int(rt.sum()),
                         "mnncov_weight": diag.get("mnncred_weight", np.nan), "marginal_error": r.get("marginal_error", np.nan)}
            if not finite:
                rows.append(row); continue
            row |= oc.group_metrics(P, gs, gt, sc_, tc_)
            row |= oc.depth_metrics(P, sc_, tc_, sf_, tf_)
            rsum, csum = P.sum(1) * n, P.sum(0) * m
            for side, s_, msk in (("source", rsum, rs), ("target", csum, rt)):
                row[f"transported_share_shared_{side}"] = float(s_[~msk].mean()) if (~msk).any() else np.nan
                row[f"transported_share_unmatched_{side}"] = float(s_[msk].mean()) if msk.any() else np.nan
            sg = r.get("source_gate"); tg = r.get("target_gate")
            gated = sg is not None
            if gated:
                row["rejection_cost"] = r["rejection_cost"]
                for side, g, msk, cnt in (("source", sg, rs, sc_), ("target", tg, rt, tc_)):
                    rej = ~g
                    row[f"rejected_fraction_shared_{side}"] = float(rej[~msk].mean()) if (~msk).any() else np.nan
                    row[f"rejected_fraction_unmatched_{side}"] = float(rej[msk].mean()) if msk.any() else np.nan
                    sh = ~msk
                    row[f"rejection_depth_corr_{side}"] = (float(spearmanr(np.log10(cnt[sh]), rej[sh]).statistic)
                                                           if sh.sum() > 2 and 0 < rej[sh].sum() < sh.sum() else np.nan)
                Am = P * np.outer(sg, tg)
                row["asserted_mass"] = float(Am.sum())
                if Am.sum() > 0:
                    row["false_asserted_share"] = float((Am * (gs[:, None] != gt[None, :])).sum() / Am.sum())
                    row |= {f"asserted_{k}": v for k, v in oc.depth_metrics(Am, sc_, tc_, sf_, tf_).items()}
                    ga = oc.group_metrics(Am, gs, gt, sc_, tc_)
                    row["asserted_correct_mass"] = ga.get("correct_mass", np.nan)
                    row["asserted_depth_corr_count_within"] = ga.get("depth_corr_count_within", np.nan)
                for side, ids, g, cnt, fea, grp, msk in (("source", S.obs_names, sg, sc_, sf_, gs, rs),
                                                         ("target", T.obs_names, tg, tc_, tf_, gt, rt)):
                    gates.append(pd.DataFrame({**keys, "cost": cost, "solver": solver, "side": side, "cell": ids, "group": grp,
                                               "should_reject": msk, "rejected": ~g, "ncount": cnt, "nfeature": fea}))
                W = Am
                ok_s = sg & (W.sum(1) > 0); ok_t = tg & (W.sum(0) > 0)
            else:
                W = P
                ok_s = W.sum(1) > 0; ok_t = W.sum(0) > 0
            js, jt = top1(W, ok_s), top1(W.T, ok_t)
            # per-cell top-1 partner on the method's own support (gated: retained x retained); -1 = not assigned
            for side, ids, grp, msk, cnt, j, og, ok in (("source", S.obs_names, gs, rs, sc_, js, gt, ok_s),
                                                        ("target", T.obs_names, gt, rt, tc_, jt, gs, ok_t)):
                cells.append(pd.DataFrame({**keys, "cost": cost, "solver": solver, "side": side, "cell": ids, "group": grp,
                                           "should_reject": msk, "ncount": cnt, "assigned": ok, "partner": j,
                                           "partner_group": np.where(j >= 0, og[np.maximum(j, 0)], "")}))
            if job["same_cells"]:
                row["identity_top1"] = float((js == np.arange(n))[ok_s].mean()) if ok_s.any() else np.nan
                row["identity_mass"] = float(np.trace(W) / W.sum()) if W.sum() > 0 else np.nan
            hit = (js >= 0) & (gs == np.where(js >= 0, gt[np.maximum(js, 0)], ""))
            row["top1_correct_source"] = float(hit[ok_s].mean()) if ok_s.any() else np.nan
            row["assigned_fraction_source"] = float(ok_s.mean()); row["assigned_fraction_target"] = float(ok_t.mean())
            rows.append(row)
            M = pd.DataFrame(P, index=gs, columns=gt).groupby(level=0).sum().T.groupby(level=0).sum().T
            M = M.reindex(index=groups, columns=groups, fill_value=0.0)
            for a_ in groups:
                for b_ in groups:
                    trans.append(key | {"source_group": a_, "target_group": b_, "mass": float(M.loc[a_, b_])})
    except Exception:
        err.append(traceback.format_exc()[-3000:])
    return {"rows": rows, "gates": gates, "cells": cells, "err": err, "tables": {"TRANSITIONS": trans}}


def write_row(out: Path, r: dict) -> int:
    if r.get("rows"):
        pd.DataFrame(r["rows"]).to_csv(out / "metrics.tsv", sep="\t", index=False)
    if r.get("gates"):
        pd.concat(r["gates"]).to_csv(out / "gates.tsv.gz", sep="\t", index=False)
    if r.get("cells"):
        pd.concat(r["cells"]).to_csv(out / "cells.tsv.gz", sep="\t", index=False)
    for name, trows in (r.get("tables") or {}).items():
        if trows:
            pd.DataFrame(trows).to_csv(out / f"{name.lower()}.tsv", sep="\t", index=False)
    if r.get("err"):
        (out / "error.txt").write_text("\n\n".join(r["err"]))
    # a row succeeds when every solver returned a finite result (NaN / Inf rows are recorded and marked FAILED)
    ok = bool(r.get("rows")) and not r.get("err") and all(str(x.get("status")) == "ok" for x in r["rows"])
    return 0 if ok else 1


def otdb_tacc():
    spec = importlib.util.spec_from_file_location("otdb_tacc", BENCH / "tacc" / "otdb_tacc.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def work(a) -> None:
    ot_ = otdb_tacc(); w = ot_.v3_worker()
    wl = pd.read_csv(a.worklist, sep="\t")
    owner = f"{socket.gethostname()} pid {os.getpid()} job {os.environ.get('SLURM_JOB_ID', '-')}"
    done = 0
    for row in wl.itertuples():
        out = Path(row.out)
        if (out / "SUCCESS").exists() or (out / "FAILED").exists():
            continue
        out.mkdir(parents=True, exist_ok=True)
        if not w.claim(out, owner):
            continue
        (out / ".claim" / "owner").write_text(owner)
        started = time.time()
        try:
            if row.dataset == "kang_ext":
                code = ot_.run_external_row(row, out)
            else:
                job = json.loads(row.job) | {"cost": row.cost}
                code = write_row(out, fit_unit(job))
        except Exception:
            code = -1; (out / "error.txt").write_text(traceback.format_exc())
        rec = {"row_id": row.row_id, "exit": code, "seconds": round(time.time() - started, 1), "owner": owner}
        (out / "row.json").write_text(json.dumps(rec))
        (out / ("SUCCESS" if code == 0 else "FAILED")).write_text(json.dumps(rec))
        print(row.row_id, "ok" if code == 0 else f"FAILED {code}", f"{rec['seconds']:.0f}s", flush=True)
        done += 1
        if a.max_rows and done >= a.max_rows:
            break
    print(f"worker finished: {done} rows", flush=True)


def status_table(root: Path) -> pd.DataFrame:
    parts = []
    for name in ("internal", "external", "cellot"):
        f = root / f"WORKLIST_{name}.tsv"
        if f.exists():
            wl = pd.read_csv(f, sep="\t"); wl["worklist"] = name; parts.append(wl)
    wl = pd.concat(parts, ignore_index=True)
    def st(o):
        o = Path(o)
        return ("SUCCESS" if (o / "SUCCESS").exists() else "FAILED" if (o / "FAILED").exists()
                else "claimed" if (o / ".claim").exists() else "open")
    wl["status"] = [st(o) for o in wl.out]
    return wl[["row_id", "worklist", "stage", "cost", "size", "status", "out"]]


def collect(a) -> None:
    s = status_table(a.root)
    s.to_csv(a.root / "STATUS.tsv", sep="\t", index=False)
    for wl in ("internal", "external", "cellot"):
        sub = s[s.worklist == wl]
        for name, fn in (("METRICS", "metrics.tsv"), ("TRANSITIONS", "transitions.tsv")):
            ps = [pd.read_csv(Path(o) / fn, sep="\t") for o in sub.out if (Path(o) / fn).exists()]
            if ps:
                pd.concat(ps, ignore_index=True).to_csv(a.root / f"{name}_{wl}.tsv", sep="\t", index=False)
    errs = [f"{Path(o).name}: {(Path(o) / 'error.txt').read_text()}" for o in s.out if (Path(o) / "error.txt").exists()]
    (a.root / "ERRORS.txt").write_text("\n\n".join(errs))
    print(s.groupby(["worklist", "status"]).size().unstack(fill_value=0).to_string()); print(f"{len(errs)} rows with errors")


def status(a) -> None:
    s = status_table(a.root)
    print(s.groupby(["worklist", "stage", "status"]).size().unstack(fill_value=0).to_string())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("prepare"); q.add_argument("--data", type=Path, required=True); q.add_argument("--root", type=Path, required=True)
    q.add_argument("--n", type=int, default=5000); q.add_argument("--reps", type=int, default=5)
    w = sub.add_parser("worklist"); w.add_argument("--root", type=Path, required=True); w.add_argument("--envs", type=Path, required=True)
    k = sub.add_parser("work"); k.add_argument("--worklist", type=Path, required=True); k.add_argument("--max-rows", type=int, default=0)
    for name in ("collect", "status"):
        c = sub.add_parser(name); c.add_argument("--root", type=Path, required=True)
    a = p.parse_args()
    {"prepare": prepare, "worklist": worklist, "work": work, "collect": collect, "status": status}[a.cmd](a)


if __name__ == "__main__":
    main()

"""Zebrafish heart regeneration: two candidate stories and their independent checks (user 2026-12-17), on TACC.

Story A  fibroblast remodelling: is the col11a1a -> col12a1a correspondence of the ConfidenceOT-UOT retained block more than
         a mechanical consequence of selective rejection, abundance and coupling marginals?
Story B  'Myelin cells': is the author label defensible, is the rejection pattern and the 7 dpi abundance reproducible?
LINNAEUS feasibility and the legitimate within-animal lineage tests.

Reads the completed full-cell run (31_zebrafish_full_ot.py, job 1241553, zf_full_20261216: cells.tsv.gz, potentials.npz,
flows.tsv), the 32_zebrafish_biology.py outputs (zf_bio_20261217: per-cell programmes, census, comparator status), the
full-cell inputs (manifest.csv, h5ad) and the authors' metadata + LINNAEUS trees (moslin figshare). No ConfidenceOT fit is
rerun and the implementation is unchanged: the production coupling is REBUILT from its saved potentials and gates
(confidenceot.blockwise internals _rebuild / coupling_block, the code materialize_coupling uses), and the rebuild is checked
against the production flows.tsv before anything is used. No cell, heart or unit is dropped and nothing is subsampled.

Stages
  gpu (CUDA env), per configuration (l5best primary, logcpm sensitivity) and unit, five transport plans on the production
      coordinates and cost:
        CoT          the production ConfidenceOT-UOT coupling (all entries; its retained block = retained x retained)
        UOT, BOT     gate-free KL-UOT and balanced entropic OT (rejection cost 1e6, every cell open; as 32_)
        UOT_refit, BOT_refit   the same two backbones refitted on the ConfidenceOT-retained cells only (uniform marginals
                     on the retained subsets), i.e. 'what an ungated method does once it is handed the same cells'
      For every plan: cell-type x retained-flag group mass, per source cell the mass to every (target type, retained flag)
      group, per target cell the mass from every (source type, retained flag) group, and for the focus source cells the
      mass to every (target heart, target type, retained flag) group. For CoT / UOT / BOT and every focus source type
      with >= 10 retained source cells, three randomisation nulls of the retained-block row composition (B = 1000 draws,
      seed 20261217), computed exactly from the dense focus rows of that plan:
        null_source  random source subset of the same size from the focus type, actual retained targets
        null_target  actual retained source cells, random target retention WITHIN each target type with the observed
                     per-type retained counts (this keeps the target composition of the retained block fixed)
        null_both    both at once
      and the k = 50 nearest target cells (production cost) of every focus source cell, by target type.
  analysis (CPU env): every table and figure listed in the summary it writes.

Declared conventions (used to organise, not to select; every continuous value is written out):
  - focus source types: Fibroblasts (col11a1a), Fibroblasts (col12a1a), Fibroblasts (nppc), Myelin cells.
  - null p-values: (1 + #draws >= observed) / (B + 1) and the lower-tail counterpart; nothing is called significant.
  - gene-level retained vs rejected comparisons: cells of one type on one unit side with >= 10 retained and >= 10 rejected
    cells; genes detected in >= 10% of either group; two-sided Mann-Whitney (asymptotic), Benjamini-Hochberg within the
    comparison; per-heart sign agreement over hearts with >= 5 retained and >= 5 rejected cells. They describe cells; they
    are not validation of a rejection decision made from the same RNA.
  - LINNAEUS: one tree per animal (Hr2 = libraries Hr2a + Hr2b, Hr6 = Hr6a + Hr6v, Hr7 = Hr7a + Hr7v, H8 = H8a + H8v).
    A leaf's clade is its parent node (PLAN_TACC.md section 8); leaves attached directly to the root carry no clade
    information and are left out of every clade test (they are counted in the coverage table). Sensitivity: top-level
    clade (the root's child on the leaf's path). Clade-mate fraction of type X for a focus leaf = X leaves in its clade
    other than itself / (clade size - 1). Retained-vs-rejected difference pooled over animals, null = permutation of the
    retained labels among the focus leaves WITHIN each animal (10,000). Association of retained status with clade
    identity: G statistic summed over animals, same permutation null. Ancestry similarity of two cell types within one
    animal: total-variation distance between their clade distributions, null = permutation of the two labels among the
    pooled leaves (2,000), types with >= 10 clade-assigned leaves in that animal. Clone IDs are never compared across
    animals; scars are embryonic, so none of this is a test of an injury-time transition.
"""
from __future__ import annotations

import argparse
import json
import pickle
import subprocess
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
CONFIGS = ("l5best", "logcpm")
OPEN_C = 1e6
FOCUS = ("Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Myelin cells")
EPI = ("Epicardium (Atrium)", "Epicardium (Ventricle)")
PARTNERS = {"col11a1a": ["Fibroblasts (col11a1a)"], "col12a1a": ["Fibroblasts (col12a1a)"], "epicardium": list(EPI),
            "const.": ["Fibroblasts (const.)"], "cxcl12a": ["Fibroblasts (cxcl12a)"], "nppc": ["Fibroblasts (nppc)"],
            "myelin": ["Myelin cells"], "neuronal": ["Neuronal cells"]}
PLANS_ALL = ("CoT", "UOT", "BOT")
PLANS_REFIT = ("UOT_refit", "BOT_refit")
B_NULL = 1000
SEED = 20261217
K_NN = 50
MIN_NULL = 10
N_PERM = 10000
N_PERM_TVD = 2000
MIN_LEAVES = 10
MIN_DE = 10
MIN_HEART = 5
TREE_OF = {"Hr2a": "Hr2", "Hr2b": "Hr2", "Hr6a": "Hr6", "Hr6v": "Hr6", "Hr7a": "Hr7", "Hr7v": "Hr7", "H8a": "H8", "H8v": "H8"}
# Zebrafish gene lists for Story B (identity and programmes). Myelin structural genes are shared by Schwann cells and
# oligodendrocytes; sox10 is also expressed by sox10-lineage cardiomyocytes in the zebrafish heart, so no single gene
# carries identity.
GLIA_PROGRAMS = {
    "myelin_structural": ["mbpa", "mbpb", "mpz", "pmp22a", "pmp22b", "plp1a", "plp1b", "mag", "prx", "ncmap", "cldnk", "mal"],
    "schwann_neural_crest": ["sox10", "foxd3", "ngfra", "ngfrb", "s100b", "cdh19", "egr2a", "egr2b", "gfap", "sox2", "erbb3b"],
    "neuronal": ["elavl3", "elavl4", "snap25a", "snap25b", "gap43", "stmn2a", "tubb5", "syt1a", "rbfox3a", "phox2bb", "th", "dbh"],
    "repair_injury_glia": ["jun", "junba", "atf3", "gap43", "ngfrb", "gdnfa", "shha", "lgals3a"],
}
CONTAM = {"fibroblast": ["col1a1a", "col1a2", "dcn", "tcf21"], "endothelial": ["kdrl", "cdh5", "fli1a"],
          "immune": ["mfap4", "lyz", "ptprc", "mpeg1.1"], "cardiomyocyte": ["myl7", "vmhc", "myh6", "tnnt2a"],
          "mural": ["acta2", "tagln", "pdgfrb"]}
CORE_MYELIN = ("mbpa", "mpz", "plp1b", "pmp22a")
AUTHOR_COLS = ["so.far.ident", "so.far.ident.subtypes", "zoom.ident", "zoom.subtypes", "work.ident", "work.ident2",
               "paper.ident", "plot.ident", "fibro.subtypes", "CM.ident"]


def git_commit() -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True).stdout.strip()
    except Exception:
        return ""


def parse_unit(u: str) -> tuple[str, str, str]:
    p = u.split("_")  # Zebrafish_<treatment>_<from>_to_<to>
    return p[1], p[2], p[4]


def units(a) -> list[str]:
    return [str(u) for u in pd.read_csv(a.root / "manifest.csv").pair_id]


def read_cells(a, key: str, u: str) -> pd.DataFrame:
    c = pd.read_csv(a.zf / key / u / "cells.tsv.gz", sep="\t", dtype={"orig.ident": str, "Cell_type": str, "Cell": str,
                                                                      "AV": str, "time": str}, keep_default_na=False)
    c["retained"] = c.retained.astype(str).str.lower().eq("true")
    return c


def unit_codes(c: pd.DataFrame) -> dict:
    """Cell-type categories (both sides), type x retained codes, target heart x type x retained codes, focus rows."""
    src, tgt = c[c.side == "source"].reset_index(drop=True), c[c.side == "target"].reset_index(drop=True)
    assert (src.order.to_numpy() == np.arange(len(src))).all() and (tgt.order.to_numpy() == np.arange(len(tgt))).all()
    cats = sorted(set(c.Cell_type)); K = len(cats); code = {x: k for k, x in enumerate(cats)}
    sq, tq = src.Cell_type.map(code).to_numpy(), tgt.Cell_type.map(code).to_numpy()
    sr, tr = src.retained.to_numpy(bool), tgt.retained.to_numpy(bool)
    hearts = sorted(set(tgt["orig.ident"])); hcode = {h: k for k, h in enumerate(hearts)}
    th = tgt["orig.ident"].map(hcode).to_numpy()
    focus = np.flatnonzero(src.Cell_type.isin(FOCUS).to_numpy())
    return {"cats": cats, "K": K, "sq": sq, "tq": tq, "sr": sr, "tr": tr, "s_code": sq * 2 + sr, "t_code": tq * 2 + tr,
            "hearts": hearts, "t_hcode": (th * K + tq) * 2 + tr, "n_ht": len(hearts) * K * 2, "focus": focus,
            "focus_type": src.Cell_type.to_numpy()[focus], "src": src, "tgt": tgt}


def group_layout(K: int) -> tuple[np.ndarray, np.ndarray]:
    g = np.arange(2 * K)
    return g // 2, g % 2  # type, retained flag


# ---------------------------------------------------------------------------------------------------------------- gpu
def stage_gpu(a) -> None:
    import torch
    import otdb_common as oc
    from confidenceot import ConfidenceOT
    from confidenceot.blockwise import CoordinateCost, _full_precision_matmul, _rebuild
    if not torch.cuda.is_available():
        raise SystemExit("no CUDA device")
    dev = torch.device("cuda"); f64 = torch.float64

    def hot(codes, n_codes):
        H = torch.zeros((len(codes), n_codes), device=dev, dtype=f64)
        H[torch.arange(len(codes), device=dev), torch.as_tensor(np.asarray(codes, np.int64), device=dev)] = 1.0
        return H

    def scan(cost, res, s_code, t_code, C, focus, t_hcode, n_ht):
        """One pass over the coupling blocks: group masses, per-cell group masses, dense focus rows."""
        _, geometry, blocks, pot, _, _ = _rebuild(cost, res, None)
        n, m = cost.shape
        Th, Sh, THT = hot(t_code, C), hot(s_code, C), hot(t_hcode, n_ht)
        G = torch.zeros((C, C), device=dev, dtype=f64); src = torch.zeros((n, C), device=dev, dtype=f64)
        tgt = torch.zeros((C, m), device=dev, dtype=f64); F = torch.zeros((len(focus), m), device=dev, dtype=f64)
        pos = np.full(n, -1); pos[focus] = np.arange(len(focus))
        with _full_precision_matmul(torch):
            for start, stop in blocks.ranges:
                _, P = blocks.coupling_block(start, stop, pot.log_u, pot.log_v)
                P = P.to(f64)
                bt = P @ Th
                src[start:stop] = bt; tgt += Sh[start:stop].T @ P; G += Sh[start:stop].T @ bt
                loc = np.flatnonzero(pos[start:stop] >= 0)
                if len(loc):
                    F[torch.as_tensor(pos[start:stop][loc], device=dev)] = P[torch.as_tensor(loc, device=dev)]
                del P, bt
            FHT = F @ THT
        out = {"group_mass": G.cpu().numpy(), "source_groups": src.cpu().numpy().astype(np.float32),
               "target_groups": tgt.T.cpu().numpy().astype(np.float32), "focus_heart_groups": FHT.cpu().numpy().astype(np.float32)}
        del Th, Sh, THT, G, src, tgt, FHT
        return out, F

    def rand_subset(rng, n, k, bs):
        M = np.zeros((bs, n), bool)
        pick = np.argpartition(rng.random((bs, n)), k - 1, axis=1)[:, :k]
        M[np.arange(bs)[:, None], pick] = True
        return M

    def rand_target(rng, tq, tr, bs):
        M = np.zeros((bs, len(tq)), bool)
        for q in np.unique(tq):
            idx = np.flatnonzero(tq == q); k = int(tr[idx].sum())
            if k == 0:
                continue
            if k == len(idx):
                M[:, idx] = True; continue
            pick = np.argpartition(rng.random((bs, len(idx))), k - 1, axis=1)[:, :k]
            M[np.arange(bs)[:, None], idx[pick]] = True
        return M

    def nulls(F, uc, rng, Tm):
        """Retained-block composition (mass per target type) for each focus type: observed and three nulls. Tm holds the
        B random within-type target retentions of this unit (the same draws for every plan and focus type)."""
        K = uc["K"]; tq, tr = uc["tq"], uc["tr"]
        TK = hot(tq, K); trt = torch.as_tensor(tr, device=dev, dtype=f64)
        out = {}
        for ft in FOCUS:
            rows = np.flatnonzero(uc["focus_type"] == ft)
            r = uc["sr"][uc["focus"][rows]]
            if r.sum() < MIN_NULL:
                continue
            PF = F[torch.as_tensor(rows, device=dev)]
            rt = torch.as_tensor(r, device=dev, dtype=f64)
            w_obs = rt @ PF
            res = {"observed": ((w_obs * trt) @ TK).cpu().numpy()}
            for kind in ("null_source", "null_target", "null_both"):
                if kind != "null_target" and r.all():
                    continue  # every focus cell retained: a random same-size subset is the observed set
                acc = []
                for b0 in range(0, B_NULL, 200):
                    bs = min(200, B_NULL - b0)
                    if kind == "null_target":
                        W = w_obs[None, :].expand(bs, -1)
                    else:
                        W = torch.as_tensor(rand_subset(rng, len(rows), int(r.sum()), bs), device=dev, dtype=f64) @ PF
                    T = trt[None, :].expand(bs, -1) if kind == "null_source" else \
                        torch.as_tensor(Tm[b0:b0 + bs], device=dev, dtype=f64)
                    acc.append(((W * T) @ TK).cpu().numpy())
                    del W, T
                res[kind] = np.concatenate(acc)
            out[ft] = res
            del PF
        return out

    def knn(X, Y, focus, tq, K):
        Xt = torch.as_tensor(np.asarray(X, np.float64)[focus], device=dev)
        Yt = torch.as_tensor(np.asarray(Y, np.float64), device=dev)
        y2 = (Yt * Yt).sum(1)
        out = np.zeros((len(focus), K), np.int32)
        tqt = torch.as_tensor(tq, device=dev)
        for s in range(0, len(focus), 512):
            x = Xt[s:s + 512]
            d2 = (x * x).sum(1)[:, None] + y2[None, :] - 2 * x @ Yt.T
            idx = torch.topk(d2, min(K_NN, Yt.shape[0]), dim=1, largest=False).indices
            lab = tqt[idx]
            for k in range(K):
                out[s:s + 512, k] = (lab == k).sum(1).cpu().numpy()
        return out

    def fit_open(cost, backbone):
        t0 = time.time()
        model = ConfidenceOT(backbone=backbone, variant="exact", rejection_cost=OPEN_C, epsilon=oc.EPSILON,
                             lambda_a=oc.LAMBDA, lambda_b=oc.LAMBDA, source_rejection_budget=0.95,
                             target_rejection_budget=0.95, enforce_rejection_budget=False, tolerance=oc.TOL,
                             device="cuda", cuda_dtype="float64")
        res = model.fit_blockwise(cost)
        rec = {"backbone": backbone, "all_open": bool(np.all(res.source_gate) and np.all(res.target_gate)),
               "outer_converged": bool(res.outer_converged), "inner_converged": bool(res.inner_converged),
               "inner_iterations": int(res.total_inner_iterations), "cycle": bool(res.cycle_detected),
               "seconds": round(time.time() - t0, 1)}
        assert rec["all_open"], rec
        return res, rec

    prev_status = {}
    ps = a.prev / "tables" / "comparator_status.json"
    if ps.exists():
        prev_status = json.loads(ps.read_text())
    for key in CONFIGS:
        for u in units(a):
            o = a.out / "gpu" / key / u; o.mkdir(parents=True, exist_ok=True)
            if (o / "done.json").exists():
                print("done", key, u, flush=True); continue
            rng = np.random.default_rng([SEED, CONFIGS.index(key), units(a).index(u)])
            c = read_cells(a, key, u); uc = unit_codes(c); K = uc["K"]; C = 2 * K
            pz = np.load(a.zf / key / u / "potentials.npz", allow_pickle=False)
            X, Y, scale = pz["X"].astype(np.float64), pz["Y"].astype(np.float64), float(pz["scale"])
            cost = CoordinateCost(X, Y, scale)
            n, m = cost.shape
            assert n == len(uc["src"]) and m == len(uc["tgt"])
            assert (pz["source_gate"].astype(bool) == uc["sr"]).all() and (pz["target_gate"].astype(bool) == uc["tr"]).all()
            rec = {"unit": u, "config": key, "commit": git_commit(), "cats": uc["cats"], "hearts": uc["hearts"],
                   "n_source": n, "n_target": m, "plans": {}}
            # --- CoT: rebuild the production coupling and check it against flows.tsv
            cot = SimpleNamespace(log_u=pz["log_u"], log_v=pz["log_v"], source_weights=pz["source_weights"],
                                  target_weights=pz["target_weights"], source_gate=pz["source_gate"].astype(bool),
                                  target_gate=pz["target_gate"].astype(bool), rejection_cost=float(pz["rejection_cost"]),
                                  epsilon=float(pz["epsilon"]), block_rows=int(pz["block_rows"]), dtype=str(pz["dtype"]),
                                  device="cuda", inner_converged=True)
            plans = {"CoT": (cot, {"rebuilt_from": "potentials.npz"})}
            for name, bb in (("UOT", "uot"), ("BOT", "balanced")):
                plans[name] = fit_open(cost, bb)
            gt, gr = group_layout(K)
            Tm = rand_target(rng, uc["tq"], uc["tr"], B_NULL)
            for name, (res, prec) in plans.items():
                t0 = time.time()
                out, F = scan(cost, res, uc["s_code"], uc["t_code"], C, uc["focus"], uc["t_hcode"], uc["n_ht"])
                G = out["group_mass"]
                M = np.zeros((C, K)); M[np.arange(C), gt] = 1.0
                T_all = M.T @ G @ M  # type x type over all entries
                prec["total_mass"] = float(G.sum())
                if name == "CoT":
                    f = pd.read_csv(a.zf / key / u / "flows.tsv", sep="\t")
                    code = {x: k for k, x in enumerate(uc["cats"])}
                    for sup in ("all", "active"):
                        ref = np.zeros((K, K))
                        for s_, t_, mm in zip(f[f.support == sup].source_type, f[f.support == sup].target_type,
                                              f[f.support == sup].mass):
                            ref[code[s_], code[t_]] += mm
                        # groups are type * 2 + retained, so the retained groups are the types in order
                        mine = T_all if sup == "all" else G[np.ix_(gr == 1, gr == 1)]
                        dmax = float(np.abs(mine - ref).max() / max(ref.sum(), 1e-300))
                        prec[f"max_rel_diff_vs_production_{sup}"] = dmax
                        assert dmax < 1e-6, (key, u, sup, dmax)
                else:
                    pv = prev_status.get(f"{key} {u}", {}).get(name, {})
                    if pv:
                        prec["total_mass_32"] = pv.get("total_mass")
                        prec["abs_diff_total_mass_vs_32"] = abs(prec["total_mass"] - pv.get("total_mass", np.nan))
                arrays = dict(out)
                if name in PLANS_ALL:
                    nl = nulls(F, uc, rng, Tm)
                    for ft, d in nl.items():
                        for kind, v in d.items():
                            arrays[f"{kind}|{ft}"] = v
                np.savez_compressed(o / f"plan_{name}.npz", **arrays)
                prec["scan_seconds"] = round(time.time() - t0, 1)
                rec["plans"][name] = prec
                print(key, u, name, json.dumps(prec), flush=True)
                del F
                torch.cuda.empty_cache()
            # --- refits on the retained cells
            si, ti = np.flatnonzero(uc["sr"]), np.flatnonzero(uc["tr"])
            if len(si) and len(ti):
                sub = CoordinateCost(X[si], Y[ti], scale)
                pos = np.full(n, -1); pos[si] = np.arange(len(si))
                fsub = pos[uc["focus"]]; fsub = fsub[fsub >= 0]
                for name, bb in (("UOT_refit", "uot"), ("BOT_refit", "balanced")):
                    res, prec = fit_open(sub, bb)
                    out, F = scan(sub, res, uc["s_code"][si], uc["t_code"][ti], C, fsub, uc["t_hcode"][ti], uc["n_ht"])
                    prec["total_mass"] = float(out["group_mass"].sum())
                    np.savez_compressed(o / f"plan_{name}.npz", source_index=si, target_index=ti, focus_sub=fsub, **out)
                    rec["plans"][name] = prec
                    print(key, u, name, json.dumps(prec), flush=True)
                    del res, F
                    torch.cuda.empty_cache()
            np.savez_compressed(o / "knn.npz", focus=uc["focus"], counts=knn(X, Y, uc["focus"], uc["tq"], K))
            for name in list(plans):
                plans[name] = None
            (o / "done.json").write_text(json.dumps(rec, indent=1))


# ----------------------------------------------------------------------------------------------------------- analysis
def load_plan(a, key, u, name):
    f = a.out / "gpu" / key / u / f"plan_{name}.npz"
    return np.load(f) if f.exists() else None


def decomposition(a, cells) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Row composition of each focus source type under every plan and every (source subset, target subset)."""
    rows, nl, ph, th = [], [], [], []
    for key in CONFIGS:
        for u in units(a):
            treat, t0, t1 = parse_unit(u)
            c = cells[key, u]; uc = unit_codes(c); K = uc["K"]; cats = uc["cats"]; gt, gr = group_layout(K)
            tq, tr = uc["tq"], uc["tr"]
            tcells = {"all": np.bincount(tq, minlength=K), "retained": np.bincount(tq[tr], minlength=K),
                      "rejected": np.bincount(tq[~tr], minlength=K)}
            hearts = uc["hearts"]; H = len(hearts)
            for name in PLANS_ALL + PLANS_REFIT:
                P = load_plan(a, key, u, name)
                if P is None:
                    continue
                G = P["group_mass"]; SG = P["source_groups"].astype(np.float64); FH = P["focus_heart_groups"].astype(np.float64)
                if name in PLANS_REFIT:
                    si = P["source_index"]; fsub = P["focus_sub"]
                    s_type = uc["src"].Cell_type.to_numpy()[si]; s_ret = np.ones(len(si), bool)
                    s_heart = uc["src"]["orig.ident"].to_numpy()[si]
                    f_type = s_type[fsub]; f_ret = np.ones(len(fsub), bool); f_heart = s_heart[fsub]
                    subsets_s, subsets_t = ("retained",), ("retained",)
                else:
                    s_type = uc["src"].Cell_type.to_numpy(); s_ret = uc["sr"]; s_heart = uc["src"]["orig.ident"].to_numpy()
                    f_type = uc["focus_type"]; f_ret = uc["sr"][uc["focus"]]; f_heart = s_heart[uc["focus"]]
                    subsets_s, subsets_t = ("all", "retained", "rejected"), ("all", "retained", "rejected")
                tsel = {"all": np.ones(2 * K, bool), "retained": gr == 1, "rejected": gr == 0}
                col_total = {t: np.bincount(gt[tsel[t]], weights=G[:, tsel[t]].sum(0), minlength=K) for t in tsel}
                for ft in FOCUS:
                    m_ft = s_type == ft
                    if not m_ft.any():
                        continue
                    for ss in subsets_s:
                        ms = m_ft & ({"all": True, "retained": s_ret, "rejected": ~s_ret}[ss])
                        if not ms.any():
                            continue
                        for ts in subsets_t:
                            mass = np.bincount(gt[tsel[ts]], weights=SG[ms][:, tsel[ts]].sum(0), minlength=K)
                            tot = mass.sum()
                            if tot <= 0:
                                continue
                            ct = col_total[ts]; cts = ct / ct.sum() if ct.sum() > 0 else np.full(K, np.nan)
                            ab = tcells[ts] / max(tcells[ts].sum(), 1)
                            for q in range(K):
                                rows.append({"config": key, "unit": u, "treatment": treat, "step": f"{t0}->{t1}", "plan": name,
                                             "source_type": ft, "source_subset": ss, "target_subset": ts,
                                             "source_cells": int(ms.sum()), "target_type": cats[q], "mass": mass[q],
                                             "row_share": mass[q] / tot, "column_marginal_share": cts[q],
                                             "share_over_column_marginal": (mass[q] / tot) / cts[q] if cts[q] > 0 else np.nan,
                                             "target_cell_share": ab[q], "target_cells": int(tcells[ts][q])})
                    # per source heart and per target heart (focus rows)
                    fm = f_type == ft
                    hl = np.arange(H * K * 2); h_of, q_of, r_of = hl // (2 * K), (hl // 2) % K, hl % 2
                    for ss in subsets_s:
                        msel = fm & ({"all": True, "retained": f_ret, "rejected": ~f_ret}[ss])
                        for hs in sorted(set(f_heart[msel])):
                            mh = msel & (f_heart == hs)
                            for ts in subsets_t:
                                cs = {"all": np.ones_like(r_of, bool), "retained": r_of == 1, "rejected": r_of == 0}[ts]
                                mass = np.bincount(q_of[cs], weights=FH[mh][:, cs].sum(0), minlength=K)
                                if mass.sum() <= 0:
                                    continue
                                for q in range(K):
                                    ph.append({"config": key, "unit": u, "plan": name, "source_type": ft, "source_heart": hs,
                                               "source_subset": ss, "target_subset": ts, "source_cells": int(mh.sum()),
                                               "target_type": cats[q], "row_share": mass[q] / mass.sum()})
                    for ss in subsets_s:
                        msel = fm & ({"all": True, "retained": f_ret, "rejected": ~f_ret}[ss])
                        if not msel.any():
                            continue
                        v = FH[msel].sum(0)
                        for ts in subsets_t:
                            cs = {"all": np.ones_like(r_of, bool), "retained": r_of == 1, "rejected": r_of == 0}[ts]
                            for h in range(H):
                                mh_ = cs & (h_of == h)
                                tot = v[mh_].sum()
                                if tot <= 0:
                                    continue
                                for q in range(K):
                                    val = v[mh_ & (q_of == q)].sum()
                                    th.append({"config": key, "unit": u, "plan": name, "source_type": ft, "source_subset": ss,
                                               "target_subset": ts, "target_heart": hearts[h], "target_type": cats[q],
                                               "share_within_target_heart": val / tot, "heart_mass_share": tot / v[cs].sum()})
                # nulls
                if name in PLANS_ALL:
                    for ft in FOCUS:
                        if f"observed|{ft}" not in P:
                            continue
                        obs = P[f"observed|{ft}"]; so = obs / obs.sum()
                        for kind in ("null_source", "null_target", "null_both"):
                            if f"{kind}|{ft}" not in P:
                                continue
                            Z = P[f"{kind}|{ft}"]; Zs = Z / Z.sum(1, keepdims=True)
                            for q in range(K):
                                z = Zs[:, q]
                                nl.append({"config": key, "unit": u, "treatment": treat, "step": f"{t0}->{t1}", "plan": name,
                                           "source_type": ft, "target_type": cats[q], "null": kind, "observed_row_share": so[q],
                                           "null_mean": float(z.mean()), "null_q025": float(np.quantile(z, 0.025)),
                                           "null_q975": float(np.quantile(z, 0.975)), "draws": len(z),
                                           "p_upper": (1 + int((z >= so[q]).sum())) / (len(z) + 1),
                                           "p_lower": (1 + int((z <= so[q]).sum())) / (len(z) + 1)})
    return pd.DataFrame(rows), pd.DataFrame(nl), pd.DataFrame(ph), pd.DataFrame(th)


def incoming(a, cells) -> pd.DataFrame:
    """Column composition of every target type: share of its incoming mass from each source type, by subsets."""
    rows = []
    for key in CONFIGS:
        for u in units(a):
            c = cells[key, u]; uc = unit_codes(c); K = uc["K"]; cats = uc["cats"]; gt, gr = group_layout(K)
            for name in PLANS_ALL + PLANS_REFIT:
                P = load_plan(a, key, u, name)
                if P is None:
                    continue
                TG = P["target_groups"].astype(np.float64)
                if name in PLANS_REFIT:
                    ti = P["target_index"]; t_type = uc["tgt"].Cell_type.to_numpy()[ti]; t_ret = np.ones(len(ti), bool)
                    ssubs, tsubs = ("retained",), ("retained",)
                else:
                    t_type = uc["tgt"].Cell_type.to_numpy(); t_ret = uc["tr"]
                    ssubs, tsubs = ("all", "retained"), ("all", "retained", "rejected")
                for ft in FOCUS:
                    mt = t_type == ft
                    if not mt.any():
                        continue
                    for ts in tsubs:
                        msel = mt & ({"all": True, "retained": t_ret, "rejected": ~t_ret}[ts])
                        if not msel.any():
                            continue
                        for ss in ssubs:
                            cs = np.ones(2 * K, bool) if ss == "all" else gr == 1
                            mass = np.bincount(gt[cs], weights=TG[msel][:, cs].sum(0), minlength=K)
                            if mass.sum() <= 0:
                                continue
                            for q in range(K):
                                rows.append({"config": key, "unit": u, "plan": name, "target_type": ft, "target_subset": ts,
                                             "source_subset": ss, "target_cells": int(msel.sum()), "source_type": cats[q],
                                             "column_share": mass[q] / mass.sum()})
    return pd.DataFrame(rows)


def knn_table(a, cells) -> pd.DataFrame:
    rows = []
    for key in CONFIGS:
        for u in units(a):
            f = a.out / "gpu" / key / u / "knn.npz"
            if not f.exists():
                continue
            z = np.load(f); c = cells[key, u]; uc = unit_codes(c); cats = uc["cats"]
            cnt = z["counts"]; ft_ = uc["src"].Cell_type.to_numpy()[z["focus"]]; ret = uc["sr"][z["focus"]]
            kk = cnt.sum(1, keepdims=True)
            frac = cnt / np.maximum(kk, 1)
            for ft in FOCUS:
                for lab, msk in (("all", ft_ == ft), ("retained", (ft_ == ft) & ret), ("rejected", (ft_ == ft) & ~ret)):
                    if not msk.any():
                        continue
                    mean = frac[msk].mean(0)
                    for q in range(len(cats)):
                        rows.append({"config": key, "unit": u, "source_type": ft, "source_subset": lab, "cells": int(msk.sum()),
                                     "target_type": cats[q], "mean_knn_fraction": float(mean[q]),
                                     "cells_with_any_neighbour_of_type": float((cnt[msk][:, q] > 0).mean())})
    return pd.DataFrame(rows)


def lognorm(X):
    import scipy.sparse as sp
    X = sp.csr_matrix(X, dtype=np.float32)
    tot = np.asarray(X.sum(1)).ravel()
    L = sp.diags(1e4 / np.maximum(tot, 1)) @ X
    L.data = np.log1p(L.data)
    return X, L.tocsr(), tot


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def de_and_programmes(a, cells) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Gene-level retained vs rejected comparisons and glia programme / marker scores for the focus types."""
    import anndata as ad
    from scipy.stats import mannwhitneyu
    man = pd.read_csv(a.root / "manifest.csv").set_index("pair_id")
    de, prog, hearts = [], [], []
    for u in units(a):
        for side in ("source", "target"):
            A = ad.read_h5ad(man.loc[u, f"{side}_h5ad"])
            var = pd.Index(A.var_names.astype(str))
            ct = A.obs.Cell_type.astype(str).to_numpy()
            heart = A.obs["orig.ident"].astype(str).to_numpy()
            fmask = np.isin(ct, FOCUS)
            if not fmask.any():
                continue
            X, L, tot = lognorm(A.X[np.flatnonzero(fmask)])
            ctf, hf = ct[fmask], heart[fmask]
            D = X.copy(); D.data[:] = 1.0
            sets = dict(GLIA_PROGRAMS); sets.update({f"contam_{k}": v for k, v in CONTAM.items()})
            for key in CONFIGS:
                c = cells[key, u]; s = c[c.side == side].reset_index(drop=True)
                assert (s.Cell_type.to_numpy() == ct).all(), (u, side)
                ret = s.retained.to_numpy()[fmask]
                rec = pd.DataFrame({"config": key, "unit": u, "side": side, "cell_type": ctf, "heart": hf, "retained": ret,
                                    "log10_counts": np.log10(np.maximum(tot, 1))})
                for pname, gl in sets.items():
                    idx = [var.get_loc(g) for g in gl if g in var]
                    rec[pname] = np.asarray(L[:, idx].mean(1)).ravel() if idx else np.nan
                    rec[pname + "_any_detected"] = (np.asarray(D[:, idx].sum(1)).ravel() > 0) if idx else False
                idx = [var.get_loc(g) for g in CORE_MYELIN if g in var]
                rec["core_myelin_any"] = np.asarray(D[:, idx].sum(1)).ravel() > 0 if idx else False
                prog.append(rec)
                for ft in FOCUS:
                    m_ = ctf == ft
                    r1, r0 = m_ & ret, m_ & ~ret
                    if r1.sum() < MIN_DE or r0.sum() < MIN_DE:
                        continue
                    det1 = np.asarray(D[r1].mean(0)).ravel(); det0 = np.asarray(D[r0].mean(0)).ravel()
                    keep = np.flatnonzero((det1 >= 0.10) | (det0 >= 0.10))
                    Lk = L[:, keep].toarray()
                    x0, x1 = Lk[r0], Lk[r1]
                    U, p = mannwhitneyu(x0, x1, alternative="two-sided", method="asymptotic", axis=0)
                    aucv = U / (len(x0) * len(x1))
                    q = bh(p)
                    diff = x0.mean(0) - x1.mean(0)
                    agree, nh = np.zeros(len(keep)), 0
                    for h in np.unique(hf[m_]):
                        h1, h0 = r1 & (hf == h), r0 & (hf == h)
                        if h1.sum() >= MIN_HEART and h0.sum() >= MIN_HEART:
                            agree += np.sign(Lk[h0].mean(0) - Lk[h1].mean(0)) == np.sign(diff); nh += 1
                    order = np.argsort(p)
                    for j in order:  # every gene tested
                        de.append({"config": key, "unit": u, "side": side, "cell_type": ft, "gene": var[keep[j]],
                                   "rejected_cells": int(r0.sum()), "retained_cells": int(r1.sum()),
                                   "mean_lognorm_rejected": float(x0[:, j].mean()), "mean_lognorm_retained": float(x1[:, j].mean()),
                                   "diff_rejected_minus_retained": float(diff[j]), "detection_rejected": float(det0[keep[j]]),
                                   "detection_retained": float(det1[keep[j]]), "auc_rejected_over_retained": float(aucv[j]),
                                   "p": float(p[j]), "q_bh": float(q[j]), "genes_tested": len(keep),
                                   "hearts_evaluable": nh, "hearts_same_sign": int(agree[j])})
            print("de", u, side, int(fmask.sum()), flush=True)
    return pd.DataFrame(de), pd.concat(prog, ignore_index=True), pd.DataFrame(hearts)


def prog_auc(prog: pd.DataFrame, prev_pc: pd.DataFrame | None, cells) -> pd.DataFrame:
    """Retained vs rejected AUC (P(rejected > retained)) per programme / covariate, pooled and per heart."""
    from scipy.stats import rankdata

    def auc(x, y):
        x = np.asarray(x, float); y = np.asarray(y, float); x = x[~np.isnan(x)]; y = y[~np.isnan(y)]
        if len(x) == 0 or len(y) == 0:
            return np.nan
        r = rankdata(np.concatenate([x, y]))
        return float((r[: len(x)].sum() - len(x) * (len(x) + 1) / 2) / (len(x) * len(y)))

    cols = list(GLIA_PROGRAMS) + [f"contam_{k}" for k in CONTAM] + ["log10_counts"]
    rows = []
    for (key, u, side, ft), g in prog.groupby(["config", "unit", "side", "cell_type"]):
        groups = [("pooled", g)] + [(h, gh) for h, gh in g.groupby("heart")]
        for hname, gh in groups:
            r1, r0 = gh[gh.retained], gh[~gh.retained]
            need = MIN_DE if hname == "pooled" else MIN_HEART
            if len(r1) < need or len(r0) < need:
                continue
            for v in cols:
                rows.append({"config": key, "unit": u, "side": side, "cell_type": ft, "heart": hname, "variable": v,
                             "rejected_cells": len(r0), "retained_cells": len(r1), "median_rejected": float(r0[v].median()),
                             "median_retained": float(r1[v].median()), "auc_rejected_over_retained": auc(r0[v], r1[v])})
    if prev_pc is not None:  # 32_ programmes and technical covariates, per heart
        pcols = [c_ for c_ in prev_pc.columns if c_ not in ("unit", "side", "order")]
        for (key, u), c in cells.items():
            for side in ("source", "target"):
                s = c[c.side == side].reset_index(drop=True)
                p = prev_pc[(prev_pc.unit == u) & (prev_pc.side == side)].sort_values("order").reset_index(drop=True)
                if len(p) != len(s):
                    continue
                for ft in FOCUS:
                    m_ = (s.Cell_type == ft).to_numpy()
                    if not m_.any():
                        continue
                    for h in ["pooled"] + sorted(set(s.loc[m_, "orig.ident"])):
                        mh = m_ if h == "pooled" else m_ & (s["orig.ident"] == h).to_numpy()
                        r1, r0 = mh & s.retained.to_numpy(), mh & ~s.retained.to_numpy()
                        need = MIN_DE if h == "pooled" else MIN_HEART
                        if r1.sum() < need or r0.sum() < need:
                            continue
                        for v in pcols:
                            rows.append({"config": key, "unit": u, "side": side, "cell_type": ft, "heart": h, "variable": v,
                                         "rejected_cells": int(r0.sum()), "retained_cells": int(r1.sum()),
                                         "median_rejected": float(p.loc[r0, v].median()), "median_retained": float(p.loc[r1, v].median()),
                                         "auc_rejected_over_retained": auc(p.loc[r0, v], p.loc[r1, v])})
    return pd.DataFrame(rows)


def heart_rejection(cells) -> pd.DataFrame:
    rows = []
    for (key, u), c in cells.items():
        for (side, ft, h), g in c[c.Cell_type.isin(FOCUS)].groupby(["side", "Cell_type", "orig.ident"]):
            rows.append({"config": key, "unit": u, "side": side, "cell_type": ft, "heart": h, "AV": ";".join(sorted(set(g.AV))),
                         "cells": len(g), "rejected": int((~g.retained).sum()), "rejected_fraction": float((~g.retained).mean())})
    return pd.DataFrame(rows)


def config_agreement(cells) -> pd.DataFrame:
    rows = []
    for u in sorted({u for _, u in cells}):
        x, y = cells["l5best", u], cells["logcpm", u]
        assert (x.obs_name.values == y.obs_name.values).all()
        for side in ("source", "target"):
            for ft in FOCUS:
                m_ = ((x.side == side) & (x.Cell_type == ft)).to_numpy()
                if not m_.any():
                    continue
                ra, rb = ~x.retained.to_numpy()[m_], ~y.retained.to_numpy()[m_]
                rows.append({"unit": u, "side": side, "cell_type": ft, "cells": int(m_.sum()),
                             "l5best_rejected_fraction": float(ra.mean()), "logcpm_rejected_fraction": float(rb.mean()),
                             "rejected_both": int((ra & rb).sum()), "retained_both": int((~ra & ~rb).sum()),
                             "rejected_l5best_only": int((ra & ~rb).sum()), "rejected_logcpm_only": int((~ra & rb).sum()),
                             "cell_level_agreement": float((ra == rb).mean())})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------- identity (Story B)
def myelin_identity(a) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Author sub-labels of the cells labelled 'Myelin cells', and a marker panel per sample (Myelin / Neuronal / rest)."""
    import anndata as ad
    md = pd.read_csv(a.meta / "Zebrafish_metadata.csv", dtype=str, keep_default_na=False,
                     usecols=lambda c: c in (["Cell", "orig.ident", "time", "morphine", "inhib", "AV", "Cell_type"] + AUTHOR_COLS))
    my = md[md.Cell_type == "Myelin cells"]
    lab = []
    for col in [c for c in AUTHOR_COLS if c in md.columns]:
        for (t, mo, ih, v), n in my.groupby(["time", "morphine", "inhib", col]).size().items():
            lab.append({"column": col, "time": t, "morphine": mo, "inhib": ih, "value": v, "myelin_cells": int(n)})
        # what else carries the same sub-label (is the author sub-cluster wider than the Cell_type label?)
        for v in sorted(set(my[col])):
            tot = md[md[col] == v].Cell_type.value_counts()
            for ct_, n in tot.items():
                lab.append({"column": col, "time": "all", "morphine": "all", "inhib": "all", "value": v,
                            "myelin_cells": int((my[col] == v).sum()), "cells_with_value_of_type": ct_, "n": int(n)})
    man = pd.read_csv(a.root / "manifest.csv").set_index("pair_id")
    genes = sorted({g for v in GLIA_PROGRAMS.values() for g in v} | {g for v in CONTAM.values() for g in v} | set(CORE_MYELIN)
                   | {"scn4ab", "cd59", "sncga", "apoeb", "itgb4", "phlda2"})
    panel, per_heart, seen = [], [], set()
    for u in units(a):
        treat, t0, t1 = parse_unit(u)
        for side, t in (("source", t0), ("target", t1)):
            k = "Ctrl" if t == "Ctrl" else f"{treat}_{t}"
            if k in seen:
                continue
            seen.add(k)
            A = ad.read_h5ad(man.loc[u, f"{side}_h5ad"])
            var = pd.Index(A.var_names.astype(str))
            X, L, tot = lognorm(A.X)
            ct = A.obs.Cell_type.astype(str).to_numpy(); hh = A.obs["orig.ident"].astype(str).to_numpy()
            avv = A.obs["AV"].astype(str).to_numpy()
            gi = [g for g in genes if g in var]; J = [var.get_loc(g) for g in gi]
            Lg = L[:, J].toarray(); Dg = (X[:, J].toarray() > 0)
            for grp, msk in (("Myelin cells", ct == "Myelin cells"), ("Neuronal cells", ct == "Neuronal cells"),
                             ("all other cells", ~np.isin(ct, ["Myelin cells", "Neuronal cells"]))):
                if not msk.any():
                    continue
                for j, g in enumerate(gi):
                    panel.append({"sample": k, "group": grp, "cells": int(msk.sum()), "gene": g,
                                  "mean_lognorm": float(Lg[msk, j].mean()), "detection": float(Dg[msk, j].mean())})
            core = [gi.index(g) for g in CORE_MYELIN if g in gi]
            anycore = Dg[:, core].any(1) if core else np.zeros(len(ct), bool)
            for h in sorted(set(hh)):
                mh = hh == h; my_ = mh & (ct == "Myelin cells")
                per_heart.append({"sample": k, "heart": h, "AV": ";".join(sorted(set(avv[mh]))), "heart_cells": int(mh.sum()),
                                  "myelin_cells": int(my_.sum()), "myelin_share": float(my_.sum() / mh.sum()),
                                  "myelin_core_marker_positive": int((my_ & anycore).sum()),
                                  "other_cells_core_marker_positive": int((mh & ~(ct == "Myelin cells") & anycore).sum())})
            print("identity", k, A.n_obs, flush=True)
    return pd.DataFrame(lab), pd.DataFrame(panel), pd.DataFrame(per_heart)


# ---------------------------------------------------------------------------------------------------------- LINNAEUS
class _GraphUnpickler(pickle.Unpickler):
    """trees.pkl holds networkx DiGraphs: only networkx graph classes and plain builtins load (as 06_prepare_tacc.py)."""
    OK_BUILTINS = {"dict", "list", "set", "frozenset", "tuple", "str", "int", "float", "bool", "object"}

    def find_class(self, module, name):
        if module.startswith("networkx.classes.") or (module == "builtins" and name in self.OK_BUILTINS):
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"refused: {module}.{name}")


def load_trees(a) -> tuple[pd.DataFrame, pd.DataFrame]:
    with open(a.meta / "trees.pkl", "rb") as fh:
        trees = _GraphUnpickler(fh).load()
    md = pd.read_csv(a.meta / "Zebrafish_metadata.csv", dtype=str, keep_default_na=False,
                     usecols=["Cell", "orig.ident", "time", "morphine", "inhib", "AV", "Cell_type"])
    rows, struct = [], []
    for k, g in trees.items():
        root = [n for n in g.nodes if g.in_degree(n) == 0]
        assert len(root) == 1, k
        root = root[0]
        parent = {v: u for u, v in g.edges()}
        leaves = [n for n in g.nodes if g.out_degree(n) == 0]
        size = pd.Series([parent[l] for l in leaves]).value_counts()
        for l in leaves:
            p, path = parent[l], [l]
            while path[-1] != root:
                path.append(parent[path[-1]])
            top = path[-2] if len(path) >= 3 else root  # path = leaf ... root; root's child on the path
            rows.append({"tree": k, "Cell": l, "clade": f"{k}:{p}", "top_clade": f"{k}:{top}", "root_attached": p == root,
                         "depth": len(path) - 1, "clade_size": int(size[p])})
        ss = size.drop(root, errors="ignore")
        struct.append({"tree": k, "nodes": g.number_of_nodes(), "leaves": len(leaves), "internal_nodes": g.number_of_nodes() - len(leaves),
                       "leaf_bearing_clades": int(len(ss)), "root_attached_leaves": int(size.get(root, 0)),
                       "clade_size_median": float(ss.median()) if len(ss) else np.nan, "clade_size_max": int(ss.max()) if len(ss) else 0,
                       "clade_size_min": int(ss.min()) if len(ss) else 0,
                       "max_depth": int(max(r["depth"] for r in rows if r["tree"] == k))})
    lv = pd.DataFrame(rows).merge(md, on="Cell", how="left")
    assert lv["orig.ident"].notna().all(), "tree leaves missing from the metadata"
    lv["animal"] = lv["orig.ident"].map(lambda h: TREE_OF.get(h, h))
    assert (lv.animal == lv.tree).all(), "tree name does not match the library's animal"
    return lv, pd.DataFrame(struct)


def lineage_coverage(lv: pd.DataFrame, cells) -> pd.DataFrame:
    md_cells = pd.concat([c[["Cell", "orig.ident", "Cell_type"]] for (key, u), c in cells.items() if key == "l5best"]).drop_duplicates("Cell")
    rows = []
    types = list(FOCUS) + list(EPI) + ["Fibroblasts (const.)", "Fibroblasts (cxcl12a)", "Neuronal cells"]
    for h, g in md_cells.groupby("orig.ident"):
        lh = lv[lv["orig.ident"] == h]
        for ct in ["all"] + types:
            n = len(g) if ct == "all" else int((g.Cell_type == ct).sum())
            l_ = lh if ct == "all" else lh[lh.Cell_type == ct]
            rows.append({"heart": h, "animal": TREE_OF.get(h, h), "cell_type": ct, "cells_in_ot": n, "tree_leaves": len(l_),
                         "leaf_fraction": len(l_) / n if n else np.nan, "root_attached": int(l_.root_attached.sum()),
                         "clade_assigned": int((~l_.root_attached).sum()), "clades_occupied": int(l_[~l_.root_attached].clade.nunique()),
                         "median_clade_size": float(l_[~l_.root_attached].clade_size.median()) if len(l_) else np.nan})
    return pd.DataFrame(rows)


def retained_labels(cells, key: str, unit: str, side: str) -> pd.Series:
    c = cells[key, unit]; s = c[c.side == side]
    return pd.Series(s.retained.to_numpy(), index=s.Cell.to_numpy())


def clade_tests(lv: pd.DataFrame, cells, rng) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Within-animal tests: clade-mate composition of retained vs rejected focus cells, and clade association."""
    questions = []
    for treat in ("untreated", "morphine"):
        questions += [(treat, "Fibroblasts (col11a1a)", f"Zebrafish_{treat}_3dpi_to_7dpi", "source"),
                      (treat, "Fibroblasts (col12a1a)", f"Zebrafish_{treat}_3dpi_to_7dpi", "target"),
                      (treat, "Fibroblasts (col12a1a)", f"Zebrafish_{treat}_7dpi_to_30dpi", "source"),
                      (treat, "Myelin cells", f"Zebrafish_{treat}_3dpi_to_7dpi", "target"),
                      (treat, "Myelin cells", f"Zebrafish_{treat}_7dpi_to_30dpi", "source")]
    comp, assoc, percell = [], [], []
    for key in CONFIGS:
        for treat, ft, u, side in questions:
            if (key, u) not in cells:
                continue
            lab = retained_labels(cells, key, u, side)
            for level in ("clade", "top_clade"):
                L = lv[(lv.Cell_type == ft) & lv.Cell.isin(lab.index)].copy()
                L = L[~L.root_attached]  # a root-attached leaf has no clade at either level
                if L.empty:
                    continue
                L["retained"] = lab.loc[L.Cell].to_numpy()
                size = lv[~lv.root_attached].groupby(level).size()
                L["size"] = L[level].map(size).to_numpy()
                fr = {}
                for pname, ptypes in PARTNERS.items():
                    cnt = lv[~lv.root_attached & lv.Cell_type.isin(ptypes)].groupby(level).size()
                    self_ = L.Cell_type.isin(ptypes).astype(int).to_numpy()
                    fr[pname] = (L[level].map(cnt).fillna(0).to_numpy() - self_) / np.maximum(L["size"].to_numpy() - 1, 1)
                for _, r in L.assign(**{f"frac_{p}": v for p, v in fr.items()}).iterrows():
                    percell.append({"config": key, "question_unit": u, "side": side, "cell_type": ft, "level": level,
                                    "animal": r.tree, "heart": r["orig.ident"], "Cell": r.Cell, "retained": bool(r.retained),
                                    "clade": r[level], "clade_size": int(r["size"]), **{f"frac_{p}": float(r[f"frac_{p}"]) for p in PARTNERS}})
                n1, n0 = int(L.retained.sum()), int((~L.retained).sum())
                base = {"config": key, "unit": u, "side": side, "cell_type": ft, "level": level, "treatment": treat,
                        "animals": int(L.tree.nunique()), "retained_leaves": n1, "rejected_leaves": n0,
                        "animals_with_both": int(sum(g.retained.any() and (~g.retained).any() for _, g in L.groupby("tree")))}
                if n1 < MIN_HEART or n0 < MIN_HEART:
                    comp.append({**base, "partner": "", "note": "too few retained or rejected leaves"}); continue
                groups = [np.flatnonzero((L.tree == t).to_numpy()) for t in L.tree.unique()]
                ret = L.retained.to_numpy()
                perms = np.empty((N_PERM, len(ret)), bool)
                for b in range(N_PERM):
                    pr = ret.copy()
                    for gidx in groups:
                        pr[gidx] = ret[gidx][rng.permutation(len(gidx))]
                    perms[b] = pr
                for pname in PARTNERS:
                    v = fr[pname]
                    obs = v[ret].mean() - v[~ret].mean()
                    nd = (perms * v).sum(1) / perms.sum(1) - ((~perms) * v).sum(1) / (~perms).sum(1)
                    comp.append({**base, "partner": pname, "mean_frac_retained": float(v[ret].mean()),
                                 "mean_frac_rejected": float(v[~ret].mean()), "difference": float(obs),
                                 "null_mean": float(nd.mean()), "null_q025": float(np.quantile(nd, 0.025)),
                                 "null_q975": float(np.quantile(nd, 0.975)),
                                 "p_two_sided": (1 + int((np.abs(nd - nd.mean()) >= abs(obs - nd.mean())).sum())) / (N_PERM + 1),
                                 "median_clade_size_retained": float(np.median(L["size"].to_numpy()[ret])),
                                 "median_clade_size_rejected": float(np.median(L["size"].to_numpy()[~ret])), "note": ""})
                # association of retained status with clade identity (G statistic summed over animals)
                cl = pd.factorize(L[level])[0]

                def gstat(rr):
                    g_ = 0.0
                    for gidx in groups:
                        c_ = cl[gidx]; nc = c_.max() + 1
                        tab = np.bincount(c_ * 2 + rr[gidx].astype(int), minlength=2 * nc).reshape(nc, 2).astype(float)
                        tab = tab[tab.sum(1) > 0]
                        if tab.shape[0] < 2 or (tab.sum(0) == 0).any():
                            continue
                        e = tab.sum(1, keepdims=True) * tab.sum(0, keepdims=True) / tab.sum()
                        nz = tab > 0
                        g_ += 2 * float((tab[nz] * np.log(tab[nz] / e[nz])).sum())
                    return g_
                g_obs = gstat(ret)
                g_null = np.array([gstat(perms[b]) for b in range(min(N_PERM, 2000))])
                assoc.append({**base, "G_observed": g_obs, "G_null_mean": float(g_null.mean()),
                              "p_upper": (1 + int((g_null >= g_obs).sum())) / (len(g_null) + 1), "draws": len(g_null)})
    return pd.DataFrame(comp), pd.DataFrame(assoc), pd.DataFrame(percell)


def ancestry_similarity(lv: pd.DataFrame, rng) -> pd.DataFrame:
    rows = []
    L = lv[~lv.root_attached]
    for animal, g in L.groupby("tree"):
        counts = g.Cell_type.value_counts()
        ok = counts[counts >= MIN_LEAVES].index
        for ft in [f for f in FOCUS if f in ok]:
            for other in [o for o in ok if o != ft]:
                a_ = g[g.Cell_type == ft].clade.to_numpy(); b_ = g[g.Cell_type == other].clade.to_numpy()
                cl = np.unique(np.concatenate([a_, b_])); idx = {c: k for k, c in enumerate(cl)}
                ai, bi = np.array([idx[c] for c in a_]), np.array([idx[c] for c in b_])

                def tvd(x, y):
                    return 0.5 * np.abs(np.bincount(x, minlength=len(cl)) / len(x) - np.bincount(y, minlength=len(cl)) / len(y)).sum()
                obs = tvd(ai, bi)
                pool = np.concatenate([ai, bi]); na = len(ai)
                nd = np.empty(N_PERM_TVD)
                for b in range(N_PERM_TVD):
                    pp = pool[rng.permutation(len(pool))]
                    nd[b] = tvd(pp[:na], pp[na:])
                rows.append({"animal": animal, "hearts": ";".join(sorted(set(g["orig.ident"]))), "time": ";".join(sorted(set(g.time))),
                             "morphine": ";".join(sorted(set(g.morphine))), "type_a": ft, "type_b": other,
                             "leaves_a": na, "leaves_b": len(bi), "clades": len(cl), "tvd_observed": float(obs),
                             "tvd_null_mean": float(nd.mean()), "tvd_null_q975": float(np.quantile(nd, 0.975)),
                             "p_upper": (1 + int((nd >= obs).sum())) / (N_PERM_TVD + 1)})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------------------ figures
def figures(a, dec, nl, ph, cov, comp, myh, panel) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fd = a.out / "figures"; fd.mkdir(parents=True, exist_ok=True)
    INK = "#333333"
    plt.rcParams.update({"font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
                         "pdf.fonttype": 42})

    def save(fig, name):
        fig.savefig(fd / f"{name}.png", dpi=300, bbox_inches="tight"); fig.savefig(fd / f"{name}.pdf", bbox_inches="tight")
        plt.close(fig)

    col = {"CoT": "#C0392B", "UOT": "#2C6E9B", "BOT": "#4E8A6B", "UOT_refit": "#7FA7C4", "BOT_refit": "#8FB9A0"}
    for key in CONFIGS:
        for u, ft, q in (("Zebrafish_untreated_3dpi_to_7dpi", "Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)"),
                         ("Zebrafish_untreated_7dpi_to_30dpi", "Myelin cells", "Myelin cells"),
                         ("Zebrafish_untreated_3dpi_to_7dpi", "Myelin cells", "Myelin cells")):
            d = dec[(dec.config == key) & (dec.unit == u) & (dec.source_type == ft) & (dec.target_type == q)]
            if d.empty:
                continue
            combos = [(p, s, t) for p in PLANS_ALL for s in ("all", "retained", "rejected") for t in ("all", "retained")] + \
                     [(p, "retained", "retained") for p in PLANS_REFIT]
            vals, labs, cols = [], [], []
            for p, s, t in combos:
                r = d[(d.plan == p) & (d.source_subset == s) & (d.target_subset == t)]
                if len(r):
                    vals.append(float(r.row_share.iloc[0])); labs.append(f"{p}  S={s}  T={t}"); cols.append(col[p])
            fig, ax = plt.subplots(figsize=(3.6, 0.16 * len(vals) + 0.6))
            ax.barh(range(len(vals)), vals, color=cols); ax.set_yticks(range(len(vals))); ax.set_yticklabels(labs)
            ax.invert_yaxis(); ax.set_xlabel(f"row share {ft} -> {q}")
            ax.set_title(f"{u.replace('Zebrafish_', '')}  {key}", fontsize=7)
            save(fig, f"A_decomposition_{ft.split('(')[-1].rstrip(')').replace(' ', '_')}_{u.split('_', 2)[2]}_{key}")
            z = nl[(nl.config == key) & (nl.unit == u) & (nl.source_type == ft) & (nl.target_type == q)]
            if len(z):
                fig, ax = plt.subplots(figsize=(3.4, 0.25 * len(z) + 0.6))
                for i, (_, r) in enumerate(z.iterrows()):
                    ax.plot([r.null_q025, r.null_q975], [i, i], color=col[r.plan], lw=2)
                    ax.plot(r.null_mean, i, "o", color=col[r.plan], ms=3)
                    ax.plot(r.observed_row_share, i, "x", color=INK, ms=5)
                ax.set_yticks(range(len(z))); ax.set_yticklabels([f"{r.plan}  {r.null}" for _, r in z.iterrows()])
                ax.invert_yaxis(); ax.set_xlabel(f"retained-block row share {ft} -> {q}")
                ax.set_title("x observed; bar null 2.5-97.5%, dot null mean", fontsize=7)
                save(fig, f"A_nulls_{ft.split('(')[-1].rstrip(')').replace(' ', '_')}_{u.split('_', 2)[2]}_{key}")
    # Myelin per-heart share by sample, chamber libraries marked
    if len(myh):
        fig, ax = plt.subplots(figsize=(4.2, 2.2))
        order = [s for s in ["Ctrl", "untreated_3dpi", "untreated_7dpi", "untreated_30dpi", "morphine_3dpi", "morphine_7dpi",
                             "morphine_30dpi", "IWR1_3dpi", "IWR1_7dpi"] if s in set(myh["sample"])]
        for i, s in enumerate(order):
            g = myh[myh["sample"] == s]
            for _, r in g.iterrows():
                mk = "o" if r.AV == "Wholeheart" else ("^" if "Atrium" in r.AV else "v")
                ax.plot(i, 100 * r.myelin_share, mk, color="#7D3C98" if r.AV == "Wholeheart" else "#B4702A", ms=4)
        ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=45, ha="right")
        ax.set_ylabel("Myelin cells, % of heart library")
        ax.set_title("o whole heart, ^ atrium library, v ventricle library", fontsize=7)
        save(fig, "B_myelin_share_per_heart")
    if len(panel):
        p = panel[panel.group == "Myelin cells"].pivot_table(index="gene", columns="sample", values="detection")
        genes = [g for g in ["mbpa", "mbpb", "mpz", "pmp22a", "pmp22b", "plp1b", "mag", "prx", "ncmap", "cldnk", "sox10", "foxd3",
                             "ngfrb", "s100b", "cdh19", "egr2b", "gfap", "elavl3", "elavl4", "snap25a", "gap43", "scn4ab",
                             "col1a1a", "kdrl", "mfap4", "myl7", "tagln"] if g in p.index]
        p = p.loc[genes]
        fig, ax = plt.subplots(figsize=(0.45 * p.shape[1] + 1.2, 0.16 * len(genes) + 0.8))
        im = ax.imshow(p.to_numpy(), aspect="auto", cmap="Purples", vmin=0, vmax=1)
        ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontstyle="italic")
        ax.set_xticks(range(p.shape[1])); ax.set_xticklabels(p.columns, rotation=45, ha="right")
        fig.colorbar(im, ax=ax, label="detection in Myelin cells", shrink=0.6)
        save(fig, "B_myelin_marker_detection")
    if len(comp):
        z = comp[(comp.level == "clade") & comp.partner.isin(["col12a1a", "epicardium", "col11a1a", "const."])]
        for key in CONFIGS:
            zz = z[z.config == key]
            if zz.empty:
                continue
            fig, ax = plt.subplots(figsize=(3.8, 0.22 * len(zz) + 0.6))
            for i, (_, r) in enumerate(zz.iterrows()):
                ax.plot([r.null_q025, r.null_q975], [i, i], color="#B0B5B9", lw=2)
                ax.plot(r.difference, i, "o", color="#C0392B", ms=3)
            ax.axvline(0, color=INK, lw=0.5, ls="--")
            ax.set_yticks(range(len(zz)))
            ax.set_yticklabels([f"{r.treatment} {r.cell_type.split('(')[-1].rstrip(')')} {r.unit.split('_', 2)[2]} {r.side} vs {r.partner}"
                                for _, r in zz.iterrows()])
            ax.invert_yaxis(); ax.set_xlabel("clade-mate fraction, retained minus rejected")
            ax.set_title(f"LINNAEUS within-animal test ({key}); bar = permutation 2.5-97.5%", fontsize=7)
            save(fig, f"L_clade_mate_difference_{key}")


def md(df: pd.DataFrame, n: int = 60) -> str:
    df = df.head(n)
    try:
        return df.to_markdown(index=False, floatfmt=".3f")
    except ImportError:
        return "```\n" + df.to_string(index=False) + "\n```"


def stage_analysis(a) -> None:
    td = a.out / "tables"; td.mkdir(parents=True, exist_ok=True)
    t0 = time.time(); rng = np.random.default_rng(SEED)
    cells = {(key, u): read_cells(a, key, u) for key in CONFIGS for u in units(a)}
    status = {f"{key} {u}": json.loads((a.out / "gpu" / key / u / "done.json").read_text())
              for key in CONFIGS for u in units(a) if (a.out / "gpu" / key / u / "done.json").exists()}
    (td / "gpu_status.json").write_text(json.dumps(status, indent=1))
    dec, nl, ph, th = decomposition(a, cells)
    dec.to_csv(td / "A_decomposition.tsv.gz", sep="\t", index=False); nl.to_csv(td / "A_nulls.tsv", sep="\t", index=False)
    ph.to_csv(td / "A_per_source_heart.tsv.gz", sep="\t", index=False); th.to_csv(td / "A_per_target_heart.tsv.gz", sep="\t", index=False)
    inc = incoming(a, cells); inc.to_csv(td / "A_incoming.tsv.gz", sep="\t", index=False)
    kn = knn_table(a, cells); kn.to_csv(td / "A_knn_composition.tsv", sep="\t", index=False)
    print("decomposition", round(time.time() - t0), "s", flush=True)
    hr = heart_rejection(cells); hr.to_csv(td / "focus_heart_rejection.tsv", sep="\t", index=False)
    ca = config_agreement(cells); ca.to_csv(td / "focus_config_agreement.tsv", sep="\t", index=False)
    de, prog, _ = de_and_programmes(a, cells)
    de.to_csv(td / "retained_vs_rejected_genes.tsv.gz", sep="\t", index=False)
    prog.to_csv(td / "focus_cell_programmes.tsv.gz", sep="\t", index=False)
    prev = a.prev / "tables" / "per_cell_programmes.tsv.gz"
    pa = prog_auc(prog, pd.read_csv(prev, sep="\t") if prev.exists() else None, cells)
    pa.to_csv(td / "retained_vs_rejected_programmes_per_heart.tsv", sep="\t", index=False)
    print("de", round(time.time() - t0), "s", flush=True)
    lab, panel, myh = myelin_identity(a)
    lab.to_csv(td / "B_myelin_author_labels.tsv", sep="\t", index=False); panel.to_csv(td / "B_marker_panel.tsv", sep="\t", index=False)
    myh.to_csv(td / "B_myelin_per_heart.tsv", sep="\t", index=False)
    print("identity", round(time.time() - t0), "s", flush=True)
    lv, struct = load_trees(a)
    struct.to_csv(td / "L_tree_structure.tsv", sep="\t", index=False)
    cov = lineage_coverage(lv, cells); cov.to_csv(td / "L_coverage.tsv", sep="\t", index=False)
    comp, assoc, percell = clade_tests(lv, cells, rng)
    comp.to_csv(td / "L_clade_mate_tests.tsv", sep="\t", index=False); assoc.to_csv(td / "L_clade_association.tsv", sep="\t", index=False)
    percell.to_csv(td / "L_per_leaf.tsv.gz", sep="\t", index=False)
    anc = ancestry_similarity(lv, rng); anc.to_csv(td / "L_ancestry_similarity.tsv", sep="\t", index=False)
    print("lineage", round(time.time() - t0), "s", flush=True)
    figures(a, dec, nl, ph, cov, comp, myh, panel)
    key_rows = dec[(dec.unit == "Zebrafish_untreated_3dpi_to_7dpi") & (dec.source_type == "Fibroblasts (col11a1a)")
                   & (dec.target_type == "Fibroblasts (col12a1a)")]
    lines = [f"# Zebrafish two stories: analysis summary (commit {git_commit()})", "",
             "Generated by 33_zebrafish_two_stories.py analysis; every table in tables/, figures in figures/.", "",
             "## GPU plan checks", "", "```", json.dumps({k: {p: {kk: vv for kk, vv in v.items() if "diff" in kk or kk in ("total_mass", "all_open")}
                                                        for p, v in s["plans"].items()} for k, s in status.items()}, indent=1)[:8000], "```", "",
             "## col11a1a -> col12a1a, untreated 3->7, every plan and subset", "", md(key_rows[["config", "plan", "source_subset", "target_subset",
             "source_cells", "row_share", "column_marginal_share", "share_over_column_marginal", "target_cell_share"]], 80), "",
             "## Nulls for col11a1a -> col12a1a", "", md(nl[(nl.source_type == "Fibroblasts (col11a1a)") & (nl.target_type == "Fibroblasts (col12a1a)")], 60), "",
             "## LINNAEUS clade-mate tests", "", md(comp, 120), "", "## LINNAEUS clade association", "", md(assoc, 60), ""]
    (a.out / "ANALYSIS_SUMMARY.md").write_text("\n".join(lines))
    print("all done", round(time.time() - t0), "s", flush=True)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("gpu", "analysis"))
    p.add_argument("--root", type=Path, required=True, help="full-cell zebrafish inputs (manifest.csv)")
    p.add_argument("--zf", type=Path, required=True, help="31_zebrafish_full_ot.py output (zf_full_20261216)")
    p.add_argument("--prev", type=Path, required=True, help="32_zebrafish_biology.py output (zf_bio_20261217)")
    p.add_argument("--meta", type=Path, required=True, help="moslin figshare dir: Zebrafish_metadata.csv, trees.pkl")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
    {"gpu": stage_gpu, "analysis": stage_analysis}[a.stage](a)


if __name__ == "__main__":
    main()

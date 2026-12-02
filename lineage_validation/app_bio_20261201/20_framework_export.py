"""Standard biological figure framework (user 2026-12-01: "only ConfidenceOT-UOT"): export every table the figures need from
the SAVED fits (10_four_methods.py; cancer_pilots_20261201/02_four_methods.py). No OT is refitted. Only the ConfidenceOT-UOT
coupling and gates are read; the other methods stay on disk untouched and are not shown.

Per application:
  embedding  ONE joint visualisation embedding of all cells of the application's units (union by cell id): log1p CP10k,
             2,000 highly variable genes (scanpy flavour 'seurat'), PCA 50 (seed 0), umap-learn (15 neighbours, min_dist 0.3, seed 0). It is for
             display only; the OT cost is computed on the production coordinates (ranknm256-midrank|none|scale|cos|pca50).
  cells      per unit and side: cell id, UMAP, state, condition, ConfidenceOT-UOT gate, UOT / CoT-UOT row or column mass,
             QC (total counts, detected genes, mitochondrial and ribosomal fraction), programme scores (mean log1p CP10k of
             the gene set), selected marker genes (log1p CP10k).
  transitions T_ab = sum_{i in a, j in b} P_ij / sum_{i in a, j} P_ij per method (CoT-UOT: retained-to-retained coupling),
             with the source state's outgoing mass, retained cells per state, the target state's share of received mass
             (independence expectation) and enrichment = T_ab / expectation.
  rejection  E_k = P(reject | k) / P(reject), source and target separately (CoT-UOT gate).
  links      the 150 largest coupling entries per method (same rule for both), with their share of the transported mass.
  delta      OT-weighted programme change per source cell with non-zero retained outgoing mass:
             s_hat_i = sum_j P_ij s_j / sum_j P_ij, delta_i = s_hat_i - s_i (both methods; eligibility saved).
  deg        CoT-UOT rejected vs retained per side and within the main states (>= 20 / 15 cells per group): scanpy Wilcoxon,
             log2FC, statistic, P, BH-adjusted P, detection in both groups; plus source-state vs target-state contrasts.
Outputs: <APP_BIO_OUT>/framework/<app>/  (TSV / TSV.gz).

    python 20_framework_export.py <app> [<app> ...]
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

PILOT_ROOT = Path(os.environ.get("CANCER_PILOT_ROOT", bc.REPO / "results/cancer_pilots_20261201"))
HALL_HS = ["E2F_TARGETS", "G2M_CHECKPOINT", "P53_PATHWAY", "APOPTOSIS", "INTERFERON_ALPHA_RESPONSE", "INTERFERON_GAMMA_RESPONSE",
           "TNFA_SIGNALING_VIA_NFKB", "INFLAMMATORY_RESPONSE", "EPITHELIAL_MESENCHYMAL_TRANSITION", "MYC_TARGETS_V1",
           "OXIDATIVE_PHOSPHORYLATION", "HYPOXIA", "UNFOLDED_PROTEIN_RESPONSE", "REACTIVE_OXYGEN_SPECIES_PATHWAY"]
ZF_PROG = {"injury_fibroblast": ["col11a1a", "col12a1a", "col12a1b", "postnb", "fn1b", "col5a1", "lum", "sulf2b"],
           "endocardial": ["cdh5", "kdrl", "vwf", "fli1a", "egfl7", "sele"], "nppc_program": ["nppc", "spock3", "crlf1a", "slit2"],
           "proliferation": ["mki67", "top2a", "pcna", "cdk1", "ccnb1", "mcm2"], "epicardial": ["tcf21", "tbx18", "wt1b", "aldh1a2"]}
APPS = {
    "sciplex2": dict(jobs=["sciplex2_Nutlin_5", "sciplex2_Nutlin_10", "sciplex2_Nutlin_50"], state="phase", cond="dose", gmt="hs",
                     genes=["CDKN1A", "MDM2", "TP53I3", "FDXR", "GDF15", "BTG2", "MKI67", "TOP2A", "CCNB1", "CDK1", "PCNA", "MCM2", "HIST1H4C"]),
    "zebrafish": dict(jobs=["zf_ctrl3_s1", "zf_d3d7_s1"], state="Cell_type", cond="time", gmt="zf",
                      genes=["col11a1a", "col12a1a", "postnb", "nppc", "spock3", "vwf", "cdh5", "kdrl", "mki67", "top2a", "tcf21", "col1a2", "myl7", "mpeg1.1"]),
    "iwr1": dict(jobs=["zf_iwr7_s1"], state="Cell_type", cond="inhib", gmt="zf",
                 genes=["nppc", "spock3", "pdgfrb", "col12a1a", "col11a1a", "cdh5", "vwf", "mpeg1.1", "tcf21", "mki67"]),
    "kang": dict(jobs=["kang_1488"] + [f"kang_{d}" for d in ("101", "1015", "1016", "1039", "107", "1244", "1256")], embed=["kang_1488"],
                 state="cell_type", cond="condition", gmt="hs",
                 genes=["ISG15", "IFI6", "IFIT1", "IFIT3", "MX1", "LY6E", "CXCL10", "CCL8", "CCL2", "CD14", "FCGR3A", "CD3E", "MS4A1", "NKG7"]),
    "larry": dict(jobs=["larry_LK_d2_to_d4", "larry_LK_d2_to_d6"], state="cell_type", cond="time", gmt="mm",
                  genes=["Elane", "Mpo", "Ctsg", "Gfi1", "Cebpe", "Irf8", "Ccr2", "Csf1r", "Mef2c", "Cd34", "Kit", "Ly6g", "Gata2"]),
    "franca_escalation": dict(jobs=["fk_C_T1", "fk_T1_T2.5", "fk_T2.5_T5", "fk_T5_T10", "fk_T10_T20", "fk_T20_T40", "fk_T40_T80", "fk_T80_T160",
                                    "fk_T160_T320", "fk_C_T10", "fk_C_T320"], state="author_state_g1", cond="stage", gmt="hs",
                              genes=["MKI67", "TOP2A", "VIM", "FN1", "TGFBI", "CD44", "CD24", "IFI27", "ISG15", "CDKN1A", "GDF15", "SOX2", "ALDH1A1", "KRT8"]),
    "franca_acute": dict(jobs=["ku_C_T10.P_R1", "ku_C_T320.P_R1", "ku_C_T10.A_R1", "ku_C_T320.A_R1", "ku_C_T10.P_R2", "ku_C_T320.P_R2",
                               "ku_C_T10.A_R2", "ku_C_T320.A_R2"], embed=["ku_C_T10.P_R1", "ku_C_T320.P_R1", "ku_C_T10.A_R1", "ku_C_T320.A_R1"],
                         state="phase", cond="condition", gmt="hs",
                         genes=["MKI67", "TOP2A", "VIM", "FN1", "TGFBI", "COL1A1", "IFI27", "ISG15", "IFITM1", "CDKN1A", "GDF15", "CD44", "CD24"]),
    "watermelon": dict(jobs=["wm_d0_d3_rep1", "wm_d3_d7_rep1", "wm_d7_d14_rep1", "wm_d0_d3_rep2", "wm_d3_d7_rep2", "wm_d7_d14_rep2"],
                       state="phase", cond="sample_name", gmt="hs",
                       genes=["MKI67", "TOP2A", "CCNB1", "PCNA", "NQO1", "TXNRD1", "GPX2", "AKR1C1", "CDKN1A", "VIM", "SQSTM1", "EGFR"]),
}


def gmt_sets(kind):
    if kind == "zf":
        return ZF_PROG
    hall = bc.read_gmt(bc.GMT_HS if kind == "hs" else bc.GMT_MM)
    return {k: hall[f"HALLMARK_{k}"] for k in HALL_HS if f"HALLMARK_{k}" in hall}


def load(job):
    """(S, T, {'ConfidenceOT-UOT': (P, sg, tg)}) from the saved fits, rejected rows / columns zeroed."""
    import anndata as ad
    if (bc.FM_ROOT / job / "fit.json").exists():
        S, T, fits, info, _ = bc.four_methods(job)
        return S, T, {m: (fits[m]["P"], fits[m]["sg"], fits[m]["tg"]) for m in ("ConfidenceOT-UOT",)}, info
    d = PILOT_ROOT / "four_methods" / job
    info = json.loads((d / "fit.json").read_text())
    A = ad.read_h5ad(PILOT_ROOT / "h5ad" / info["file"])
    cells = pd.read_csv(d / "cells.tsv.gz", sep="\t", dtype={"cell": str})
    S = A[cells[cells.side == "source"].cell.to_numpy()].copy(); T = A[cells[cells.side == "target"].cell.to_numpy()].copy()
    z = np.load(d / "couplings.npz"); out = {}
    for m in ("ConfidenceOT-UOT",):
        P = z[f"{m}__coupling"].astype(np.float64)
        sg = z[f"{m}__source_gate"] if f"{m}__source_gate" in z else np.ones(P.shape[0], bool)
        tg = z[f"{m}__target_gate"] if f"{m}__target_gate" in z else np.ones(P.shape[1], bool)
        P[~sg] = 0; P[:, ~tg] = 0; out[m] = (P, sg, tg)
    return S, T, out, info


def canon(names):
    """Cell key shared across units: application inputs are named <unit>_<side>_<dataset index>; the dataset index identifies
    the same cell in every unit (e.g. 3 dpi cells are the target of Ctrl -> 3 dpi and the source of 3 -> 7 dpi)."""
    s = pd.Index(names).astype(str)
    m = s.str.extract(r"_(?:source|target)_(\d+)$")[0]
    return pd.Index(np.where(m.notna(), "c" + m.fillna(""), s))


def qc(A, L, tot):
    vn = pd.Index(A.var_names).str.lower()
    X = A.X.tocsr()
    mt = np.flatnonzero(vn.str.startswith("mt-")); rb = np.flatnonzero(vn.str.match(r"^rp[sl]\d"))
    f = lambda idx: np.asarray(X[:, idx].sum(1)).ravel() / np.maximum(tot, 1) if len(idx) else np.full(A.n_obs, np.nan)
    return {"total_counts": tot, "detected_genes": np.asarray((X > 0).sum(1)).ravel(), "mito_fraction": f(mt), "ribo_fraction": f(rb)}


def embed(adatas):
    import anndata as ad
    import scanpy as sc
    # counts only: some inputs carry the authors' graphs (obsp / obsm / uns), which cannot be concatenated
    adatas = [ad.AnnData(A.X, obs=pd.DataFrame(index=canon(A.obs_names)), var=pd.DataFrame(index=A.var_names.astype(str))) for A in adatas]
    U = ad.concat(adatas, join="inner")
    U = U[~U.obs_names.duplicated()].copy()
    U.layers["counts"] = U.X.copy()
    sc.pp.normalize_total(U, target_sum=1e4); sc.pp.log1p(U)
    sc.pp.highly_variable_genes(U, flavor="seurat", n_top_genes=2000)
    sc.pp.pca(U, n_comps=50, mask_var="highly_variable", random_state=0)
    import umap
    Y = umap.UMAP(n_neighbors=15, min_dist=0.3, random_state=0).fit_transform(U.obsm["X_pca"])
    return pd.DataFrame(Y, index=U.obs_names, columns=["umap1", "umap2"])


def main(app):
    import anndata as ad
    s01 = __import__("importlib").import_module("01_sciplex2")
    cfg = APPS[app]; out = bc.OUT / "framework" / app; out.mkdir(parents=True, exist_ok=True)
    sets = gmt_sets(cfg["gmt"])
    loaded = {j: load(j) for j in cfg["jobs"]}
    emb_jobs = cfg.get("embed", cfg["jobs"])
    U = embed([A for j in emb_jobs for A in loaded[j][:2]])
    U.to_csv(out / "embedding.tsv.gz", sep="\t")
    cells, trans, rej, links, delta, degs, summ = [], [], [], [], [], [], []
    for job, (S, T, fits, info) in loaded.items():
        side_tabs = {}
        for side, A in (("source", S), ("target", T)):
            L, tot = bc.lognorm(A)
            if cfg["state"] == "phase":
                st = s01.phase(A)[0]
            else:
                st = A.obs[cfg["state"]].astype(str).to_numpy()
            key = canon(A.obs_names)
            t = pd.DataFrame({"job": job, "side": side, "cell": key, "obs_name": A.obs_names.astype(str), "state": st,
                              "condition": A.obs[cfg["cond"]].astype(str).to_numpy() if cfg["cond"] in A.obs else side}, index=key)
            for extra in ("well", "donor", "orig.ident", "sample_type", "lineage_barcode", "clone", "author_state_g1", "replicate", "time"):
                if extra in A.obs:
                    t[extra] = A.obs[extra].astype(str).to_numpy()
            t = t.join(U, how="left")
            for k, v in qc(A, L, tot).items():
                t[k] = v
            for k, g in sets.items():
                t[f"score_{k}"] = bc.score(L, A.var_names, g)
            vn = pd.Index(A.var_names)
            for g in cfg["genes"]:
                j = vn.get_indexer([g])[0]
                t[f"gene_{g}"] = L[:, j].toarray().ravel() if j >= 0 else np.nan
            for m, (P, sg, tg) in fits.items():
                mm = P.sum(1) if side == "source" else P.sum(0)
                t[f"mass_{m}"] = mm * (len(mm) / P.sum()) if P.sum() > 0 else 0.0   # relative to uniform
            P, sg, tg = fits["ConfidenceOT-UOT"]
            t["cot_retained"] = sg if side == "source" else tg
            side_tabs[side] = (t, L, A)
            cells.append(t)
            r_all = (~t.cot_retained).mean()
            for k, g in t.groupby("state"):
                rr = (~g.cot_retained).mean()
                rej.append({"job": job, "side": side, "state": k, "cells": len(g), "retained": int(g.cot_retained.sum()),
                            "rejected": int((~g.cot_retained).sum()), "rejected_fraction": rr,
                            "share_of_all_rejected": (~g.cot_retained).sum() / max((~t.cot_retained).sum(), 1),
                            "overall_rejected_fraction": r_all, "E_k": rr / r_all if r_all > 0 else np.nan})
        ts, tt = side_tabs["source"][0], side_tabs["target"][0]
        sl, tl = ts.state.to_numpy(), tt.state.to_numpy()
        for m, (P, sg, tg) in fits.items():
            tot_mass = P.sum()
            colshare = {b: P[:, tl == b].sum() / tot_mass for b in np.unique(tl)} if tot_mass > 0 else {}
            for a in np.unique(sl):
                ra = P[sl == a]; o = ra.sum()
                for b in np.unique(tl):
                    v = ra[:, tl == b].sum()
                    trans.append({"job": job, "method": m, "source_state": a, "target_state": b, "T_ab": v / o if o > 0 else np.nan,
                                  "mass_ab": v, "source_state_outgoing_mass": o, "transported_mass": tot_mass,
                                  "source_state_cells": int((sl == a).sum()), "source_state_retained": int(sg[sl == a].sum()),
                                  "target_state_cells": int((tl == b).sum()), "target_state_retained": int(tg[tl == b].sum()),
                                  "target_state_share_of_received_mass": colshare.get(b, np.nan),
                                  "target_state_cell_share": float((tl == b).mean()),
                                  "enrichment": (v / o) / colshare[b] if (o > 0 and colshare.get(b, 0) > 0) else np.nan})
            flat = np.argsort(P, axis=None)[::-1][:150]
            ii, jj = np.unravel_index(flat, P.shape)
            for rnk, (i, j) in enumerate(zip(ii, jj)):
                links.append({"job": job, "method": m, "rank": rnk, "source_cell": ts.cell.iloc[i], "target_cell": tt.cell.iloc[j], "weight": P[i, j],
                              "share_of_transported_mass": P[i, j] / tot_mass, "source_state": sl[i], "target_state": tl[j]})
            row = P.sum(1); ok = row > 0
            for k in sets:
                sS, sT = ts[f"score_{k}"].to_numpy(), tt[f"score_{k}"].to_numpy()
                shat = np.full(len(row), np.nan)
                if ok.any():
                    shat[ok] = (P[ok] @ np.nan_to_num(sT)) / row[ok]
                d = shat - sS
                delta.append(pd.DataFrame({"job": job, "method": m, "programme": k, "cell": ts.cell.to_numpy(), "state": sl, "eligible": ok,
                                           "source_score": sS, "weighted_target_score": shat, "delta": d}))
            summ.append({"job": job, "method": m, "transported_mass": tot_mass, "source_cells": P.shape[0], "target_cells": P.shape[1],
                         "source_retained": int(sg.sum()), "target_retained": int(tg.sum()), "eligible_sources": int(ok.sum())})
        # DEG: CoT-UOT rejected vs retained, per side and within main states
        for side in ("source", "target"):
            t, L, A = side_tabs[side]
            rejm = ~t.cot_retained.to_numpy()
            groups = [("all", np.ones(len(t), bool))] + [(k, t.state.to_numpy() == k) for k in t.state.value_counts().index[:4]]
            for gname, gm in groups:
                need = 20 if gname == "all" else 15
                if (gm & rejm).sum() < need or (gm & ~rejm).sum() < need:
                    continue
                de = deg(L[gm], A.var_names, rejm[gm])
                de.assign(job=job, side=side, within=gname, contrast="rejected_vs_retained", n_rejected=int((gm & rejm).sum()),
                          n_retained=int((gm & ~rejm).sum())).to_csv(out / f"deg_{job}_{side}_{safe(gname)}.tsv.gz", sep="\t", index=False)
                degs.append({"job": job, "side": side, "within": gname, "n_rejected": int((gm & rejm).sum()), "n_retained": int((gm & ~rejm).sum())})
        print("done", app, job, flush=True)
    pd.concat(cells).to_csv(out / "cells.tsv.gz", sep="\t", index=False)
    pd.DataFrame(trans).to_csv(out / "transitions.tsv", sep="\t", index=False)
    pd.DataFrame(rej).to_csv(out / "rejection_by_state.tsv", sep="\t", index=False)
    pd.DataFrame(links).to_csv(out / "links.tsv.gz", sep="\t", index=False)
    pd.concat(delta).to_csv(out / "ot_weighted_delta.tsv.gz", sep="\t", index=False)
    pd.DataFrame(degs).to_csv(out / "deg_index.tsv", sep="\t", index=False)
    pd.DataFrame(summ).to_csv(out / "coverage.tsv", sep="\t", index=False)
    (out / "manifest.json").write_text(json.dumps({"app": app, **{k: v for k, v in cfg.items()}, "embedding_cells": int(len(U)),
                                                     "embedding": "log1p CP10k, 2,000 HVG (scanpy seurat flavour), PCA 50 (seed 0), umap-learn 15 neighbours, min_dist 0.3, seed 0 (display only)",
                                                     "methods": ["ConfidenceOT-UOT"], "ot_preprocessing": "ranknm256-midrank|none|scale|cos|pca50"},
                                                    indent=1, default=str))
    print("wrote", out, flush=True)


def safe(s):
    return "".join(c if c.isalnum() else "_" for c in str(s))[:40]


def deg(Xlog, var_names, grp):
    import anndata as ad
    import scanpy as sc
    keep = np.flatnonzero(np.asarray((Xlog > 0).sum(0)).ravel() >= 10)
    A = ad.AnnData(Xlog[:, keep].tocsr(), obs=pd.DataFrame({"g": np.where(grp, "rejected", "retained")}, index=[str(i) for i in range(len(grp))]),
                   var=pd.DataFrame(index=ad.utils.make_index_unique(pd.Index(np.asarray(var_names)[keep]).astype(str))))
    A.uns["log1p"] = {"base": None}
    sc.tl.rank_genes_groups(A, "g", groups=["rejected"], reference="retained", method="wilcoxon", n_genes=A.n_vars, tie_correct=True, pts=True)
    r = A.uns["rank_genes_groups"]
    t = pd.DataFrame({"gene": [x[0] for x in r["names"]], "statistic": [x[0] for x in r["scores"]], "log2fc": [x[0] for x in r["logfoldchanges"]],
                      "pval": [x[0] for x in r["pvals"]], "padj": [x[0] for x in r["pvals_adj"]]})
    pts = r["pts"]; pr = r.get("pts_rest")
    t["detected_rejected"] = pts["rejected"].reindex(t.gene).to_numpy()
    if pr is not None:
        t["detected_retained"] = pr["rejected"].reindex(t.gene).to_numpy()
    return t


if __name__ == "__main__":
    for a in sys.argv[1:]:
        main(a)

"""sciPlex2 (Srivatsan et al. 2020, A549, 24 h): which vehicle states lose their counterpart under each drug, which
treated states have no vehicle counterpart, and would standard OT force unsupported correspondences instead?

Biological expectation (paper + mechanism, fixed before reading these results):
  Nutlin-3a (MDM2 inhibitor) stabilises p53 -> p21 (CDKN1A) -> G1 arrest; the proliferating fraction falls with dose.
  BMS-345541 (IKK inhibitor), SAHA (HDAC inhibitor) and Dex (GR agonist; GR targets FKBP5 / TSC22D3, little toxicity).
Analyses (best preprocessing, ConfidenceOT-UOT M4-E gates and coupling from the TACC runs; nothing refitted):
  states   cycling phase per cell (Tirosh 2016 S / G2M lists, scanpy score_genes_cell_cycle, seed 0) and programme
           scores (mean log1p CP10k): p53 (CDKN1A, MDM2, GDF15, ...: HALLMARK_P53_PATHWAY), GR (FKBP5, TSC22D3, PER1, ZBTB16).
  depletion measured cycling share of vehicle vs treated cells per dose (data, no OT).
  gate     source rejected share of cycling vs non-cycling vehicle cells; target rejected vs retained treated cells by
           p53 / GR score (AUROC).
  DE/GSEA  rejected vs retained (source side per drug pooling doses with >= 20 rejected cells; target side per unit),
           Wilcoxon z on log1p CP10k of (a) original counts and (b) counts thinned to a common depth (the 25th percentile
           of the contrast's cells; cells below keep their counts), hallmark prerank (human, 1,000 permutations).
  solvers  on Nutlin 5 / 10 / 50 uM and BMS 50 uM: exact BOT, entropic BOT, gate-free UOT and ConfidenceOT-BOT on the
           OT's own rebuilt coordinates (otdb_common, fixed settings); readout = share of the mass leaving cycling
           vehicle cells that lands on non-cycling treated cells, and share of cycling vehicle cells left unmatched.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

S_GENES = ["MCM5", "PCNA", "TYMS", "FEN1", "MCM2", "MCM4", "RRM1", "UNG", "GINS2", "MCM6", "CDCA7", "DTL", "PRIM1", "UHRF1",
           "MLF1IP", "CENPU", "HELLS", "RFC2", "RPA2", "NASP", "RAD51AP1", "GMNN", "WDR76", "SLBP", "CCNE2", "UBR7", "POLD3",
           "MSH2", "ATAD2", "RAD51", "RRM2", "CDC45", "CDC6", "EXO1", "TIPIN", "DSCC1", "BLM", "CASP8AP2", "USP1", "CLSPN",
           "POLA1", "CHAF1B", "BRIP1", "E2F8"]
G2M_GENES = ["HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "TOP2A", "NDC80", "CKS2", "NUF2", "CKS1B", "MKI67", "TMPO",
             "CENPF", "TACC3", "FAM64A", "PIMREG", "SMC4", "CCNB2", "CKAP2L", "CKAP2", "AURKB", "BUB1", "KIF11", "ANP32E",
             "TUBB4B", "GTSE1", "KIF20B", "HJURP", "CDCA3", "HN1", "JPT1", "CDC20", "TTK", "CDC25C", "KIF2C", "RANGAP1",
             "NCAPD2", "DLGAP5", "CDCA2", "CDCA8", "ECT2", "KIF23", "HMMR", "AURKA", "PSRC1", "ANLN", "LBR", "CKAP5", "CENPE",
             "CTCF", "NEK2", "G2E3", "GAS2L3", "CBX5", "CENPA"]
GR = ["FKBP5", "TSC22D3", "PER1", "ZBTB16", "KLF9", "DUSP1"]
DRUGS = ("Nutlin", "BMS", "SAHA", "Dex")
DOSES = ("0.1", "0.5", "1", "5", "10", "50", "100")
SOLVER_UNITS = ["sciPlex2_Nutlin_0_to_5uM", "sciPlex2_Nutlin_0_to_10uM", "sciPlex2_Nutlin_0_to_50uM", "sciPlex2_BMS_0_to_50uM"]


def phase(A):
    import scanpy as sc
    B = A.copy(); sc.pp.normalize_total(B, target_sum=1e4); sc.pp.log1p(B)
    sc.tl.score_genes_cell_cycle(B, s_genes=[g for g in S_GENES if g in B.var_names], g2m_genes=[g for g in G2M_GENES if g in B.var_names],
                                 random_state=0)
    return B.obs["phase"].astype(str).to_numpy(), B.obs["S_score"].to_numpy(), B.obs["G2M_score"].to_numpy()


def main():
    from sklearn.metrics import roc_auc_score
    out = bc.OUT / "sciplex2"; out.mkdir(parents=True, exist_ok=True)
    hall = bc.read_gmt(bc.GMT_HS); p53 = hall["HALLMARK_P53_PATHWAY"]
    rows, gsea_rows, solv = [], [], []
    src_pool = {d: [] for d in DRUGS}
    for drug in DRUGS:
        for dose in DOSES:
            u = f"sciPlex2_{drug}_0_to_{dose}uM"
            if not bc.row_dir("sciplex2", u).exists():
                continue
            S, T, idx = bc.load_unit("sciplex2", u); g = bc.gates("sciplex2", u)
            rs = g["source"].reindex(S.obs_names).to_numpy(bool); rt = g["target"].reindex(T.obs_names).to_numpy(bool)
            ps, _, _ = phase(S); pt, _, _ = phase(T)
            cs, ct = ps != "G1", pt != "G1"
            Ls, tot_s = bc.lognorm(S); Lt, tot_t = bc.lognorm(T)
            p53_t, gr_t = bc.score(Lt, T.var_names, p53), bc.score(Lt, T.var_names, GR)
            rec = {"drug": drug, "dose": float(dose), "unit": u, "vehicle_cells": S.n_obs, "treated_cells": T.n_obs,
                   "vehicle_cycling_share": cs.mean(), "treated_cycling_share": ct.mean(),
                   "source_rejected": rs.mean(), "target_rejected": rt.mean(),
                   "source_rejected_cycling": rs[cs].mean() if cs.any() else np.nan,
                   "source_rejected_noncycling": rs[~cs].mean() if (~cs).any() else np.nan,
                   "target_p53_auroc_rejected_higher": roc_auc_score(rt, p53_t) if 0 < rt.sum() < len(rt) else np.nan,
                   "target_gr_auroc_rejected_higher": roc_auc_score(rt, gr_t) if 0 < rt.sum() < len(rt) else np.nan,
                   "target_p53_score_rejected": float(np.mean(p53_t[rt])) if rt.any() else np.nan,
                   "target_p53_score_retained": float(np.mean(p53_t[~rt])) if (~rt).any() else np.nan,
                   "source_depth_auroc_rejected_deeper": roc_auc_score(rs, tot_s) if 0 < rs.sum() < len(rs) else np.nan,
                   "target_depth_auroc_rejected_deeper": roc_auc_score(rt, tot_t) if 0 < rt.sum() < len(rt) else np.nan}
            # retained coupling: mass from cycling vehicle cells to non-cycling treated cells (ConfidenceOT-UOT)
            P = bc.coupling("sciplex2", u, S, T); Q = P.copy(); Q[rs, :] = 0; Q[:, rt] = 0
            rec["cotuot_cyc_to_noncyc_share"] = float(Q[np.ix_(cs, ~ct)].sum() / max(Q[cs].sum(), 1e-300)) if cs.any() else np.nan
            rows.append(rec); print(rec, flush=True)
            src_pool[drug].append((S, rs, cs))
            # target-side DE / GSEA per unit
            if rt.sum() >= 20 and (~rt).sum() >= 20:
                for expr in ("original", "thinned"):
                    if expr == "original":
                        X = Lt
                    else:
                        depth = int(np.percentile(tot_t, 25)); Th, _ = bc.thin_to(T, depth, 20261201)
                        import anndata as ad
                        X, _ = bc.lognorm(ad.AnnData(Th, var=T.var))
                    de = bc.wilcoxon_rank(X, np.asarray(T.var_names), rt)
                    gs = bc.prerank(de.z, bc.GMT_HS)
                    gs = gs.assign(drug=drug, dose=float(dose), side="target", expression=expr, contrast="rejected_vs_retained",
                                   n_rejected=int(rt.sum()), n_retained=int((~rt).sum()))
                    gsea_rows.append(gs); de.assign(drug=drug, dose=dose, expression=expr).to_csv(out / f"de_target_{drug}_{dose}_{expr}.tsv.gz", sep="\t")
            # alternative solvers on focused units
            if u in SOLVER_UNITS:
                import otdb_common as oc
                C, Xc, Yc, scale, rng = bc.coordinates(S, T, idx)
                res = oc.solve_all(C, Xc, Yc, scale, rng, idx, solvers=("emd", "sinkhorn", "uot", "confidenceot_bot"))
                for name, r in list(res.items()) + [("confidenceot_uot_production", {"coupling": P, "source_gate": ~rs, "target_gate": ~rt})]:
                    if "error" in r:
                        solv.append({"unit": u, "solver": name, "error": r["error"]}); continue
                    M = r["coupling"].copy()
                    sg = r["source_gate"] if r.get("source_gate") is not None else np.ones(S.n_obs, bool)
                    tg = r["target_gate"] if r.get("target_gate") is not None else np.ones(T.n_obs, bool)
                    M[~sg, :] = 0; M[:, ~tg] = 0
                    row_mass = M.sum(1); expected = 1.0 / S.n_obs
                    solv.append({"unit": u, "solver": name, "total_mass": float(M.sum()),
                                 "cyc_to_noncyc_share": float(M[np.ix_(cs, ~ct)].sum() / max(M[cs].sum(), 1e-300)),
                                 "noncyc_to_noncyc_share": float(M[np.ix_(~cs, ~ct)].sum() / max(M[~cs].sum(), 1e-300)),
                                 "cycling_vehicle_unmatched": float((row_mass[cs] < 0.1 * expected).mean()),
                                 "noncycling_vehicle_unmatched": float((row_mass[~cs] < 0.1 * expected).mean()),
                                 "treated_cycling_share": float(ct.mean()), "vehicle_cycling_share": float(cs.mean())})
                print("solvers", u, flush=True)
    # source-side DE / GSEA per drug, doses pooled (vehicle cells are the same cells across doses: one contrast per unit,
    # summarised over doses with >= 20 rejected cells)
    for drug, items in src_pool.items():
        for (S, rs, cs), dose in zip(items, DOSES):
            if rs.sum() < 20 or (~rs).sum() < 20:
                continue
            Ls, tot = bc.lognorm(S)
            for expr in ("original", "thinned"):
                if expr == "original":
                    X = Ls
                else:
                    import anndata as ad
                    Th, _ = bc.thin_to(S, int(np.percentile(tot, 25)), 20261201); X, _ = bc.lognorm(ad.AnnData(Th, var=S.var))
                de = bc.wilcoxon_rank(X, np.asarray(S.var_names), rs)
                gs = bc.prerank(de.z, bc.GMT_HS).assign(drug=drug, dose=float(dose), side="source", expression=expr,
                                                        contrast="rejected_vs_retained", n_rejected=int(rs.sum()), n_retained=int((~rs).sum()))
                gsea_rows.append(gs)
    pd.DataFrame(rows).to_csv(out / "units.tsv", sep="\t", index=False)
    pd.concat(gsea_rows).to_csv(out / "gsea_hallmark.tsv", sep="\t", index=False)
    pd.DataFrame(solv).to_csv(out / "solvers.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

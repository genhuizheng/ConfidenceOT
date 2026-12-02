"""Application A, sciPlex2 Nutlin-3a (Srivatsan et al. 2020; A549, 24 h, vehicle vs 7 doses, hashed wells): figure data.

Question: can ConfidenceOT separate proliferating and p53-arrested states during Nutlin treatment without forcing
correspondences between them? Every statistic is recomputed here from the counts and the four-method fits of
10_four_methods.py (identical cells, production preprocessing). Dex (GR agonist) is the biological control drug.

  design       cells and hashed wells per condition (data).
  cycling      phase per cell (Tirosh S / G2M lists, scanpy score_genes_cell_cycle, seed 0; cycling = S or G2M), per well.
  markers      p53 targets / cycling genes: mean log1p CP10k and detected fraction in vehicle / treated x retained /
               rejected (ConfidenceOT-UOT refit gate).
  DE / GSEA    rejected vs retained (ConfidenceOT-UOT refit gate), per side and dose, Wilcoxon z on log1p CP10k of the
               original counts and of counts thinned to the contrast's 25th depth percentile; hallmark prerank (all 50).
  transport    per method and dose: retained coverage (cells and mass) and the phase-to-phase mass table, every share with
               its denominator stated (mass leaving a vehicle group = 1); p53-high treated cells (top quartile of the
               HALLMARK_P53 score within the unit): share of their incoming mass from cycling vehicle cells.
  depth        rejected vs retained depth AUROC; rejected share per well.
Outputs: results/app_bio_20261201/analysis/figA_sciplex2/*.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402
from importlib import import_module

s01 = import_module("01_sciplex2")
MARKERS = ["CDKN1A", "MDM2", "TP53I3", "FDXR", "BBC3", "SESN1", "GDF15", "BTG2", "MKI67", "TOP2A", "CCNB1", "CDK1", "PCNA", "MCM2",
           "E2F1", "HIST1H4C", "FKBP5", "TSC22D3"]
JOBS = [("Nutlin", d) for d in ("0.1", "0.5", "1", "5", "10", "50", "100")] + [("Dex", d) for d in ("1", "10", "100")]


def main():
    from sklearn.metrics import roc_auc_score
    out = bc.OUT / "figA_sciplex2"; out.mkdir(parents=True, exist_ok=True)
    hall = bc.read_gmt(bc.GMT_HS)
    design, wells, mark, gsea, trans, depth = [], [], [], [], [], []
    for drug, dose in JOBS:
        job = f"sciplex2_{drug}_{dose}"
        S, T, fits, info, prod = bc.four_methods(job)
        ps, _, _ = s01.phase(S); pt, _, _ = s01.phase(T)
        cs, ct = ps != "G1", pt != "G1"
        Ls, tot_s = bc.lognorm(S); Lt, tot_t = bc.lognorm(T)
        p53t = bc.score(Lt, T.var_names, hall["HALLMARK_P53_PATHWAY"]); p53s = bc.score(Ls, S.var_names, hall["HALLMARK_P53_PATHWAY"])
        cot = fits["ConfidenceOT-UOT"]; rs, rt = ~cot["sg"], ~cot["tg"]
        design.append({"drug": drug, "dose": float(dose), "vehicle_cells": S.n_obs, "treated_cells": T.n_obs,
                       "vehicle_wells": S.obs.well.nunique(), "treated_wells": T.obs.well.nunique(),
                       "vehicle_cycling": cs.mean(), "treated_cycling": ct.mean(),
                       "cot_uot_source_rejected": rs.mean(), "cot_uot_target_rejected": rt.mean(),
                       "cot_bot_source_rejected": (~fits["ConfidenceOT-BOT"]["sg"]).mean(),
                       "cot_bot_target_rejected": (~fits["ConfidenceOT-BOT"]["tg"]).mean(),
                       "cot_uot_vs_production_source_agreement": info["methods"]["ConfidenceOT-UOT"].get("source_agreement_with_production"),
                       "cot_uot_vs_production_target_agreement": info["methods"]["ConfidenceOT-UOT"].get("target_agreement_with_production"),
                       "source_rejected_cycling": rs[cs].mean(), "source_rejected_noncycling": rs[~cs].mean()})
        for side, A, cyc, rej in (("vehicle", S, cs, rs), ("treated", T, ct, rt)):
            for w, k in A.obs.groupby("well", observed=True).indices.items():
                wells.append({"drug": drug, "dose": float(dose), "side": side, "well": w, "cells": len(k),
                              "cycling_share": cyc[k].mean(), "rejected_share": rej[k].mean()})
        # markers
        for side, A, L, rej in (("vehicle", S, Ls, rs), ("treated", T, Lt, rt)):
            vn = pd.Index(A.var_names)
            for grp, m in (("retained", ~rej), ("rejected", rej)):
                if m.sum() < 5:
                    continue
                for gname in MARKERS:
                    j = vn.get_indexer([gname])[0]
                    if j < 0:
                        continue
                    x = L[m][:, j].toarray().ravel()
                    mark.append({"drug": drug, "dose": float(dose), "side": side, "group": grp, "gene": gname, "cells": int(m.sum()),
                                 "mean_log1p": float(x.mean()), "detected": float((x > 0).mean())})
        # DE / GSEA (doses with >= 20 rejected cells on that side)
        for side, A, rej in (("source", S, rs), ("target", T, rt)):
            if rej.sum() < 20 or (~rej).sum() < 20:
                continue
            L, tot = bc.lognorm(A)
            Th, _ = bc.thin_to(A, int(np.percentile(tot, 25)), 20261201)
            import anndata as ad
            Lthin, _ = bc.lognorm(ad.AnnData(Th, var=A.var))
            for tag, X in (("original", L), ("thinned", Lthin)):
                de = bc.wilcoxon_rank(X, A.var_names, rej)
                de.to_csv(out / f"de_{drug}_{dose}_{side}_{tag}.tsv.gz", sep="\t")
                g = bc.prerank(de["z"], bc.GMT_HS)
                if g is not None:
                    gsea.append(g.assign(drug=drug, dose=float(dose), side=side, expression=tag, n_rejected=int(rej.sum()), n_retained=int((~rej).sum())))
        # transport
        q = p53t >= np.quantile(p53t, 0.75)
        for mname, f in fits.items():
            P = f["P"]; tot_mass = P.sum()
            rec = {"drug": drug, "dose": float(dose), "method": mname, "total_mass": tot_mass,
                   "source_retained_cells": f["sg"].mean(), "target_retained_cells": f["tg"].mean(),
                   "cycling_vehicle_retained": f["sg"][cs].mean(), "noncycling_vehicle_retained": f["sg"][~cs].mean(),
                   "treated_p53high_retained": f["tg"][q].mean()}
            for a_name, am in (("cyc", cs), ("noncyc", ~cs)):
                out_m = P[am].sum()
                for b_name, bm in (("cyc", ct), ("noncyc", ~ct)):
                    rec[f"{a_name}_to_{b_name}"] = P[np.ix_(am, bm)].sum() / out_m if out_m > 0 else np.nan
                rec[f"mass_leaving_{a_name}_vehicle"] = out_m
            inc = P[:, q].sum(0).sum()
            rec["p53high_incoming_from_cycling"] = P[np.ix_(cs, q)].sum() / inc if inc > 0 else np.nan
            rec["p53high_incoming_mass"] = inc
            # p53 shift of matched pairs (mass-weighted), cycling vehicle cells
            w = P[cs]; rows = w.sum(1) > 0
            rec["cycling_vehicle_p53_shift"] = float((((w[rows] / w[rows].sum(1, keepdims=True)) @ p53t) - p53s[cs][rows]).mean()) if rows.any() else np.nan
            trans.append(rec)
        for side, rej, tot, cyc in (("source", rs, tot_s, cs), ("target", rt, tot_t, ct)):
            if 0 < rej.sum() < len(rej):
                depth.append({"drug": drug, "dose": float(dose), "side": side, "rejected": int(rej.sum()), "cells": len(rej),
                              "depth_auroc_rejected_deeper": roc_auc_score(rej, tot),
                              "cycling_depth_auroc": roc_auc_score(cyc, tot) if 0 < cyc.sum() < len(cyc) else np.nan})
        print("done", job, flush=True)
    for name, t in (("design", design), ("wells", wells), ("markers", mark), ("transport", trans), ("depth", depth)):
        pd.DataFrame(t).to_csv(out / f"{name}.tsv", sep="\t", index=False)
    if gsea:
        pd.concat(gsea).to_csv(out / "gsea_hallmark.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

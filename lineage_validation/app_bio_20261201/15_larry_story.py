"""Application D, LARRY in vitro (Weinreb et al. 2020): how much of a day-2 progenitor's later neutrophil vs monocyte fate is
written in its transcriptome, and how does an OT correspondence relate to clonal ancestry?

Truth is independent of RNA: a day-2 cell's barcode clone and the Neu / Mono composition of its sisters at the target
day (clone eligible when it has >= 2 Neu + Mono sister cells among ALL target cells of the unit; Neu-majority > 0.5,
Mono-majority < 0.5, ties dropped). Lineage labels are never used in fitting (10_ fits on RNA coordinates only).

Fits: 10_four_methods.py on 4,000 day-2 cells (every barcoded day-2 cell kept, up to 4,000) and a random 4,000 of the
target cells; the target subsample is what the couplings can reach.
  design       cells, barcoded cells, clones, eligible day-2 cells per unit (all cells, not the subsample).
  programme    truth programme: Wilcoxon (log1p CP10k) of eligible day-2 cells, Neu- vs Mono-majority clones; mouse hallmark
               prerank on z; canonical early markers.
  fate         per method: predicted Neu share of an eligible day-2 cell = its mass to target neutrophils / mass to
               neutrophils + monocytes; coverage = share of eligible cells with any such mass (gated methods leave some
               without); Spearman with the observed clone Neu share and AUROC (Neu- vs Mono-majority) over covered cells;
               clone level: mean predicted share per clone vs observed share (clones with >= 2 covered day-2 cells).
  relatives    per method, covered day-2 cells with >= 1 sister in the target subsample: share of the cell's mass on its own
               sisters divided by the sisters' share of target cells (1 = no better than chance), mean and median.
  gate         Neu-majority share among rejected vs retained eligible cells (gated methods); rejected share by fate.
Outputs: results/app_bio_20261201/analysis/figD_larry/*.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

UNITS = ["LARRY_LK_d2_to_d4", "LARRY_LK_d2_to_d6", "LARRY_LSK_d2_to_d4", "LARRY_LSK_d2_to_d6"]
NEU = ["Elane", "Mpo", "Prtn3", "Ctsg", "Cebpe", "Ms4a3", "Fcnb", "Gfi1", "S100a8", "Ltf"]
MONO = ["Irf8", "Ly86", "Csf1r", "Klf4", "Ctss", "Cx3cr1", "F13a1", "Gata2", "Mef2c", "Ccr2"]


def clone_fate(T):
    cl = T.obs["clone"].astype(int).to_numpy(); ty = T.obs["cell_type"].astype(str).to_numpy()
    nm = pd.DataFrame({"clone": cl, "neu": ty == "Neutrophil", "mono": ty == "Monocyte"})
    nm = nm[(nm.clone >= 0) & (nm.neu | nm.mono)].groupby("clone").agg(neu=("neu", "sum"), mono=("mono", "sum"))
    nm = nm[(nm.neu + nm.mono) >= 2]
    return nm.neu / (nm.neu + nm.mono)


def main():
    from scipy.stats import spearmanr
    from sklearn.metrics import roc_auc_score
    out = bc.OUT / "figD_larry"; out.mkdir(parents=True, exist_ok=True)
    design, prog, marks, gsea, fate, rel, gate = [], [], [], [], [], [], []
    for u in UNITS:
        S, T, idx = bc.load_unit("larry", u)
        share = clone_fate(T)
        cl_s = S.obs["clone"].astype(int).to_numpy(); f_all = pd.Series(cl_s).map(share).to_numpy()
        elig = np.isfinite(f_all) & (f_all != 0.5)
        design.append({"unit": u, "day2_cells": S.n_obs, "target_cells": T.n_obs, "day2_barcoded": int((cl_s >= 0).sum()),
                       "target_barcoded": int((T.obs["clone"].astype(int) >= 0).sum()), "eligible_clones": int(len(share)),
                       "eligible_day2_cells": int(elig.sum()), "neu_majority": int((f_all[elig] > 0.5).sum()),
                       "mono_majority": int((f_all[elig] < 0.5).sum()),
                       "target_types": "; ".join(f"{k} {v}" for k, v in T.obs.cell_type.value_counts().head(8).items())})
        L, _ = bc.lognorm(S)
        truth = bc.wilcoxon_rank(L[elig], np.asarray(S.var_names), f_all[elig] > 0.5)
        truth.assign(unit=u).to_csv(out / f"truth_programme_{u}.tsv.gz", sep="\t")
        for gname, gl in (("neutrophil", NEU), ("monocyte", MONO)):
            for gg in gl:
                if gg in truth.index:
                    marks.append({"unit": u, "programme": gname, "gene": gg, "z": float(truth.at[gg, "z"]), "log2fc": float(truth.at[gg, "log2fc"])})
        g_ = bc.prerank(truth["z"], bc.GMT_MM)
        if g_ is not None:
            gsea.append(g_.assign(unit=u))
        # four methods
        Ss, Ts, fits, info, prod = bc.four_methods(f"larry_{u.split('_', 1)[1]}")
        cs = Ss.obs["clone"].astype(int).to_numpy(); ct = Ts.obs["clone"].astype(int).to_numpy(); ty = Ts.obs["cell_type"].astype(str).to_numpy()
        fs_ = pd.Series(cs).map(share).to_numpy(); el = np.isfinite(fs_) & (fs_ != 0.5)
        neu, mono = ty == "Neutrophil", ty == "Monocyte"
        tcl = pd.Series(ct[ct >= 0]).value_counts()
        for mname, f in fits.items():
            P = f["P"]
            mn, mm = P[:, neu].sum(1), P[:, mono].sum(1)
            cov = el & ((mn + mm) > 0)
            pred = np.where(cov, mn / np.maximum(mn + mm, 1e-300), np.nan)
            rec = {"unit": u, "method": mname, "eligible_day2_cells_in_fit": int(el.sum()), "covered": int(cov.sum()),
                   "coverage": float(cov.sum() / max(el.sum(), 1)), "transported_mass": P.sum()}
            if cov.sum() >= 10:
                y = fs_[cov]; p = pred[cov]
                rec["spearman_cell"] = float(spearmanr(p, y).correlation)
                rec["auroc_neu_vs_mono"] = float(roc_auc_score(y > 0.5, p)) if 0 < (y > 0.5).sum() < len(y) else np.nan
                cdf = pd.DataFrame({"clone": cs[cov], "pred": p, "obs": y}).groupby("clone").agg(pred=("pred", "mean"), obs=("obs", "first"), n=("pred", "size"))
                cdf = cdf[cdf.n >= 2]
                rec["clones_scored"] = int(len(cdf))
                rec["spearman_clone"] = float(spearmanr(cdf.pred, cdf.obs).correlation) if len(cdf) >= 5 else np.nan
            fate.append(rec)
            # exact relatives
            ratios = []
            for i in np.flatnonzero((cs >= 0) & (P.sum(1) > 0)):
                k = tcl.get(cs[i], 0)
                if k == 0:
                    continue
                sis = ct == cs[i]
                ratios.append((P[i, sis].sum() / P[i].sum()) / (k / len(ct)))
            ratios = np.asarray(ratios)
            rel.append({"unit": u, "method": mname, "cells_with_sisters": len(ratios),
                        "enrichment_mean": float(ratios.mean()) if len(ratios) else np.nan,
                        "enrichment_median": float(np.median(ratios)) if len(ratios) else np.nan,
                        "share_above_chance": float((ratios > 1).mean()) if len(ratios) else np.nan})
            if mname.startswith("ConfidenceOT"):
                rj = ~f["sg"]
                gate.append({"unit": u, "method": mname, "rejected_share_all": float(rj.mean()),
                             "rejected_share_neu_majority": float(rj[el & (fs_ > 0.5)].mean()) if (el & (fs_ > 0.5)).any() else np.nan,
                             "rejected_share_mono_majority": float(rj[el & (fs_ < 0.5)].mean()) if (el & (fs_ < 0.5)).any() else np.nan,
                             "neu_majority_among_rejected": float((fs_[el & rj] > 0.5).mean()) if (el & rj).any() else np.nan,
                             "neu_majority_among_retained": float((fs_[el & ~rj] > 0.5).mean()) if (el & ~rj).any() else np.nan})
        print("done", u, flush=True)
    for name, t in (("design", design), ("markers", marks), ("fate", fate), ("relatives", rel), ("gate", gate)):
        pd.DataFrame(t).to_csv(out / f"{name}.tsv", sep="\t", index=False)
    if gsea:
        pd.concat(gsea).to_csv(out / "gsea_truth_hallmark.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

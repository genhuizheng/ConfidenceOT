"""Application C, Kang et al. 2018 PBMC (control vs IFN-beta 6 h, 8 lupus donors, one OT unit per donor): figure data.

Question: how does IFN-beta change immune-cell states across donors, and which of those changes break the
control-stimulated correspondence? Donor identity is kept everywhere (one unit per donor; pseudobulk ~ donor + group).
Gates and couplings: the four-method fits of 10_four_methods.py on all cells of each donor unit (production
preprocessing); biology panels use the refitted ConfidenceOT-UOT gate, ConfidenceOT-BOT is reported alongside.

  design       cells per donor x condition x type.
  response     per donor x type: mean ISG score (HALLMARK_INTERFERON_ALPHA_RESPONSE, log1p CP10k) in control and
               stimulated cells, and mean of single ISGs (ISG15, IFI6, IFIT1, IFIT3, MX1, OAS1, LY6E, CXCL10, CCL8, CCL2).
  heterogeneity within type and side: AUROC rejected vs retained of the ISG score on (a) original counts, (b) counts thinned
               to the side's 25th depth percentile, (c) within each tertile of the ribosomal-protein (RPS / RPL) count fraction,
               (d) within each depth quartile; AUROC of depth and of the ribosomal fraction (confounders).
  pseudobulk   PyDESeq2 ~ donor + group (rejected vs retained, donors with >= 5 cells in both groups) for CD14+ and
               FCGR3A+ monocytes, CD4 T cells and dendritic cells, both sides; hallmark prerank on the Wald statistic.
  transport    per donor and method: transported mass; same-type share of the transported mass; retained share per type;
               for stimulated CD4 T cells in the top ISG quartile of their donor: their retained share and the share of
               their incoming mass from control CD4 T cells (denominator = their incoming mass); mean ISG shift of the
               mass-weighted matches of control CD4 T and CD14+ cells.
Outputs: results/app_bio_20261201/analysis/figC_kang/*.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402
from importlib import import_module

k02 = import_module("02_kang")
DONORS = ["101", "1015", "1016", "1039", "107", "1244", "1256", "1488"]
TYPES = ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells", "CD4 T cells", "CD8 T cells", "B cells", "NK cells"]
ISG = ["ISG15", "IFI6", "IFIT1", "IFIT3", "MX1", "OAS1", "LY6E", "CXCL10", "CCL8", "CCL2"]


def auroc(y, x):
    from sklearn.metrics import roc_auc_score
    ok = np.isfinite(x)
    return roc_auc_score(y[ok], x[ok]) if 0 < y[ok].sum() < ok.sum() else np.nan


def pseudobulk_counts(units, ctype):
    """Donor x group pseudobulk counts exactly as 02_kang.pseudobulk builds them (donors with >= 5 cells in both groups)."""
    cols, meta = [], []
    for d, (A, rej) in units.items():
        m = A.obs.cell_type.astype(str).to_numpy() == ctype
        if (m & rej).sum() < 5 or (m & ~rej).sum() < 5:
            continue
        for grp, gm in (("rejected", rej), ("retained", ~rej)):
            k = m & gm
            cols.append(pd.Series(np.asarray(A.X[k].sum(0)).ravel(), index=A.var_names, name=f"{d}_{grp}"))
            meta.append({"sample": f"{d}_{grp}", "donor": d, "group": grp, "cells": int(k.sum())})
    meta = pd.DataFrame(meta)
    if meta.empty or meta.donor.nunique() < 3:
        return None, meta
    counts = pd.concat(cols, axis=1).T.round().astype(int)
    counts = counts.loc[:, counts.sum(0) >= 10]
    return counts.loc[:, ~counts.columns.duplicated()], meta


def main():
    import anndata as ad
    out = bc.OUT / "figC_kang"; out.mkdir(parents=True, exist_ok=True)
    hall = bc.read_gmt(bc.GMT_HS); ifn = hall["HALLMARK_INTERFERON_ALPHA_RESPONSE"]
    design, resp, het, trans = [], [], [], []
    units = {"source": {}, "target": {}}
    for d in DONORS:
        S, T, fits, info, prod = bc.four_methods(f"kang_{d}")
        cot, cb = fits["ConfidenceOT-UOT"], fits["ConfidenceOT-BOT"]
        cs, ct = S.obs.cell_type.astype(str).to_numpy(), T.obs.cell_type.astype(str).to_numpy()
        sc = {}
        for side, A, rej, rej_b in (("source", S, ~cot["sg"], ~cb["sg"]), ("target", T, ~cot["tg"], ~cb["tg"])):
            units[side][d] = (A, rej)
            L, tot = bc.lognorm(A); X = A.X.tocsr()
            rp = np.asarray(X[:, np.flatnonzero(pd.Index(A.var_names).str.match(r"^RP[SL]\d"))].sum(1)).ravel() / np.maximum(tot, 1)
            Th, _ = bc.thin_to(A, int(np.percentile(tot, 25)), 20261201); Lthin, _ = bc.lognorm(ad.AnnData(Th, var=A.var))
            s_orig, s_thin = bc.score(L, A.var_names, ifn), bc.score(Lthin, A.var_names, ifn)
            sc[side] = s_orig
            typ = A.obs.cell_type.astype(str).to_numpy()
            for t in TYPES:
                m = typ == t
                design.append({"donor": d, "side": side, "cell_type": t, "cells": int(m.sum()), "cot_uot_rejected": int(rej[m].sum()),
                               "cot_bot_rejected": int(rej_b[m].sum())})
                rec = {"donor": d, "side": side, "cell_type": t, "isg_mean": float(np.mean(s_orig[m])) if m.any() else np.nan}
                vn = pd.Index(A.var_names)
                for gname in ISG:
                    j = vn.get_indexer([gname])[0]
                    rec[gname] = float(L[m][:, j].toarray().mean()) if (j >= 0 and m.any()) else np.nan
                resp.append(rec)
                if m.sum() < 10 or rej[m].sum() < 3 or (~rej[m]).sum() < 3:
                    continue
                y = rej[m]
                h = {"donor": d, "side": side, "cell_type": t, "cells": int(m.sum()), "rejected": int(y.sum()),
                     "rejected_share": float(y.mean()), "cot_bot_rejected_share": float(rej_b[m].mean()),
                     "gate_agreement_bot_uot": float((rej[m] == rej_b[m]).mean()),
                     "isg_auroc_orig": auroc(y, s_orig[m]), "isg_auroc_thin": auroc(y, s_thin[m]),
                     "depth_auroc": auroc(y, tot[m]), "ribo_auroc": auroc(y, rp[m]),
                     "rejected_ribo_fraction": float(np.median(rp[m][y])), "retained_ribo_fraction": float(np.median(rp[m][~y]))}
                for lab, strat in (("ribo_tertile", pd.qcut(pd.Series(rp[m]).rank(method="first"), 3, labels=False).to_numpy()),
                                   ("depth_quartile", pd.qcut(pd.Series(tot[m]).rank(method="first"), 4, labels=False).to_numpy())):
                    vals = []
                    for k in np.unique(strat):
                        kk = strat == k
                        a = auroc(y[kk], s_orig[m][kk])
                        h[f"isg_auroc_{lab}{k + 1}"] = a; vals.append(a)
                    h[f"isg_auroc_{lab}_median"] = float(np.nanmedian(vals)) if np.isfinite(vals).any() else np.nan
                het.append(h)
        # transport, all methods
        same = cs[:, None] == ct[None, :]
        cd4_t = ct == "CD4 T cells"; hi = cd4_t & (sc["target"] >= np.quantile(sc["target"][cd4_t], 0.75))
        for mname, f in fits.items():
            P = f["P"]; tm = P.sum()
            rec = {"donor": d, "method": mname, "total_mass": tm, "same_type_share": float((P * same).sum() / tm),
                   "source_retained": f["sg"].mean(), "target_retained": f["tg"].mean(),
                   "cd4_isghigh_retained": f["tg"][hi].mean()}
            inc = P[:, hi].sum()
            rec["cd4_isghigh_incoming_mass_fraction_of_total"] = inc / tm
            rec["cd4_isghigh_from_cd4"] = P[np.ix_(cs == "CD4 T cells", hi)].sum() / inc if inc > 0 else np.nan
            for t in ("CD4 T cells", "CD14+ Monocytes"):
                w = P[cs == t]; rows = w.sum(1) > 0
                rec[f"isg_shift_{t.split()[0]}"] = float((((w[rows] / w[rows].sum(1, keepdims=True)) @ sc["target"]) - sc["source"][cs == t][rows]).mean()) if rows.any() else np.nan
                rec[f"retained_{t.split()[0]}_source"] = f["sg"][cs == t].mean(); rec[f"retained_{t.split()[0]}_target"] = f["tg"][ct == t].mean()
            trans.append(rec)
        print("done", d, flush=True)
    for name, t in (("design", design), ("response", resp), ("heterogeneity", het), ("transport", trans)):
        pd.DataFrame(t).to_csv(out / f"{name}.tsv", sep="\t", index=False)
    gs = []
    for side in ("target", "source"):
        for t in ("CD14+ Monocytes", "FCGR3A+ Monocytes", "CD4 T cells", "Dendritic cells"):
            tag = t.split()[0]
            counts, meta = pseudobulk_counts(units[side], t)
            meta.assign(side=side, cell_type=t).to_csv(out / f"pseudobulk_meta_{side}_{tag}.tsv", sep="	", index=False)
            if counts is None:
                print("pseudobulk skipped", side, t, len(meta)); continue
            counts.to_csv(out / f"pseudobulk_counts_{side}_{tag}.tsv.gz", sep="	")
            try:
                de, _ = k02.pseudobulk(units[side], t, side)
            except ImportError:
                continue  # PyDESeq2 not installed (TACC): 16_local_gsea.py runs it on the saved counts
            de.to_csv(out / f"pseudobulk_de_{side}_{tag}.tsv.gz", sep="	")
            g_ = bc.prerank(de["stat"].dropna(), bc.GMT_HS)
            if g_ is not None:
                gs.append(g_.assign(side=side, cell_type=t, donors=int(meta.donor.nunique())))
    if gs:
        pd.concat(gs).to_csv(out / "pseudobulk_gsea_hallmark.tsv", sep="	", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

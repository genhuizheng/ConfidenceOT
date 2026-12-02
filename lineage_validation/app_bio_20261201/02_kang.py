"""Kang et al. 2018 PBMC, control vs IFN-beta 6 h, 8 donors: are the cells ConfidenceOT leaves without a counterpart a
specific IFN-response state, and is that reproducible across donors and separable from sequencing depth?

Biological background (Kang 2018): a 401-gene antiviral cluster rises in all leukocytes; a 767-gene cluster (chemokines,
SLE pathways) is myeloid-specific; proportions do not change. Hypothesis tested here (not assumed): within a cell type,
stimulated cells without a control counterpart (target rejected) are the strongest / a qualitatively different responder
state, and control cells without a stimulated counterpart (source rejected) are a state the stimulation removes.

Per donor unit (best preprocessing, ConfidenceOT-UOT M4-E gates; nothing refitted except the solver comparison):
  scores   hallmark IFN-alpha / IFN-gamma / inflammatory / TNFa-NFkB means (log1p CP10k); AUROC rejected vs retained
           within type and side, on original counts and after thinning both groups to the 25th depth percentile.
  pseudo   CD14+ and FCGR3A+ monocytes (and CD4 T as a lymphoid comparison): donor-paired pseudobulk PyDESeq2
           (~ donor + group, rejected vs retained, donors with >= 5 cells in both groups), hallmark prerank on the Wald stat.
  solvers  donors 1015 and 1488: exact BOT, entropic BOT, gate-free UOT, ConfidenceOT-BOT on the rebuilt coordinates;
           readout: for the stimulated CD14+ monocytes that ConfidenceOT-UOT rejects, where each solver sends them
           (share of their incoming mass from control CD14+ monocytes, from other types), and the IFN score shift of
           their matches.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

TYPES = ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells", "CD4 T cells", "CD8 T cells", "B cells", "NK cells"]
SETS = ["HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INFLAMMATORY_RESPONSE",
        "HALLMARK_TNFA_SIGNALING_VIA_NFKB"]
DONORS = ["101", "1015", "1016", "1039", "107", "1244", "1256", "1488"]


def pseudobulk(units, ctype, side):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    cols, meta = [], []
    for d, (A, rej) in units.items():
        m = (A.obs.cell_type.astype(str).to_numpy() == ctype)
        for grp, gm in (("rejected", rej), ("retained", ~rej)):
            k = m & gm
            if (m & rej).sum() < 5 or (m & ~rej).sum() < 5:
                break
            cols.append(pd.Series(np.asarray(A.X[k].sum(0)).ravel(), index=A.var_names, name=f"{d}_{grp}"))
            meta.append({"sample": f"{d}_{grp}", "donor": d, "group": grp, "cells": int(k.sum())})
    meta = pd.DataFrame(meta)
    if meta.empty or meta.donor.nunique() < 3:
        return None, meta
    meta = meta[meta.donor.isin(meta.donor.value_counts()[lambda x: x == 2].index)].set_index("sample")
    counts = pd.concat(cols, axis=1)[meta.index].T.round().astype(int)
    counts = counts.loc[:, counts.sum(0) >= 10]
    counts = counts.loc[:, ~counts.columns.duplicated()]
    dds = DeseqDataSet(counts=counts, metadata=meta, design="~donor + group", refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["group", "rejected", "retained"], quiet=True); st.summary()
    return st.results_df, meta.reset_index()


def main():
    from sklearn.metrics import roc_auc_score
    import anndata as ad
    out = bc.OUT / "kang"; out.mkdir(parents=True, exist_ok=True)
    hall = bc.read_gmt(bc.GMT_HS)
    rows, gsea, solv = [], [], []
    units = {"source": {}, "target": {}}
    for d in DONORS:
        u = f"Kang_ctrl_to_stim_donor{d}"
        S, T, idx = bc.load_unit("kang", u); g = bc.gates("kang", u)
        for side, A in (("source", S), ("target", T)):
            rej = g[side].reindex(A.obs_names).to_numpy(bool)
            units[side][d] = (A, rej)
            L, tot = bc.lognorm(A)
            depth = int(np.percentile(tot, 25)); Th, _ = bc.thin_to(A, depth, 20261201)
            Lt, _ = bc.lognorm(ad.AnnData(Th, var=A.var))
            ct = A.obs.cell_type.astype(str).to_numpy()
            for t in TYPES:
                m = ct == t
                if m.sum() < 10 or rej[m].sum() < 3 or (~rej[m]).sum() < 3:
                    continue
                rec = {"donor": d, "side": side, "cell_type": t, "cells": int(m.sum()), "rejected": int(rej[m].sum()),
                       "depth_auroc_rejected_deeper": roc_auc_score(rej[m], tot[m])}
                for s in SETS:
                    for tag, X in (("orig", L), ("thin", Lt)):
                        sc_ = bc.score(X, A.var_names, hall[s])[m]
                        rec[f"{s.replace('HALLMARK_', '')}_{tag}_auroc"] = roc_auc_score(rej[m], sc_)
                rows.append(rec)
        # solver comparison on two donors
        if d in ("1015", "1488"):
            import otdb_common as oc
            C, Xc, Yc, scale, rng = bc.coordinates(S, T, idx)
            res = oc.solve_all(C, Xc, Yc, scale, rng, idx, solvers=("emd", "sinkhorn", "uot", "confidenceot_bot"))
            P = bc.coupling("kang", u, S, T)
            rs, rt = g["source"].reindex(S.obs_names).to_numpy(bool), g["target"].reindex(T.obs_names).to_numpy(bool)
            res["confidenceot_uot_production"] = {"coupling": P, "source_gate": ~rs, "target_gate": ~rt}
            cs_, ct_ = S.obs.cell_type.astype(str).to_numpy(), T.obs.cell_type.astype(str).to_numpy()
            Ls, _ = bc.lognorm(S); Lt2, _ = bc.lognorm(T)
            ifn_s = bc.score(Ls, S.var_names, hall[SETS[0]]); ifn_t = bc.score(Lt2, T.var_names, hall[SETS[0]])
            focus = (ct_ == "CD14+ Monocytes") & rt   # stimulated CD14+ monocytes rejected by ConfidenceOT-UOT
            for name, r in res.items():
                if "error" in r:
                    solv.append({"donor": d, "solver": name, "error": r["error"]}); continue
                M = r["coupling"].copy()
                sg = r["source_gate"] if r.get("source_gate") is not None else np.ones(S.n_obs, bool)
                tg = r["target_gate"] if r.get("target_gate") is not None else np.ones(T.n_obs, bool)
                M[~sg, :] = 0; M[:, ~tg] = 0
                inc = M[:, focus]; tot_in = inc.sum()
                rec = {"donor": d, "solver": name, "focus_cells": int(focus.sum()), "focus_incoming_mass": float(tot_in),
                       "focus_from_CD14": float(inc[cs_ == "CD14+ Monocytes"].sum() / tot_in) if tot_in > 0 else np.nan,
                       "focus_from_FCGR3A": float(inc[cs_ == "FCGR3A+ Monocytes"].sum() / tot_in) if tot_in > 0 else np.nan,
                       "focus_from_nonmyeloid": float(inc[~np.isin(cs_, ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"])].sum() / tot_in) if tot_in > 0 else np.nan}
                # same-type mass over all retained mass, and IFN shift of matched pairs for CD14+ monocytes
                same = (cs_[:, None] == ct_[None, :])
                rec["same_type_mass"] = float((M * same).sum() / M.sum())
                w = M[cs_ == "CD14+ Monocytes"]
                rec["cd14_ifn_shift"] = float(((w / np.maximum(w.sum(1, keepdims=True), 1e-300)) @ ifn_t - ifn_s[cs_ == "CD14+ Monocytes"])[w.sum(1) > 0].mean())
                solv.append(rec)
            print("solvers", d, flush=True)
    pd.DataFrame(rows).to_csv(out / "scores_by_type.tsv", sep="\t", index=False)
    for side in ("target", "source"):
        for t in ("CD14+ Monocytes", "FCGR3A+ Monocytes", "CD4 T cells"):
            de, meta = pseudobulk(units[side], t, side)
            meta.assign(side=side, cell_type=t).to_csv(out / f"pseudobulk_meta_{side}_{t.split()[0]}.tsv", sep="\t", index=False)
            if de is None:
                print("pseudobulk skipped", side, t, len(meta)); continue
            de.to_csv(out / f"pseudobulk_de_{side}_{t.split()[0]}.tsv.gz", sep="\t")
            gs = bc.prerank(de["stat"].dropna(), bc.GMT_HS).assign(side=side, cell_type=t, donors=int(meta.donor.nunique()) if len(meta) else 0)
            gsea.append(gs); print("pseudobulk", side, t, "donors", meta.donor.nunique(), flush=True)
    if gsea:
        pd.concat(gsea).to_csv(out / "pseudobulk_gsea_hallmark.tsv", sep="\t", index=False)
    pd.DataFrame(solv).to_csv(out / "solvers.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

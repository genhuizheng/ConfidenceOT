"""Zebrafish heart, Wnt inhibition (IWR-1) at 7 and 3 dpi: does IWR-1 remove the endocardium-derived fibroblast states,
and does ConfidenceOT identify exactly those morphine-treated source states as lacking a counterpart in IWR-1 hearts?

Published evidence (Hu et al. 2022, Fig. 6c-e, Supplementary Fig. 26; in situ hybridisation): IWR-1 strongly reduces
perivascular cells and the endocardium-derived nppc, spock3 and valve fibroblasts; the other transient fibroblasts stay
broadly similar. Units: Source = morphine-treated hearts, Target = morphine + IWR-1 hearts, same dpi (the IWR-1 hearts
also received morphine). Best preprocessing, ConfidenceOT-UOT M4-E (TACC rows); nothing refitted except the solvers.
  composition  share of each type per heart (orig.ident) on both sides: is the depletion reproducible across hearts?
  rejection    source rejected share per type; within each type by depth quartile (log total counts, within side).
  agreement    Spearman over types (>= 20 source cells) of depletion log2(target share / source share) vs source
               rejected share.
  solvers      exact BOT, entropic BOT, gate-free UOT, ConfidenceOT-BOT on the rebuilt coordinates (source subsampled to
               4,000 with every cell of the focus types kept; all target cells), plus the production ConfidenceOT-UOT
               coupling on the same cells: per source type, share of its cells left unmatched (row mass < 10% of the
               uniform row mass) and where its mass goes (target type shares); kNN-1 target type in the same geometry.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

UNITS = ["Zebrafish_morphine_to_IWR1_7dpi", "Zebrafish_morphine_to_IWR1_3dpi"]
FOCUS = ["Fibroblasts (spock3)", "Valve fibroblasts", "Perivascular cells", "Fibroblasts (nppc)", "Endocardium (Ventricle)",
         "Endocardium (Atrium)", "Endocardium (frzb)", "Fibroblasts (col12a1a)", "Fibroblasts (col11a1a)", "Fibroblasts (const.)",
         "Epicardium (Ventricle)", "Cardiomyocytes (Ventricle)", "Cardiomyocytes (Atrium)", "Macrophages"]
ENDO_DERIVED = ["Fibroblasts (spock3)", "Valve fibroblasts", "Fibroblasts (nppc)"]
SUB = 4000


def main():
    from scipy.stats import spearmanr
    import otdb_common as oc
    out = bc.OUT / "zebrafish_iwr1"; out.mkdir(parents=True, exist_ok=True)
    comp, rej_rows, dep_rows, solv, agree = [], [], [], [], []
    for u in UNITS:
        S, T, idx = bc.load_unit("zebrafish", u); g = bc.gates("zebrafish", u)
        rs = g["source"].reindex(S.obs_names).to_numpy(bool); rt = g["target"].reindex(T.obs_names).to_numpy(bool)
        cs, ct = S.obs.Cell_type.astype(str).to_numpy(), T.obs.Cell_type.astype(str).to_numpy()
        for side, A in (("source", S), ("target", T)):
            h = A.obs.groupby(["orig.ident", "Cell_type"], observed=True).size().unstack(fill_value=0)
            sh = h.div(h.sum(1), axis=0)
            for heart, r in sh.iterrows():
                for t in FOCUS:
                    comp.append({"unit": u, "side": side, "heart": heart, "cell_type": t, "share": float(r.get(t, 0.0)),
                                 "cells": int(h.loc[heart].get(t, 0)), "heart_cells": int(h.loc[heart].sum())})
        tot_s = np.asarray(S.X.sum(1)).ravel()
        qd = pd.qcut(pd.Series(np.log1p(tot_s)).rank(method="first"), 4, labels=["Q1", "Q2", "Q3", "Q4"]).to_numpy()
        sshare = pd.Series(cs).value_counts(normalize=True); tshare = pd.Series(ct).value_counts(normalize=True)
        for t in sorted(set(cs)):
            m = cs == t
            rec = {"unit": u, "cell_type": t, "source_cells": int(m.sum()), "target_cells": int((ct == t).sum()),
                   "source_share": float(sshare.get(t, 0)), "target_share": float(tshare.get(t, 0)),
                   "source_rejected": float(rs[m].mean())}
            rec["log2_depletion"] = float(np.log2((rec["target_share"] + 1e-4) / (rec["source_share"] + 1e-4)))
            rej_rows.append(rec)
            if t in FOCUS:
                for qq in ("Q1", "Q2", "Q3", "Q4"):
                    k = m & (qd == qq)
                    if k.sum():
                        dep_rows.append({"unit": u, "cell_type": t, "depth_quartile": qq, "cells": int(k.sum()), "rejected_share": float(rs[k].mean())})
        R = pd.DataFrame([r for r in rej_rows if r["unit"] == u and r["source_cells"] >= 20])
        rho = spearmanr(R.log2_depletion, R.source_rejected).correlation
        agree.append({"unit": u, "types": len(R), "spearman_depletion_vs_rejection": float(rho)})
        # solvers
        rng = np.random.default_rng(20261201)
        keep = np.isin(cs, ENDO_DERIVED + ["Perivascular cells"]); rest = np.flatnonzero(~keep)
        keep[rng.choice(rest, min(SUB - keep.sum(), len(rest)), replace=False)] = True
        Ss = S[keep].copy(); css = cs[keep]
        C, Xc, Yc, scale, rng2 = bc.coordinates(Ss, T, idx)
        res = oc.solve_all(C, Xc, Yc, scale, rng2, idx, solvers=("emd", "sinkhorn", "uot", "confidenceot_bot"))
        P = bc.coupling("zebrafish", u, S, T)[keep]
        res["confidenceot_uot_production"] = {"coupling": P, "source_gate": ~rs[keep], "target_gate": ~rt}
        sim = Xc @ Yc.T; nn1 = sim.argmax(1)
        for name, r in res.items():
            if "error" in r:
                solv.append({"unit": u, "solver": name, "error": r["error"]}); continue
            M = r["coupling"].copy()
            sg = r["source_gate"] if r.get("source_gate") is not None else np.ones(len(css), bool)
            tg = r["target_gate"] if r.get("target_gate") is not None else np.ones(T.n_obs, bool)
            M[~sg, :] = 0; M[:, ~tg] = 0
            row = M.sum(1); expected = 1.0 / len(css)
            for t in FOCUS:
                m = css == t
                if m.sum() < 3:
                    continue
                out_m = M[m]; tot = out_m.sum()
                dest = pd.Series(out_m.sum(0), index=ct).groupby(level=0).sum() / tot if tot > 0 else pd.Series(dtype=float)
                rec = {"unit": u, "solver": name, "source_type": t, "cells": int(m.sum()), "unmatched_share": float((row[m] < 0.1 * expected).mean()),
                       "to_same_type": float(dest.get(t, 0.0)) if tot > 0 else np.nan,
                       "top_destination": dest.idxmax() if tot > 0 else "", "top_destination_share": float(dest.max()) if tot > 0 else np.nan}
                solv.append(rec)
        for t in FOCUS:
            m = css == t
            if m.sum() >= 3:
                d = pd.Series(ct[nn1[m]]).value_counts(normalize=True)
                solv.append({"unit": u, "solver": "knn1", "source_type": t, "cells": int(m.sum()), "unmatched_share": 0.0,
                             "to_same_type": float(d.get(t, 0.0)), "top_destination": d.idxmax(), "top_destination_share": float(d.max())})
        print("done", u, flush=True)
    pd.DataFrame(comp).to_csv(out / "composition_by_heart.tsv", sep="\t", index=False)
    pd.DataFrame(rej_rows).to_csv(out / "rejection_vs_depletion.tsv", sep="\t", index=False)
    pd.DataFrame(dep_rows).to_csv(out / "rejection_by_depth.tsv", sep="\t", index=False)
    pd.DataFrame(solv).to_csv(out / "solvers.tsv", sep="\t", index=False)
    pd.DataFrame(agree).to_csv(out / "agreement.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

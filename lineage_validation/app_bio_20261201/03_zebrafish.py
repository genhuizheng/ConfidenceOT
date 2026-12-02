"""Zebrafish heart cryoinjury (Hu et al. 2022): which fibroblast states arise without a pre-injury counterpart, and where
do OT methods place the origins of the transient fibroblasts compared with lineage tracing?

Published reference (Hu 2022, via moslin, Lange 2024 Fig. 4c; Cre-lox for col12a1a): col12a1a fibroblasts are of
epicardial origin, nppc fibroblasts of endocardial origin (moslin: 77% / 87% of incoming mass).
Analyses, untreated hearts, Ctrl -> 3 dpi and 3 -> 7 dpi:
  markers  top marker genes of each injury fibroblast type vs constitutive fibroblasts (Wilcoxon on log1p CP10k, all QC
           cells of the unit's target side), to show the states are the published ones (col12a1a, col11a1a, nppc, ...).
  solvers  on a seeded subsample of 4,000 cells per side (all injury fibroblasts kept), exact BOT, entropic BOT, gate-free
           UOT, ConfidenceOT-BOT and the production ConfidenceOT-UOT coupling restricted to the same cells: for each injury
           type, (i) the share of its target cells with incoming mass (matched) and (ii) the share of its incoming mass by
           source group, under two origin definitions (layer clusters only; layer + constitutive / cfd / cxcl12a /
           proliferating fibroblasts for col12a1a, + spock3 for nppc, as moslin's Methods were summarised; unverified).
  depth    rejected vs retained target col12a1a and source endocardium: depth AUROC and marker scores after thinning.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

UNITS = ["Zebrafish_untreated_Ctrl_to_3dpi", "Zebrafish_untreated_3dpi_to_7dpi"]
INJ = ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (proliferating)"]
GROUPS = {"epicardium": ["Epicardium (Atrium)", "Epicardium (Ventricle)"],
          "const./cfd/cxcl12a/prolif. fib.": ["Fibroblasts (const.)", "Fibroblasts (cfd)", "Fibroblasts (cxcl12a)", "Fibroblasts (proliferating)"],
          "endocardium": ["Endocardium (Atrium)", "Endocardium (Ventricle)"],
          "endocard. frzb / fib. spock3": ["Endocardium (frzb)", "Fibroblasts (spock3)"],
          "injury fibroblasts": ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (mpeg1.1)"]}
SUB = 4000


def main():
    import anndata as ad
    from sklearn.metrics import roc_auc_score
    import otdb_common as oc
    out = bc.OUT / "zebrafish"; out.mkdir(parents=True, exist_ok=True)
    mk, solv, dep = [], [], []
    for u in UNITS:
        S, T, idx = bc.load_unit("zebrafish", u); g = bc.gates("zebrafish", u)
        rs = g["source"].reindex(S.obs_names).to_numpy(bool); rt = g["target"].reindex(T.obs_names).to_numpy(bool)
        cs, ct = S.obs.Cell_type.astype(str).to_numpy(), T.obs.Cell_type.astype(str).to_numpy()
        # markers of injury types (target side) vs constitutive fibroblasts
        Lt, tot_t = bc.lognorm(T)
        for t in INJ:
            m = ct == t; ref = ct == "Fibroblasts (const.)"
            if m.sum() < 15:
                continue
            sel = m | ref
            de = bc.wilcoxon_rank(Lt[sel], np.asarray(T.var_names), m[sel])
            top = de.sort_values("z", ascending=False).head(15)
            mk.append({"unit": u, "cell_type": t, "cells": int(m.sum()), "top_markers": ", ".join(top.index)})
        # depth checks
        Ls, tot_s = bc.lognorm(S)
        for side, A, rej, typ, tot in (("target", T, rt, ct, tot_t), ("source", S, rs, cs, tot_s)):
            for t in ("Fibroblasts (col12a1a)", "Endocardium (Atrium)", "Endocardium (Ventricle)", "Fibroblasts (col11a1a)"):
                m = typ == t
                if m.sum() >= 20 and 0 < rej[m].sum() < m.sum():
                    dep.append({"unit": u, "side": side, "cell_type": t, "cells": int(m.sum()), "rejected_share": float(rej[m].mean()),
                                "depth_auroc_rejected_deeper": roc_auc_score(rej[m], tot[m]),
                                "median_depth_rejected": float(np.median(tot[m][rej[m]])), "median_depth_retained": float(np.median(tot[m][~rej[m]]))})
        # solver comparison on a subsample (injury fibroblasts kept on both sides)
        rng = np.random.default_rng(20261201)
        keep_s = np.zeros(S.n_obs, bool); keep_t = np.zeros(T.n_obs, bool)
        for keep, typ in ((keep_s, cs), (keep_t, ct)):
            pri = np.flatnonzero(np.isin(typ, INJ)); rest = np.flatnonzero(~np.isin(typ, INJ))
            keep[pri] = True; keep[rng.choice(rest, SUB - len(pri), replace=False)] = True
        Ss, Ts = S[keep_s].copy(), T[keep_t].copy()
        C, Xc, Yc, scale, rng2 = bc.coordinates(Ss, Ts, idx)
        res = oc.solve_all(C, Xc, Yc, scale, rng2, idx, solvers=("emd", "sinkhorn", "uot", "confidenceot_bot"))
        P = bc.coupling("zebrafish", u, S, T)[np.ix_(keep_s, keep_t)]
        res["confidenceot_uot_production"] = {"coupling": P, "source_gate": ~rs[keep_s], "target_gate": ~rt[keep_t]}
        css, cts = cs[keep_s], ct[keep_t]
        for name, r in res.items():
            if "error" in r:
                solv.append({"unit": u, "solver": name, "error": r["error"]}); continue
            M = r["coupling"].copy()
            sg = r["source_gate"] if r.get("source_gate") is not None else np.ones(len(css), bool)
            tg = r["target_gate"] if r.get("target_gate") is not None else np.ones(len(cts), bool)
            M[~sg, :] = 0; M[:, ~tg] = 0
            col = M.sum(0); expected = 1.0 / len(cts)
            for t in INJ:
                m = cts == t
                if not m.any():
                    continue
                inc = M[:, m].sum(1); tot_in = inc.sum()
                rec = {"unit": u, "solver": name, "target_type": t, "target_cells": int(m.sum()),
                       "matched_share": float((col[m] >= 0.1 * expected).mean()), "incoming_mass": float(tot_in)}
                for gname, members in GROUPS.items():
                    rec[gname] = float(inc[np.isin(css, members)].sum() / tot_in) if tot_in > 0 else np.nan
                if tot_in > 0:
                    rec["other"] = 1 - sum(rec[k] for k in GROUPS)
                solv.append(rec)
        print("solvers", u, flush=True)
    pd.DataFrame(mk).to_csv(out / "injury_markers.tsv", sep="\t", index=False)
    pd.DataFrame(solv).to_csv(out / "solvers_origins.tsv", sep="\t", index=False)
    pd.DataFrame(dep).to_csv(out / "depth_checks.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

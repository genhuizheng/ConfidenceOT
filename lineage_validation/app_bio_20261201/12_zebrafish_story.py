"""Application B, zebrafish heart cryoinjury (Hu et al. 2022), untreated time course Ctrl -> 3 dpi -> 7 dpi: figure data.

Questions: which cardiac states become transcriptionally new after injury; how do injury fibroblast states relate to
earlier states in RNA; does confidence-aware correspondence agree better with the published lineage evidence for nppc
fibroblasts (endocardial: scar trees + fli1:Cre-ERT2), and what do the methods say about col12a1a (epicardial by tcf21-Cre,
constitutive-fibroblast / col11a1a precursor by the paper's RNA trajectories)?

Rejection statistics and depth strata use the production ConfidenceOT-UOT gate on all 10,000 + 10,000 cells of each unit
(TACC rows). Method comparisons use the four-method fits of 10_ on two seeded 4,000-cell subsamples per side (every
injury fibroblast and epicardial cell kept); the same panels report the refitted gates on those cells.
No zebrafish hallmark collection exists; programmes are shown with marker genes instead of GSEA.

  composition  share of each focus type per heart (orig.ident) and time point (data).
  rejection    production gate: rejected share per type and side; within depth quartiles (log total counts, within side).
  markers      mean log1p CP10k and detected fraction of marker genes per type (target side of each unit; Ctrl = source).
  origins      for each injury target type and method: matched coverage (retained target cells), incoming mass, and the
               share of incoming mass by source group (denominator = incoming mass of that type, retained cells only);
               nppc additionally by cell average (each nppc cell's incoming mass normalised to 1, then averaged).
  decomposition (3 -> 7 dpi, nppc): gate-free couplings with the ConfidenceOT gates applied after the fit (source gate only,
               target gate only, both), to separate cell selection from the change of the coupling itself.
Outputs: results/app_bio_20261201/analysis/figB_zebrafish/*.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

UNITS = {"ctrl3": "Zebrafish_untreated_Ctrl_to_3dpi", "d3d7": "Zebrafish_untreated_3dpi_to_7dpi"}
FOCUS = ["Fibroblasts (col11a1a)", "Fibroblasts (proliferating)", "Fibroblasts (mpeg1.1)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)",
         "Fibroblasts (spock3)", "Fibroblasts (const.)", "Fibroblasts (cfd)", "Fibroblasts (cxcl12a)", "Valve fibroblasts",
         "Epicardium (Ventricle)", "Epicardium (Atrium)", "Endocardium (Ventricle)", "Endocardium (Atrium)", "Endocardium (frzb)",
         "Cardiomyocytes (Ventricle)", "Cardiomyocytes (Atrium)", "Cardiomyocytes (ttn.2)", "Macrophages", "Smooth muscle cells"]
INJ = ["Fibroblasts (col11a1a)", "Fibroblasts (proliferating)", "Fibroblasts (mpeg1.1)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)"]
GENES = ["col11a1a", "col12a1a", "col12a1b", "postnb", "fn1b", "nppc", "spock3", "vwf", "cdh5", "kdrl", "mki67", "top2a",
         "mpeg1.1", "tcf21", "tbx18", "col1a2", "myl7", "vmhc", "fabp7a", "cfd"]
GROUPS = {"endocardium": ["Endocardium (Atrium)", "Endocardium (Ventricle)"],
          "endocardium frzb / fibroblasts spock3": ["Endocardium (frzb)", "Fibroblasts (spock3)"],
          "epicardium": ["Epicardium (Atrium)", "Epicardium (Ventricle)"],
          "constitutive / cfd / cxcl12a fibroblasts": ["Fibroblasts (const.)", "Fibroblasts (cfd)", "Fibroblasts (cxcl12a)"],
          "injury fibroblasts": ["Fibroblasts (col11a1a)", "Fibroblasts (col12a1a)", "Fibroblasts (nppc)", "Fibroblasts (mpeg1.1)",
                                 "Fibroblasts (proliferating)"]}


def origin(P, css, cts, t):
    m = cts == t; inc = P[:, m]; tot = inc.sum()
    rec = {"target_cells": int(m.sum()), "incoming_mass": tot, "incoming_fraction_of_transported": tot / P.sum() if P.sum() > 0 else np.nan}
    col = inc.sum(0)
    for g, mem in GROUPS.items():
        sm = np.isin(css, mem)
        rec[g] = inc[sm].sum() / tot if tot > 0 else np.nan
        ok = col > 0
        rec[f"{g}__cell_average"] = float((inc[sm][:, ok].sum(0) / col[ok]).mean()) if ok.any() else np.nan
    rec["other"] = 1 - sum(rec[g] for g in GROUPS) if tot > 0 else np.nan
    return rec


def main():
    out = bc.OUT / "figB_zebrafish"; out.mkdir(parents=True, exist_ok=True)
    comp, rej, dq, mk, orig, dec = [], [], [], [], [], []
    for tag, u in UNITS.items():
        S, T, idx = bc.load_unit("zebrafish", u); g = bc.gates("zebrafish", u)
        for side, A in (("source", S), ("target", T)):
            r = g[side].reindex(A.obs_names).to_numpy(bool); typ = A.obs.Cell_type.astype(str).to_numpy()
            tp = A.obs.time.astype(str).iloc[0]
            h = A.obs.groupby(["orig.ident", "Cell_type"], observed=True).size().unstack(fill_value=0)
            for heart, row in h.div(h.sum(1), axis=0).iterrows():
                for t in FOCUS:
                    comp.append({"unit": tag, "side": side, "time": tp, "heart": heart, "cell_type": t, "share": float(row.get(t, 0.0)),
                                 "heart_cells": int(h.loc[heart].sum())})
            L, tot = bc.lognorm(A)
            q = pd.qcut(pd.Series(np.log1p(tot)).rank(method="first"), 4, labels=False).to_numpy()
            for t in sorted(set(typ)):
                m = typ == t
                rej.append({"unit": tag, "side": side, "time": tp, "cell_type": t, "cells": int(m.sum()), "rejected_share": float(r[m].mean()),
                            "median_depth": float(np.median(tot[m]))})
                if t in FOCUS:
                    for k in range(4):
                        kk = m & (q == k)
                        if kk.sum() >= 5:
                            dq.append({"unit": tag, "side": side, "cell_type": t, "depth_quartile": f"Q{k + 1}", "cells": int(kk.sum()),
                                       "rejected_share": float(r[kk].mean())})
            vn = pd.Index(A.var_names)
            for t in FOCUS:
                m = typ == t
                if m.sum() < 5:
                    continue
                for gname in GENES:
                    j = vn.get_indexer([gname])[0]
                    if j < 0:
                        continue
                    x = L[m][:, j].toarray().ravel()
                    mk.append({"unit": tag, "side": side, "time": tp, "cell_type": t, "gene": gname, "cells": int(m.sum()),
                               "mean_log1p": float(x.mean()), "detected": float((x > 0).mean())})
        for seed in (1, 2):
            Ss, Ts, fits, info, prod = bc.four_methods(f"zf_{tag}_s{seed}")
            css, cts = Ss.obs.Cell_type.astype(str).to_numpy(), Ts.obs.Cell_type.astype(str).to_numpy()
            for mname, f in fits.items():
                for t in INJ:
                    if (cts == t).sum() == 0:
                        continue
                    rec = {"unit": tag, "seed": seed, "method": mname, "target_type": t, "retained_target_cells": float(f["tg"][cts == t].mean()),
                           "transported_mass": f["P"].sum(), **origin(f["P"], css, cts, t)}
                    for gname, mem in GROUPS.items():
                        rec[f"{gname}__source_retained"] = float(f["sg"][np.isin(css, mem)].mean())
                    orig.append(rec)
            if tag == "d3d7":
                z = np.load(bc.FM_ROOT / f"zf_{tag}_s{seed}" / "couplings.npz")
                for free, gated in (("BOT", "ConfidenceOT-BOT"), ("UOT", "ConfidenceOT-UOT")):
                    P0 = z[f"{free}__coupling"].astype(np.float64)
                    sg, tg = z[f"{gated}__source_gate"], z[f"{gated}__target_gate"]
                    for lab, ms, mt in (("gate-free fit", None, None), ("+ source gate (after fit)", sg, None),
                                        ("+ target gate (after fit)", None, tg), ("+ both gates (after fit)", sg, tg)):
                        P = P0.copy()
                        if ms is not None:
                            P[~ms, :] = 0
                        if mt is not None:
                            P[:, ~mt] = 0
                        dec.append({"seed": seed, "backbone": free, "variant": lab, "retained_nppc_cells": float((mt if mt is not None else np.ones(len(cts), bool))[cts == "Fibroblasts (nppc)"].mean()),
                                    **origin(P, css, cts, "Fibroblasts (nppc)")})
                    f = fits[gated]
                    dec.append({"seed": seed, "backbone": free, "variant": f"{gated} (refit with gate)", "retained_nppc_cells": float(f["tg"][cts == "Fibroblasts (nppc)"].mean()),
                                **origin(f["P"], css, cts, "Fibroblasts (nppc)")})
            print("done", tag, seed, flush=True)
    for name, t in (("composition", comp), ("rejection", rej), ("rejection_by_depth", dq), ("markers", mk), ("origins", orig), ("nppc_decomposition", dec)):
        pd.DataFrame(t).to_csv(out / f"{name}.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

"""Supporting panel set, zebrafish IWR-1 (Wnt inhibition): morphine-treated hearts (Source) vs morphine + IWR-1 hearts
(Target), same dpi (3 and 7). Kept apart from the untreated time course.

Question: does rejection follow changes in abundance of the Wnt-dependent states (published: perivascular, nppc, spock3,
valve fibroblasts reduced; Hu 2022 Fig. 6, summary-level check) or changes of transcriptional state?

  hearts       share of each focus type per heart (3 + 3 hearts at 7 dpi; 6 + 3 at 3 dpi) (data).
  abundance    per type: source / target share, log2 depletion, production-gate rejected share (all cells), and the
               rejected share per source heart (replicate variation of the gate).
  depth        production gate, rejected share within depth quartiles per focus type.
  state        for the depleted fibroblast states: do their source cells have a same-type nearest match in RNA? (share of
               the type's incoming mass that comes from the same type, per method), i.e. a counterpart state exists but is rarer.
  transport    four methods on two seeded subsamples (4,000 source cells with every focus-type cell kept; target subsample
               4,000 or all if fewer): per focus source type, retained share (gated methods), row mass relative to uniform,
               destination type shares (top 3), denominator = mass leaving the type.
Outputs: results/app_bio_20261201/analysis/figB_iwr1/*.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

UNITS = {"iwr7": "Zebrafish_morphine_to_IWR1_7dpi", "iwr3": "Zebrafish_morphine_to_IWR1_3dpi"}
FOCUS = ["Valve fibroblasts", "Fibroblasts (spock3)", "Perivascular cells", "Fibroblasts (nppc)", "Fibroblasts (col12a1a)",
         "Fibroblasts (col11a1a)", "Fibroblasts (const.)", "Endocardium (Ventricle)", "Endocardium (Atrium)", "Endocardium (frzb)",
         "Epicardium (Ventricle)", "Cardiomyocytes (Ventricle)", "Macrophages", "Smooth muscle cells"]
SRC_FOCUS = ["Valve fibroblasts", "Fibroblasts (spock3)", "Perivascular cells", "Fibroblasts (col12a1a)", "Fibroblasts (col11a1a)",
             "Endocardium (Ventricle)", "Fibroblasts (const.)"]


def main():
    from scipy.stats import spearmanr
    out = bc.OUT / "figB_iwr1"; out.mkdir(parents=True, exist_ok=True)
    hearts, ab, per_heart, dq, tr, agree = [], [], [], [], [], []
    for tag, u in UNITS.items():
        S, T, idx = bc.load_unit("zebrafish", u); g = bc.gates("zebrafish", u)
        rs = g["source"].reindex(S.obs_names).to_numpy(bool)
        cs, ct = S.obs.Cell_type.astype(str).to_numpy(), T.obs.Cell_type.astype(str).to_numpy()
        for side, A in (("source", S), ("target", T)):
            h = A.obs.groupby(["orig.ident", "Cell_type"], observed=True).size().unstack(fill_value=0)
            for heart, row in h.div(h.sum(1), axis=0).iterrows():
                for t in FOCUS:
                    hearts.append({"unit": tag, "side": side, "heart": heart, "cell_type": t, "share": float(row.get(t, 0.0)),
                                   "cells": int(h.loc[heart].get(t, 0)), "heart_cells": int(h.loc[heart].sum())})
        ss, ts = pd.Series(cs).value_counts(normalize=True), pd.Series(ct).value_counts(normalize=True)
        for t in sorted(set(cs) | set(ct)):
            m = cs == t
            ab.append({"unit": tag, "cell_type": t, "source_cells": int(m.sum()), "target_cells": int((ct == t).sum()),
                       "source_share": float(ss.get(t, 0)), "target_share": float(ts.get(t, 0)),
                       "log2_depletion": float(np.log2((ts.get(t, 0) + 1e-4) / (ss.get(t, 0) + 1e-4))),
                       "source_rejected": float(rs[m].mean()) if m.any() else np.nan})
        A_ = pd.DataFrame([r for r in ab if r["unit"] == tag and r["source_cells"] >= 20])
        agree.append({"unit": tag, "types": len(A_), "spearman": float(spearmanr(A_.log2_depletion, A_.source_rejected).correlation),
                      "source_rejected_all": float(rs.mean()), "source_cells": S.n_obs, "target_cells": T.n_obs})
        heart = S.obs["orig.ident"].astype(str).to_numpy()
        for hh in np.unique(heart):
            for t in SRC_FOCUS:
                m = (heart == hh) & (cs == t)
                if m.sum() >= 3:
                    per_heart.append({"unit": tag, "heart": hh, "cell_type": t, "cells": int(m.sum()), "rejected_share": float(rs[m].mean())})
        tot = np.asarray(S.X.sum(1)).ravel(); q = pd.qcut(pd.Series(tot).rank(method="first"), 4, labels=False).to_numpy()
        for t in SRC_FOCUS:
            for k in range(4):
                m = (cs == t) & (q == k)
                if m.sum() >= 3:
                    dq.append({"unit": tag, "cell_type": t, "depth_quartile": f"Q{k + 1}", "cells": int(m.sum()), "rejected_share": float(rs[m].mean())})
        for seed in (1, 2):
            Ss, Ts, fits, info, prod = bc.four_methods(f"zf_{tag}_s{seed}")
            css, cts = Ss.obs.Cell_type.astype(str).to_numpy(), Ts.obs.Cell_type.astype(str).to_numpy()
            for mname, f in fits.items():
                P = f["P"]; uni = P.sum() / P.shape[0]
                for t in SRC_FOCUS:
                    m = css == t
                    if m.sum() < 3:
                        continue
                    row = P[m].sum(1); outm = row.sum()
                    dest = (pd.Series(P[m].sum(0), index=cts).groupby(level=0).sum() / outm).sort_values(ascending=False) if outm > 0 else pd.Series(dtype=float)
                    rec = {"unit": tag, "seed": seed, "method": mname, "source_type": t, "cells": int(m.sum()),
                           "retained_share": float(f["sg"][m].mean()), "row_mass_vs_uniform_median": float(np.median(row / uni)) if uni > 0 else np.nan,
                           "to_same_type": float(dest.get(t, 0.0)) if outm > 0 else np.nan}
                    for k in range(3):
                        rec[f"dest{k + 1}"] = dest.index[k] if len(dest) > k else ""
                        rec[f"dest{k + 1}_share"] = float(dest.iloc[k]) if len(dest) > k else np.nan
                    tr.append(rec)
            print("done", tag, seed, flush=True)
    for name, t in (("hearts", hearts), ("abundance", ab), ("rejection_per_heart", per_heart), ("rejection_by_depth", dq),
                    ("transport", tr), ("agreement", agree)):
        pd.DataFrame(t).to_csv(out / f"{name}.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

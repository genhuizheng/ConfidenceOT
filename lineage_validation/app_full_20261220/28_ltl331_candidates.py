"""Which LTL331 state and stage carries the strongest evidence? The assessment that decides the figure's focus.

Nothing here refits or recalibrates anything: it reads the frozen per-cell table written by the rerun
(`analysis/ltl331/cells.tsv.gz`), which carries, for every one of the fourteen fitted sides, that cell's gate,
its score and margin, and its transported mass.

MASS ACCOUNTING, verified against fit.json before anything is plotted (`--verify`)

  The UOT marginals are uniform, so a cell's nominal mass is 1/n on its side and a state's nominal mass is its
  share of that side's cells. Per cell the table gives

    mass_active   mass this cell moves on the retained x retained block
    mass_all      mass this cell moves in total, its rejected partners included

  and this script checks, for all fourteen sides: sum(mass_all) == total_mass, sum(mass_active) == active_mass,
  0 <= mass_active <= mass_all <= 1/n, and mass_active == 0 for every rejected cell. The upper bound is checked
  rather than assumed - a UOT marginal is not obliged to stay under its nominal value - and only because it
  holds on every side here is the per-side decomposition below a partition rather than a forced percentage:

    active            sum(mass_active)                 retained -> retained
    to_rejected       sum(mass_all - mass_active)      transported, but the partner is rejected
    untransported     sum(1/n - mass_all)              never left this side

THE CRITERIA FOR A FOCAL POPULATION, fixed here before the numbers were looked at

  C1  at least 300 cells of the state on that fitted side          an exploratory DE contrast needs both arms
  C2  rejection fraction in [0.10, 0.90]                            outside this the gate separates nothing
  C3  the pair's active mass at least 0.05                          below it the coupling is almost empty
  C4  the state appears on both sides of one middle time point      the two-context comparison needs both gates
  C5  a molecular contrast between retained and rejected cells of
      that state, |AUROC - 0.5| >= 0.10 on at least one of the
      authors' own programmes                                       the molecular panel needs something to show

  C1-C4 are filters on the design and the fit. C5 is the only one that looks at expression, and it is reported
  for every candidate that passes C1-C4, not only for the one chosen. A candidate is never excluded for having
  a *low* rejection rate alone, nor chosen for having the highest: C2 is two-sided on purpose.

Usage: python 28_ltl331_candidates.py [--verify]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RES = ROOT / "results" / "app_full_20261220"
AN = RES / "analysis" / "ltl331"
OT = RES / "ot" / "ltl331"

TIMES = ["w00", "w02", "w04", "w08", "w12", "w16", "w20R", "w22R"]
TLAB = {"w00": "preCx", "w02": "2 wk", "w04": "4 wk", "w08": "8 wk", "w12": "12 wk", "w16": "16 wk",
        "w20R": "20 wk R", "w22R": "22 wk R"}
PAIRS = [("w0-2", "LTL331__w00_preCX_1__w02_2wkCX_2", "w00", "w02"),
         ("w2-4", "LTL331__w02_2wkCX_2__w04_4wkCX_1", "w02", "w04"),
         ("w4-8", "LTL331__w04_4wkCX_1__w08_8wkCX_1", "w04", "w08"),
         ("w8-12", "LTL331__w08_8wkCX_1__w12_12wkCX_2", "w08", "w12"),
         ("w12-16", "LTL331__w12_12wkCX_2__w16_16wkCX_1", "w12", "w16"),
         ("w16-20R", "LTL331__w16_16wkCX_1__w20_20wkCX_1_R", "w16", "w20R"),
         ("w20R-22R", "LTL331__w20_20wkCX_1_R__w22_22wkCX_2_R", "w20R", "w22R")]

STATE_OF_CLUSTER = {11: "AR-high PRAD", 15: "AR-high PRAD",
                    0: "AR-low PRAD", 2: "AR-low PRAD", 5: "AR-low PRAD", 8: "AR-low PRAD",
                    12: "AR-low PRAD", 16: "AR-low PRAD",
                    4: "pre / early EMT", 6: "pre / early EMT",
                    17: "intermediate EMT / stem",
                    10: "NEPC ASCL1+", 13: "early NEPC ASCL1-", 7: "terminal NEPC ASCL1-",
                    1: "other NEPC ASCL1-", 3: "other NEPC ASCL1-", 9: "other NEPC ASCL1-",
                    14: "other NEPC ASCL1-"}
STATES = ["AR-high PRAD", "AR-low PRAD", "pre / early EMT", "intermediate EMT / stem",
          "NEPC ASCL1+", "early NEPC ASCL1-", "terminal NEPC ASCL1-", "other NEPC ASCL1-"]

MIN_CELLS, REJ_LO, REJ_HI, MIN_ACTIVE, MIN_AUROC_DEV = 300, 0.10, 0.90, 0.05, 0.10

PROGRAMMES = ["score__AUTHORS_canonical_annotation_AD", "score__AUTHORS_canonical_annotation_NE",
              "score__AUTHORS_canonical_annotation_EMT", "score__AUTHORS_canonical_annotation_Epithelial",
              "score__AUTHORS_canonical_annotation_Proliferation",
              "score__AUTHORS_Fig2D_program_panel_PRAD", "score__AUTHORS_Fig2D_program_panel_Neuroendocrine",
              "score__AUTHORS_Fig2D_program_panel_EMT", "score__AUTHORS_Fig2D_program_panel_Basal",
              "score__AUTHORS_Fig2D_program_panel_Luminal", "score__AUTHORS_Fig2D_program_panel_Ciliary",
              "score__AUTHORS_Fig2D_program_panel_Proliferation"]


def load():
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", low_memory=False)
    C["state"] = C.seurat_clusters.map(STATE_OF_CLUSTER)
    assert C.state.notna().all(), sorted(C.seurat_clusters[C.state.isna()].unique())
    fits = {k: json.loads((OT / u / "fit.json").read_text()) for k, u, _, _ in PAIRS}
    return C, fits


def verify(C, fits) -> pd.DataFrame:
    """Every claim the decomposition rests on, checked rather than assumed."""
    rows = []
    for k, _, ts, tt in PAIRS:
        for side, t in (("source", ts), ("target", tt)):
            m = C[f"retained__{k}__{side}"].notna()
            d = C[m]
            n = len(d)
            ma = d[f"mass_active__{k}__{side}"].to_numpy()
            mall = d[f"mass_all__{k}__{side}"].to_numpy()
            ret = d[f"retained__{k}__{side}"].astype(bool).to_numpy()
            rows.append({
                "pair": k, "side": side, "time": t, "cells": n,
                "sum_all_minus_total": mall.sum() - fits[k]["total_mass"],
                "sum_active_minus_active": ma.sum() - fits[k]["active_mass"],
                "min_active": ma.min(), "n_active_gt_all": int((ma > mall + 1e-15).sum()),
                "n_all_gt_nominal": int((mall > 1 / n + 1e-15).sum()),
                "max_active_of_rejected": float(ma[~ret].max()) if (~ret).any() else 0.0,
            })
    V = pd.DataFrame(rows)
    ok = (V.sum_all_minus_total.abs().max() < 1e-12 and V.sum_active_minus_active.abs().max() < 1e-12
          and V.min_active.min() >= 0 and V.n_active_gt_all.sum() == 0
          and V.n_all_gt_nominal.sum() == 0 and V.max_active_of_rejected.max() == 0.0)
    print(f"  mass accounting: {'PASS' if ok else 'FAIL'} on all {len(V)} fitted sides")
    print(f"    |sum(mass_all) - total_mass|      max {V.sum_all_minus_total.abs().max():.2e}")
    print(f"    |sum(mass_active) - active_mass|  max {V.sum_active_minus_active.abs().max():.2e}")
    print(f"    cells with mass_all > 1/n         {V.n_all_gt_nominal.sum()}  (the bound is checked, not assumed)")
    print(f"    rejected cells with mass_active>0 {int((V.max_active_of_rejected > 0).sum())}")
    assert ok
    return V


def auroc(x: np.ndarray, pos: np.ndarray) -> float:
    """Rank AUROC: P(score of a rejected cell > score of a retained cell), ties counted half."""
    if pos.sum() < 5 or (~pos).sum() < 5:
        return np.nan
    r = pd.Series(x).rank().to_numpy()
    n1, n0 = pos.sum(), (~pos).sum()
    return (r[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def assess(C, fits) -> pd.DataFrame:
    rows = []
    for k, _, ts, tt in PAIRS:
        am = fits[k]["active_mass"]
        for side, t in (("source", ts), ("target", tt)):
            col = f"retained__{k}__{side}"
            d = C[C[col].notna()]
            n = len(d)
            for state in STATES:
                g = d[d.state == state]
                if len(g) == 0:
                    rows.append({"pair": k, "side": side, "time": t, "state": state, "cells": 0,
                                 "side_cells": n, "pair_active_mass": am})
                    continue
                ret = g[col].astype(bool).to_numpy()
                ma = g[f"mass_active__{k}__{side}"].to_numpy()
                mall = g[f"mass_all__{k}__{side}"].to_numpy()
                nom = len(g) / n                       # the state's nominal mass on this side
                r = {"pair": k, "side": side, "time": t, "state": state, "cells": len(g), "side_cells": n,
                     "share_of_side": nom, "rejected": int((~ret).sum()),
                     "rejected_fraction": float((~ret).mean()),
                     "active": float(ma.sum()), "to_rejected": float((mall - ma).sum()),
                     "untransported": float(nom - mall.sum()),
                     "active_share_of_pair": float(ma.sum() / am) if am > 0 else np.nan,
                     "active_over_nominal": float(ma.sum() / nom),
                     "pair_active_mass": am}
                for p in PROGRAMMES:
                    r["auroc__" + p.split("_")[-1]] = auroc(g[p].to_numpy(), ~ret)
                rows.append(r)
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    a = ap.parse_args()
    out = RES / "figures" / "ltl331" / "assessment"
    out.mkdir(parents=True, exist_ok=True)

    C, fits = load()
    print(f"cells {len(C):,}  states {C.state.nunique()}  clusters {C.seurat_clusters.nunique()}")
    V = verify(C, fits)
    V.to_csv(out / "mass_accounting_check.tsv", sep="\t", index=False)

    A = assess(C, fits)
    A.to_csv(out / "state_candidates.tsv", sep="\t", index=False)

    au = [c for c in A.columns if c.startswith("auroc__")]
    A["auroc_best_dev"] = (A[au] - 0.5).abs().max(axis=1)
    A["auroc_best"] = A[au].apply(lambda r: (r - 0.5).abs().idxmax() if r.notna().any() else None, axis=1)

    A["C1"] = A.cells >= MIN_CELLS
    A["C2"] = A.rejected_fraction.between(REJ_LO, REJ_HI)
    A["C3"] = A.pair_active_mass >= MIN_ACTIVE
    A["C5"] = A.auroc_best_dev >= MIN_AUROC_DEV
    # C4: the same state and time point is fitted on both sides, i.e. it is a middle time point
    both = (A[A.cells > 0].groupby(["state", "time"]).side.nunique() == 2)
    A["C4"] = [bool(both.get((s, t), False)) for s, t in zip(A.state, A.time)]
    A["passes"] = A[["C1", "C2", "C3", "C4", "C5"]].all(axis=1)
    A.to_csv(out / "state_candidates_scored.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    cols = ["time", "state", "side", "pair", "cells", "rejected_fraction", "active", "active_share_of_pair",
            "pair_active_mass", "auroc_best_dev", "C1", "C2", "C3", "C4", "C5"]
    P = A[A.passes].sort_values(["cells"], ascending=False)
    print(f"\n{len(P)} of {len(A[A.cells > 0])} non-empty state x pair x side combinations pass C1-C5:\n")
    print(P[cols].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    print("\nwhy the others fail (non-empty only):")
    F = A[(A.cells > 0) & ~A.passes]
    for c in ("C1", "C2", "C3", "C4", "C5"):
        print(f"  fails {c}: {int((~F[c]).sum())}")

    print("\nevery state, pooled over the sides it is fitted on:")
    S = (A[A.cells > 0].groupby("state")
         .agg(sides=("cells", "size"), cells_max=("cells", "max"), cells_sum=("cells", "sum"),
              rej_min=("rejected_fraction", "min"), rej_max=("rejected_fraction", "max"),
              active_sum=("active", "sum"), passing=("passes", "sum")))
    print(S.reindex(STATES).to_string(float_format=lambda v: f"{v:.3f}"))
    print("\nwrote", out)


if __name__ == "__main__":
    main()

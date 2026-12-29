"""The two quantities the revised figure needs, computed and checked before anything is drawn.

1. FOCUSED TRANSPORT around the focal population: which 8-week states send retained -> retained mass into
   12-week AR-low PRAD, and which 16-week states receive it from them. Both the absolute mass and the
   conditional share are reported, because a share near 1 can sit on almost no mass.

   Read from each unit's `flows_seurat_clusters.tsv`, the retained x retained cluster x cluster mass the fit
   wrote, aggregated to the eight states. Checked against fit.json: the whole table sums to active_mass, and
   the focal row / column sums match the per-cell mass_active of the same cells.

2. DEPTH-ADJUSTED EFFECT SIZES for the molecular contrast. total counts reach AUROC 0.664 against the
   programmes' 0.59-0.61, and agreement of sign across depth quartiles does not show the confounding is
   gone. So each programme is also fitted in a logistic regression

       rejected ~ programme + log10(total_counts) + log10(detected_genes) + mito_fraction

   with every term standardised, and the programme's adjusted odds ratio per SD is reported beside its
   unadjusted one. Attenuation is reported as it comes out, including when it removes the association.
   A depth-matched comparison is run as well: rejected and retained cells matched 1:1 on log10 total counts
   within 0.05 dex, which answers the same question without a model.

Usage: python 30_ltl331_focal_stats.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RES = ROOT / "results" / "app_full_20261220"
AN = RES / "analysis" / "ltl331"
OT = RES / "ot" / "ltl331"
OUT = RES / "figures" / "ltl331" / "assessment"

UNITS = {"w8-12": "LTL331__w08_8wkCX_1__w12_12wkCX_2",
         "w12-16": "LTL331__w12_12wkCX_2__w16_16wkCX_1"}
STATE_OF_CLUSTER = {11: "AR-high PRAD", 15: "AR-high PRAD",
                    0: "AR-low PRAD", 2: "AR-low PRAD", 5: "AR-low PRAD", 8: "AR-low PRAD",
                    12: "AR-low PRAD", 16: "AR-low PRAD",
                    4: "pre / early EMT", 6: "pre / early EMT", 17: "intermediate EMT / stem",
                    10: "NEPC ASCL1+", 13: "early NEPC ASCL1-", 7: "terminal NEPC ASCL1-",
                    1: "other NEPC ASCL1-", 3: "other NEPC ASCL1-", 9: "other NEPC ASCL1-",
                    14: "other NEPC ASCL1-"}
STATES = ["AR-high PRAD", "AR-low PRAD", "pre / early EMT", "intermediate EMT / stem",
          "NEPC ASCL1+", "early NEPC ASCL1-", "terminal NEPC ASCL1-", "other NEPC ASCL1-"]
FOCAL = "AR-low PRAD"
PROG = {"AD": "score__AUTHORS_canonical_annotation_AD",
        "NE": "score__AUTHORS_canonical_annotation_NE",
        "EMT": "score__AUTHORS_canonical_annotation_EMT",
        "Epithelial": "score__AUTHORS_canonical_annotation_Epithelial",
        "Proliferation": "score__AUTHORS_canonical_annotation_Proliferation",
        "PRAD": "score__AUTHORS_Fig2D_program_panel_PRAD",
        "Neuroendocrine": "score__AUTHORS_Fig2D_program_panel_Neuroendocrine",
        "Luminal": "score__AUTHORS_Fig2D_program_panel_Luminal"}
GENES = ["AR", "NKX3-1", "FOLH1", "KLK3", "TMPRSS2", "FKBP5", "CHGA", "SYP", "ASCL1", "INSM1", "NCAM1"]


def auroc(x, pos):
    pos = np.asarray(pos, bool)
    if pos.sum() < 5 or (~pos).sum() < 5:
        return np.nan
    r = pd.Series(np.asarray(x)).rank().to_numpy()
    n1, n0 = pos.sum(), (~pos).sum()
    return (r[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def state_flow(k):
    f = pd.read_csv(OT / UNITS[k] / "flows_seurat_clusters.tsv", sep="\t")
    f = f[f.support == "active"].copy()          # the retained x retained block, as the fit wrote it
    f["s"] = f.source_group.astype(int).map(STATE_OF_CLUSTER)
    f["t"] = f.target_group.astype(int).map(STATE_OF_CLUSTER)
    M = f.pivot_table(index="s", columns="t", values="mass", aggfunc="sum")
    return M.reindex(index=STATES, columns=STATES).fillna(0.0)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    C = pd.read_csv(AN / "cells.tsv.gz", sep="\t", low_memory=False)
    C["state"] = C.seurat_clusters.map(STATE_OF_CLUSTER)
    fits = {k: json.loads((OT / u / "fit.json").read_text()) for k, u in UNITS.items()}

    print("1. FOCUSED TRANSPORT")
    rows = []
    for k in UNITS:
        M = state_flow(k)
        tot = M.to_numpy().sum()
        assert abs(tot - fits[k]["active_mass"]) < 1e-9, (k, tot, fits[k]["active_mass"])
        print(f"   {k}: the state table sums to {tot:.6f}, fit.json active_mass {fits[k]['active_mass']:.6f}")
    Min = state_flow("w8-12")[FOCAL]                 # 8 wk states -> 12 wk AR-low PRAD
    Mout = state_flow("w12-16").loc[FOCAL]           # 12 wk AR-low PRAD -> 16 wk states
    # the same mass, counted per cell on the focal side, as an independent check
    g = C[(C.time == "w12") & (C.state == FOCAL)]
    chk_in = g["mass_active__w8-12__target"].sum()
    chk_out = g["mass_active__w12-16__source"].sum()
    print(f"   into 12 wk {FOCAL}:  column sum {Min.sum():.6f}  vs per-cell {chk_in:.6f}")
    print(f"   out of 12 wk {FOCAL}: row sum    {Mout.sum():.6f}  vs per-cell {chk_out:.6f}")
    assert abs(Min.sum() - chk_in) < 1e-9 and abs(Mout.sum() - chk_out) < 1e-9
    T = pd.DataFrame({"incoming_from_8wk": Min, "outgoing_to_16wk": Mout})
    T["incoming_share"] = T.incoming_from_8wk / T.incoming_from_8wk.sum()
    T["outgoing_share"] = T.outgoing_to_16wk / T.outgoing_to_16wk.sum()
    T.to_csv(OUT / "focal_transport.tsv", sep="\t")
    print(T.to_string(float_format=lambda v: f"{v:.5f}"))

    print("\n   per-state mass accounting for the two focal pairs")
    acc = []
    for k, side, t in (("w8-12", "source", "w08"), ("w8-12", "target", "w12"),
                       ("w12-16", "source", "w12"), ("w12-16", "target", "w16")):
        col = f"retained__{k}__{side}"
        d = C[C[col].notna()]
        n = len(d)
        for s_ in STATES:
            q = d[d.state == s_]
            if not len(q):
                continue
            a_ = q[f"mass_active__{k}__{side}"].sum()
            al = q[f"mass_all__{k}__{side}"].sum()
            acc.append({"pair": k, "side": side, "time": t, "state": s_, "cells": len(q),
                        "nominal": len(q) / n, "active": a_, "to_rejected": al - a_,
                        "untransported": len(q) / n - al,
                        "rejected_fraction": 1 - q[col].astype(bool).mean()})
    A = pd.DataFrame(acc)
    A.to_csv(OUT / "focal_pair_mass_by_state.tsv", sep="\t", index=False)
    print(A[A.cells >= 30].to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    print("\n2. DEPTH-ADJUSTED EFFECT SIZES, 12 wk AR-low PRAD as the source of 12->16")
    g = C[(C.time == "w12") & (C.state == FOCAL)].copy()
    y = (~g["retained__w12-16__source"].astype(bool)).astype(int).to_numpy()
    cov = pd.DataFrame({"log_counts": np.log10(g.total_counts.to_numpy()),
                        "log_genes": np.log10(g.detected_genes.to_numpy()),
                        "mito": g.mito_fraction.to_numpy()})
    cov = (cov - cov.mean()) / cov.std()
    out = []
    for name, col in list(PROG.items()) + [(f"gene {x}", f"expr__{x}") for x in GENES]:
        v = g[col].to_numpy().astype(float)
        if v.std() == 0:
            out.append({"term": name, "auroc": np.nan, "or_raw": np.nan, "or_adj": np.nan,
                        "note": "no variance at this collection"})
            continue
        z = (v - v.mean()) / v.std()
        m0 = sm.Logit(y, sm.add_constant(pd.DataFrame({"z": z}))).fit(disp=0)
        X = sm.add_constant(pd.concat([pd.Series(z, name="z", index=cov.index), cov], axis=1))
        m1 = sm.Logit(y, X).fit(disp=0)
        ci = m1.conf_int().loc["z"]
        out.append({"term": name, "auroc": auroc(v, y.astype(bool)),
                    "or_raw": float(np.exp(m0.params["z"])),
                    "or_adj": float(np.exp(m1.params["z"])),
                    "or_adj_lo": float(np.exp(ci[0])), "or_adj_hi": float(np.exp(ci[1])),
                    "p_adj": float(m1.pvalues["z"]),
                    "attenuation": float(1 - abs(np.log(np.exp(m1.params["z"])))
                                         / max(abs(np.log(np.exp(m0.params["z"]))), 1e-9))})
    D = pd.DataFrame(out)
    D["sign_kept"] = np.sign(np.log(D.or_raw)) == np.sign(np.log(D.or_adj))
    D.to_csv(OUT / "focal_adjusted_effects.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(D.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    print("\n   depth-matched check: rejected and retained matched 1:1 on log10 counts within 0.05 dex")
    lc = np.log10(g.total_counts.to_numpy())
    rej_i = np.where(y == 1)[0]
    ret_i = np.where(y == 0)[0]
    order = np.argsort(lc[ret_i])
    ret_sorted, ret_lc = ret_i[order], lc[ret_i][order]
    used = np.zeros(len(ret_sorted), bool)
    pairs = []
    for i in rej_i:
        j = np.searchsorted(ret_lc, lc[i])
        for jj in sorted(range(max(0, j - 40), min(len(ret_sorted), j + 40)),
                         key=lambda q: abs(ret_lc[q] - lc[i])):
            if not used[jj] and abs(ret_lc[jj] - lc[i]) <= 0.05:
                used[jj] = True
                pairs.append((i, ret_sorted[jj]))
                break
    pi = np.array([p[0] for p in pairs]); pj = np.array([p[1] for p in pairs])
    print(f"   matched {len(pairs):,} pairs of {len(rej_i):,} rejected and {len(ret_i):,} retained")
    print(f"   depth AUROC after matching: {auroc(np.r_[lc[pi], lc[pj]], np.r_[np.ones(len(pi), bool), np.zeros(len(pj), bool)]):.3f}")
    mm = []
    for name, col in list(PROG.items()) + [(f"gene {x}", f"expr__{x}") for x in GENES]:
        v = g[col].to_numpy().astype(float)
        mm.append({"term": name, "auroc_all": auroc(v, y.astype(bool)),
                   "auroc_matched": auroc(np.r_[v[pi], v[pj]],
                                          np.r_[np.ones(len(pi), bool), np.zeros(len(pj), bool)])})
    M2 = pd.DataFrame(mm)
    M2.to_csv(OUT / "focal_depth_matched.tsv", sep="\t", index=False)
    print(M2.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print("\nwrote", OUT)


if __name__ == "__main__":
    main()

"""Answer tables for the four biology questions of the Franca et al. 2024 HGSOC PDX application, aggregated from the
pipeline's own outputs. No new metric is defined here: every number is a count, a mean of a scanpy score_genes score,
a ConfidenceOT gate, a transported-mass share from 02_ot.py, a Wilcoxon or DESeq2 statistic, or a gseapy NES.

    python -I 12_franca_pdx_biology.py --analysis <analysis dir> --ot <ot/franca_pdx> --out <tables dir>

  q1_dose_states      per condition: cells, the fraction in the authors' G1 set, and the authors' cluster
                      composition; then, per fitted pair and side, the rejected fraction overall and within each
                      authors' cluster. "Rejected fraction" is cells with ConfidenceOT gate false / cells on that side.
  q2_kept_states      the authors'-cluster to authors'-cluster transported mass of each pair, read from
                      02_ot.py's flows_author_cluster.tsv (support "active" = retained x retained, and "all"),
                      with the share of each source group's mass. This is the coupling, not a correlation.
  q3_sox17_cd44       per condition, per authors' cluster and per gate: mean log CP10k SOX17 and CD44, and the
                      fraction of cells in the CD44 top quartile and SOX17 bottom quartile. The quartiles are taken
                      over all cells of the experiment and the cut is stated with every number it produces.
  q4_programmes       per condition and per gate: the mean score of the authors' modules A-F, of their PDX cluster
                      marker sets and of the hallmark sets; and the hallmark GSEA of rejected versus retained.

Written to <out>/franca_<exp>_<table>.tsv, plus franca_biology_index.json recording what each column is.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

EXPS = {
    "per": dict(ds="franca_per", order=["per_V", "per_D1", "per_D2", "per_D3", "per_D4"], clusters=list("01234"),
                pairs={"V-D1": "FrancaPDX_per_V_to_D1", "V-D2": "FrancaPDX_per_V_to_D2",
                       "V-D3": "FrancaPDX_per_V_to_D3", "V-D4": "FrancaPDX_per_V_to_D4",
                       "D1-D2": "FrancaPDX_per_D1_to_D2", "D2-D3": "FrancaPDX_per_D2_to_D3",
                       "D3-D4": "FrancaPDX_per_D3_to_D4"}),
    "res": dict(ds="franca_res", order=["res_V", "res_R1", "res_R3V", "res_R3"], clusters=list("56789"),
                pairs={"V-R1": "FrancaPDX_res_V_to_R1", "V-R3": "FrancaPDX_res_V_to_R3",
                       "R1-R3": "FrancaPDX_res_R1_to_R3", "R3V-R3": "FrancaPDX_res_R3V_to_R3"}),
}


def tobool(x):
    return pd.Series(x).astype(str).str.lower().isin(["true", "1", "1.0"]).to_numpy()


def gate_series(C, pair, side):
    c = f"retained__{pair}__{side}"
    if c not in C:
        return np.full(len(C), np.nan)
    v = C[c]
    out = np.full(len(C), np.nan)
    m = (v.notna() & (v.astype(str).str.lower() != "")).to_numpy()
    out[m] = tobool(v[m]).astype(float)
    return out


def q1(C, e):
    rows = []
    for t in e["order"]:
        m = (C.time == t).to_numpy()
        r = {"condition": t, "cells": int(m.sum()), "fraction_in_authors_G1_set": float(C.is_g1[m].mean())}
        for cl in e["clusters"] + ["non_G1"]:
            r[f"fraction_cluster_{cl}"] = float((C.author_cluster[m] == cl).mean())
        rows.append(r)
    comp = pd.DataFrame(rows)
    rows = []
    for key in e["pairs"]:
        for side in ("source", "target"):
            g = gate_series(C, key, side)
            m = ~np.isnan(g)
            if not m.any():
                continue
            r = {"pair": key, "side": side, "condition": C.time[m].iloc[0], "cells": int(m.sum()),
                 "rejected_fraction": float(1 - g[m].mean()),
                 "rejected_fraction_authors_G1_cells": float(1 - g[m & C.is_g1.to_numpy()].mean())
                 if (m & C.is_g1.to_numpy()).any() else np.nan,
                 "rejected_fraction_non_G1_cells": float(1 - g[m & ~C.is_g1.to_numpy()].mean())
                 if (m & ~C.is_g1.to_numpy()).any() else np.nan}
            for cl in e["clusters"] + ["non_G1"]:
                sel = m & (C.author_cluster == cl).to_numpy()
                r[f"cells_cluster_{cl}"] = int(sel.sum())
                r[f"rejected_fraction_cluster_{cl}"] = float(1 - g[sel].mean()) if sel.any() else np.nan
            rows.append(r)
    return comp, pd.DataFrame(rows)


def q2(ot: Path, e):
    out = []
    for key, unit in e["pairs"].items():
        f = ot / unit / "flows_author_cluster.tsv"
        if not f.exists():
            out.append(pd.DataFrame([{"pair": key, "unit": unit, "note": "flows_author_cluster.tsv not written"}]))
            continue
        d = pd.read_csv(f, sep="\t")
        d.insert(0, "pair", key); d.insert(1, "unit", unit)
        out.append(d)
    return pd.concat(out, ignore_index=True)


def q3(C, e):
    cols = {g: f"expr__{g}" for g in ("SOX17", "CD44")}
    missing = [g for g, c in cols.items() if c not in C]
    if missing:
        return pd.DataFrame([{"note": f"not in the matrix: {missing}"}]), {}
    hi = C[cols["CD44"]].quantile(0.75); lo = C[cols["SOX17"]].quantile(0.25)
    flag = (C[cols["CD44"]] > hi) & (C[cols["SOX17"]] < lo)
    rows = []
    for t in e["order"]:
        mt = (C.time == t).to_numpy()
        for cl in ["all"] + e["clusters"] + ["non_G1"]:
            mc = mt if cl == "all" else (mt & (C.author_cluster == cl).to_numpy())
            for key, side_gate in [("all cells", None)] + [(f"{k}:{s}", (k, s)) for k in e["pairs"]
                                                           for s in ("source", "target")]:
                if side_gate is None:
                    sels = [("all", mc)]
                else:
                    g = gate_series(C, *side_gate)
                    if np.isnan(g[mt]).all():
                        continue
                    sels = [("retained", mc & (g > 0.5)), ("rejected", mc & (g <= 0.5))]
                for st, sel in sels:
                    if sel.sum() == 0:
                        continue
                    rows.append({"condition": t, "cluster": cl, "group": key, "gate": st, "cells": int(sel.sum()),
                                 "mean_SOX17_log_cp10k": float(C.loc[sel, cols["SOX17"]].mean()),
                                 "mean_CD44_log_cp10k": float(C.loc[sel, cols["CD44"]].mean()),
                                 "fraction_CD44hi_SOX17lo": float(flag[sel].mean())})
    return pd.DataFrame(rows), {"CD44_upper_quartile_log_cp10k": float(hi),
                                "SOX17_lower_quartile_log_cp10k": float(lo),
                                "quartiles_taken_over": "all cells of the experiment"}


def q4(C, e):
    sets = [c for c in C.columns if c.startswith("score__") and not c.endswith(("__source", "__target"))]
    rows = []
    for t in e["order"]:
        mt = (C.time == t).to_numpy()
        for key, sg in [("all cells", None)] + [(f"{k}:{s}", (k, s)) for k in e["pairs"]
                                                for s in ("source", "target")]:
            if sg is None:
                sels = [("all", mt)]
            else:
                g = gate_series(C, *sg)
                if np.isnan(g[mt]).all():
                    continue
                sels = [("retained", mt & (g > 0.5)), ("rejected", mt & (g <= 0.5))]
            for st, sel in sels:
                if sel.sum() == 0:
                    continue
                r = {"condition": t, "group": key, "gate": st, "cells": int(sel.sum())}
                for s_ in sets:
                    r[s_.replace("score__", "mean_score__")] = float(C.loc[sel, s_].mean())
                rows.append(r)
    return pd.DataFrame(rows)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--analysis", type=Path, required=True)
    p.add_argument("--ot", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    idx = {"metrics": {
        "rejected_fraction": "cells whose ConfidenceOT M4-E gate is false, over the cells on that side of that pair",
        "fraction_in_authors_G1_set": "cells present in the deposited metadata_g1 table, over the cells of the "
                                      "condition; the authors' file is Seurat CellCycleScoring Phase == G1",
        "transported mass": "02_ot.py group reductions of the fitted coupling; support active = retained x retained",
        "mean score": "scanpy tl.score_genes on log1p CP10k, ctrl_size 50, n_bins 25, random_state 0, averaged "
                      "over the cells of the group",
        "NES / FDR": "gseapy prerank, 1,000 permutations, seed 0, set size 15-500, ranked by the Wilcoxon z of "
                     "rejected versus retained"}}
    for key, e in EXPS.items():
        C = pd.read_csv(a.analysis / e["ds"] / "cells.tsv.gz", sep="\t", low_memory=False)
        C["time"] = C["time"].astype(str)
        C["author_cluster"] = C["author_cluster"].fillna("non_G1").astype(str).replace({"nan": "non_G1", "": "non_G1"})
        C["is_g1"] = pd.Series(tobool(C["is_g1"]))
        comp, rej = q1(C, e)
        # the two independent routes to the same quantity must agree: the cells absent from the authors' G1 table
        # and the cells whose authors' cluster is "non_G1" are the same cells
        chk = float((comp.fraction_cluster_non_G1 - (1 - comp.fraction_in_authors_G1_set)).abs().max())
        comp["g1_label_consistency_abs_difference"] = (
            comp.fraction_cluster_non_G1 - (1 - comp.fraction_in_authors_G1_set)).abs()
        comp.to_csv(a.out / f"franca_{key}_q1_composition.tsv", sep="\t", index=False)
        rej.to_csv(a.out / f"franca_{key}_q1_rejected_by_cluster.tsv", sep="\t", index=False)
        q2(a.ot, e).to_csv(a.out / f"franca_{key}_q2_cluster_flows.tsv", sep="\t", index=False)
        t3, cut = q3(C, e)
        t3.to_csv(a.out / f"franca_{key}_q3_sox17_cd44.tsv", sep="\t", index=False)
        q4(C, e).to_csv(a.out / f"franca_{key}_q4_programme_scores.tsv", sep="\t", index=False)
        gp = a.analysis / e["ds"] / "gsea_hallmark.tsv.gz"
        if gp.exists():
            G = pd.read_csv(gp, sep="\t", low_memory=False)
            G.to_csv(a.out / f"franca_{key}_q4_gsea_hallmark.tsv.gz", sep="\t", index=False)
            idx[f"{key}_gsea_rows"] = int(len(G))
        idx[key] = {"cells": int(len(C)), "conditions": e["order"], "quartile_cuts_q3": cut,
                    "g1_label_consistency_max_abs_difference": chk,
                    "cells_table": str(a.analysis / e["ds"] / "cells.tsv.gz")}
        print(key, "composition")
        print(comp.to_string(index=False))
        print(key, "rejected fraction per pair and side")
        print(rej[["pair", "side", "condition", "cells", "rejected_fraction",
                   "rejected_fraction_authors_G1_cells", "rejected_fraction_non_G1_cells"]].to_string(index=False))
    (a.out / "franca_biology_index.json").write_text(json.dumps(idx, indent=1, default=float))


if __name__ == "__main__":
    main()

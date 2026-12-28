"""LTL331 (GSE297328): check the authors' cluster -> state map and every composition claim of the paper against the
data we actually fit, before any figure is drawn. Reads the rerun tables only; fits nothing, changes nothing.

    python -I 22_ltl331_annotation_check.py --analysis <results/app_full_20261220/analysis/ltl331> --out <dir>

Source of the state map
-----------------------
The Genome Medicine article (Sar et al. 2026, doi 10.1186/s13073-026-01806-8) was unreachable while this was written
(Springer returned 503 for the article, the BMC mirror, the DOI resolver and every supplementary URL; PubMed, PMC and
Europe PMC hold no record of the DOI). The map below is taken from the matching preprint, Sar et al.,
bioRxiv 2025.04.25.650369v2, posted 2025-04-29, whose dataset is the same one deposited as GSE297328: 51,726 cells,
8 time points, 18 clusters. Every group below is a verbatim list from that preprint's Results, quoted in STATE_MAP:
the published version may have changed it, so each figure that uses a state name carries the preprint as its source
until the article can be read again.

What is checked
---------------
Every statement the preprint makes about composition that can be recomputed from the deposited cluster labels. Each
row of PAPER_CLAIMS_CHECK.tsv carries the claim, the paper's value, our value and whether they agree; nothing is
rounded away and no claim is dropped for disagreeing.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

# Sar et al., bioRxiv 2025.04.25.650369v2. Verbatim sources, Results:
#  AR-high  "(1) ARhigh PRAD clusters (11 and 15): Dominated the preCX tumor (80%)"
#  AR-low   "(2) ARlow PRAD clusters (0, 2, 4, 5, 6, 8, 12, and 16)"
#  interm.  "(3) Intermediate cluster (17): Emerged at 8-12 weeks postCX."
#  NEPC     "(4) NEPC clusters (1, 3, 7, 9, 10, 13, and 14): Absent in the preCX tumor"
STATE_MAP = {
    11: "AR-high PRAD", 15: "AR-high PRAD",
    0: "AR-low PRAD", 2: "AR-low PRAD", 5: "AR-low PRAD", 8: "AR-low PRAD",
    12: "AR-low PRAD", 16: "AR-low PRAD",
    4: "pre / early EMT", 6: "pre / early EMT",
    17: "intermediate EMT / stem",
    10: "NEPC ASCL1+", 13: "early NEPC ASCL1-", 7: "terminal NEPC ASCL1-",
    1: "other NEPC ASCL1-", 3: "other NEPC ASCL1-", 9: "other NEPC ASCL1-", 14: "other NEPC ASCL1-",
}
STATE_ORDER = ["AR-high PRAD", "AR-low PRAD", "pre / early EMT", "intermediate EMT / stem",
               "NEPC ASCL1+", "early NEPC ASCL1-", "terminal NEPC ASCL1-", "other NEPC ASCL1-"]
# The paper's own three-way split, which its composition claims are phrased in. The eight states above are a
# refinement of it, not a different partition.
COARSE = {"AR-high PRAD": "PRAD", "AR-low PRAD": "PRAD", "pre / early EMT": "PRAD",
          "intermediate EMT / stem": "intermediate", "NEPC ASCL1+": "NEPC", "early NEPC ASCL1-": "NEPC",
          "terminal NEPC ASCL1-": "NEPC", "other NEPC ASCL1-": "NEPC"}
# Where this map differs from the one this project used before 2026-12-28, and the sentence that decides it:
DIFFERENCES = {
    "cluster 4": "was AR-low PRAD; the preprint's pseudotime section reads 'positioned PRAD clusters 4 and 6 as "
                 "pre or early EMT states', so 4 joins 6 as pre / early EMT",
    "clusters 1 and 9": "were called terminal NEPC with 7; the preprint reads 'four terminal states ... in "
                        "clusters 11, 0, 6, 8, and one terminal state in NEPC cluster 7', so only 7 is terminal "
                        "and 1, 9 join 3 and 14 as other ASCL1-negative NEPC",
}

# Sub-labels inside those groups, each with the sentence it comes from. These are annotations of single clusters, not
# a second partition: every cluster keeps its state above.
CLUSTER_NOTE = {
    10: "ASCL1-positive NEPC (GEP6; 'cluster 10 appearing earlier at 8-12 weeks postCX')",
    13: "ASCL1-negative, early NEPC ('its relatively low NE gene signature score ... represents an early NEPC state')",
    7: "sole terminal state of the CellRank2 analysis ('cluster 7 was identified as the sole terminal state')",
    17: "EMT / stem-like transition point of the PAGA trajectory",
    6: "ciliogenesis PRAD (GEP7); pre/early EMT with cluster 4",
    4: "pre/early EMT PRAD",
    3: "proliferative NEPC (GEP5, with cluster 8)",
    8: "proliferative PRAD (GEP5, with cluster 3)",
    11: "preCx-dominant AR-high (63% of preCx)",
    15: "preCx AR-high (15% of preCx)",
}

# Seven gene expression programs, Table 1 of the preprint, copied. Clusters 2 and 17 appear in no GEP; that is how the
# table reads and it is recorded, not patched.
GEPS = {
    "GEP1 NEPC ASCL1-negative": [7, 9, 1, 13, 14, 3],
    "GEP2 PRAD": [0, 16],
    "GEP3 PRAD": [4, 5],
    "GEP4 PRAD AR-high, preCx": [11, 12, 15],
    "GEP5 Proliferative": [3, 8],
    "GEP6 NEPC ASCL1-positive": [10],
    "GEP7 PRAD ciliogenesis": [6],
}

TIMES = ["w00", "w02", "w04", "w08", "w12", "w16", "w20R", "w22R"]
TLAB = {"w00": "preCx", "w02": "2 wk", "w04": "4 wk", "w08": "8 wk", "w12": "12 wk",
        "w16": "16 wk", "w20R": "20 wk (R)", "w22R": "22 wk (R)"}

# The claims, each as (id, text, paper value, how to compute). Written before the values were looked at.
DOMINANT_PAPER = {"w00": 11, "w02": 2, "w04": 2, "w08": 0, "w12": 0, "w16": 4, "w20R": 10, "w22R": 1}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--analysis", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    C = pd.read_csv(a.analysis / "cells.tsv.gz", sep="\t", usecols=["cell_id", "time", "seurat_clusters"])
    C["state"] = C.seurat_clusters.map(STATE_MAP)
    if C.state.isna().any():
        raise SystemExit(f"clusters with no state: {sorted(C.loc[C.state.isna(), 'seurat_clusters'].unique())}")

    ct = pd.crosstab(C.time, C.seurat_clusters).reindex(TIMES).fillna(0).astype(int)
    ct.to_csv(a.out / "cluster_by_time_counts.tsv", sep="\t")
    frac = ct.div(ct.sum(1), axis=0)
    frac.round(5).to_csv(a.out / "cluster_by_time_fraction.tsv", sep="\t")
    stt = pd.crosstab(C.time, C.state).reindex(TIMES).reindex(columns=STATE_ORDER).fillna(0).astype(int)
    stt.to_csv(a.out / "state_by_time_counts.tsv", sep="\t")
    stt.div(stt.sum(1), axis=0).round(5).to_csv(a.out / "state_by_time_fraction.tsv", sep="\t")

    rows = []

    def claim(cid, text, paper, ours, ok):
        # ok is None where the claim is a range or a listing that this script reports without judging it;
        # None must stay None, or an unjudged row would read as a disagreement.
        rows.append({"claim": cid, "statement_in_preprint": text, "preprint_value": paper,
                     "value_recomputed_here": ours, "agrees": None if ok is None else bool(ok)})

    claim("cells", "51,726 high-quality single-cell transcriptomes", 51726, int(len(C)), len(C) == 51726)
    claim("clusters", "18 clusters", 18, int(C.seurat_clusters.nunique()), C.seurat_clusters.nunique() == 18)
    claim("timepoints", "eight time points", 8, int(C.time.nunique()), C.time.nunique() == 8)
    nprad = sum(COARSE[v] == "PRAD" for v in STATE_MAP.values())
    nnepc = sum(COARSE[v] == "NEPC" for v in STATE_MAP.values())
    claim("n_prad", "10 clusters characterized by varying degrees of AR", 10, nprad, nprad == 10)
    claim("n_nepc", "seven clusters predominantly neuroendocrine", 7, nnepc, nnepc == 7)

    pre = frac.loc["w00"]
    claim("preCx_c11", "Clusters 11 and 15 ... comprising 63% ... of the preCx tumor", 0.63,
          round(float(pre[11]), 4), abs(pre[11] - 0.63) < 0.01)
    claim("preCx_c15", "... and 15%, respectively", 0.15, round(float(pre[15]), 4), abs(pre[15] - 0.15) < 0.01)
    claim("preCx_arhigh80", "ARhigh PRAD clusters (11 and 15): Dominated the preCX tumor (80%)", 0.80,
          round(float(pre[11] + pre[15]), 4), abs(pre[11] + pre[15] - 0.80) < 0.02)
    present_pre = sorted(int(c) for c in ct.columns if ct.loc["w00", c] > 0)
    prad_pre = [c for c in present_pre if COARSE[STATE_MAP[c]] == "PRAD"]
    claim("preCx_8of10", "eight out of ten PRAD clusters present (preCx)", 8, len(prad_pre), len(prad_pre) == 8)
    claim("preCx_minor", "the remaining six clusters (0, 2, 4, 6, 8, and 12) contributed minor fractions "
                         "(ranging from 0.4% to 13%)", "0.4%-13%",
          "%.1f%%-%.1f%%" % (100 * min(pre[c] for c in (0, 2, 4, 6, 8, 12)),
                             100 * max(pre[c] for c in (0, 2, 4, 6, 8, 12))), None)
    nepc_pre = int(sum(ct.loc["w00", c] for c in ct.columns if COARSE[STATE_MAP[int(c)]] == "NEPC"))
    claim("preCx_no_nepc", "NEPC-specific clusters were absent in the preCx tumor", 0, nepc_pre, nepc_pre == 0)
    claim("wk2_no_arhigh", "ARhigh clusters ... were undetectable two weeks postCx", 0,
          int(ct.loc["w02", 11] + ct.loc["w02", 15]), int(ct.loc["w02", 11] + ct.loc["w02", 15]) == 0)

    c17 = ct[17]
    claim("c17_emergence", "Intermediate cluster (17): Emerged at 8-12 weeks postCX",
          "first non-zero at 8-12 wk", ", ".join(f"{TLAB[t]}={int(c17[t])}" for t in TIMES),
          c17["w00"] == 0 and c17["w02"] == 0 and c17["w04"] == 0 and c17["w08"] > 0)
    c10 = ct[10]
    claim("c10_early", "cluster 10 appearing earlier at 8-12 weeks postCX",
          "non-zero by 8-12 wk", ", ".join(f"{TLAB[t]}={int(c10[t])}" for t in TIMES), c10["w08"] > 0)

    dom = {t: int(frac.loc[t].idxmax()) for t in TIMES}
    for t in TIMES:
        claim(f"dominant_{t}", f"dominant cluster at {TLAB[t]}", DOMINANT_PAPER[t],
              f"{dom[t]} ({100 * frac.loc[t].max():.1f}%)", dom[t] == DOMINANT_PAPER[t])
    big = [t for t in TIMES if frac.loc[t].max() >= 0.50]
    claim("dominant_50pct", "only one became dominant at any given time, constituting 50% or more of the tumor",
          "all 8 time points >= 50%", ", ".join(f"{TLAB[t]}={100 * frac.loc[t].max():.1f}%" for t in TIMES),
          len(big) == 8)

    P = pd.DataFrame(rows)
    P.to_csv(a.out / "PAPER_CLAIMS_CHECK.tsv", sep="\t", index=False)

    M = pd.DataFrame({"cluster": sorted(STATE_MAP), })
    M["state"] = M.cluster.map(STATE_MAP)
    M["cells"] = M.cluster.map(C.seurat_clusters.value_counts())
    M["gep"] = M.cluster.map({c: g for g, cs in GEPS.items() for c in cs}).fillna("none (Table 1 lists no GEP)")
    M["note_from_preprint"] = M.cluster.map(CLUSTER_NOTE).fillna("")
    M["first_time_point_present"] = M.cluster.map({c: next((TLAB[t] for t in TIMES if ct.loc[t, c] > 0), "never")
                                                   for c in ct.columns})
    M["peak_time_point"] = M.cluster.map({c: TLAB[frac[c].idxmax()] for c in frac.columns})
    # One internal inconsistency of the preprint, recorded rather than resolved: the Results text lists cluster 12
    # among the ARlow PRAD clusters, while Table 1 places it in GEP4, "PRAD ARhigh clusters from preCX tumor:
    # 11, 12, 15". This script follows the Results text for the state and keeps the Table 1 GEP beside it.
    M["coarse_group"] = M.state.map(COARSE)
    M["conflict_between_results_text_and_table1"] = [
        "Results text: ARlow PRAD; Table 1 GEP4: PRAD ARhigh preCx" if c == 12 else "" for c in M.cluster]
    M.to_csv(a.out / "STATE_MAP.tsv", sep="\t", index=False)

    n_ok = int(P.agrees.sum()); n_test = int(P.agrees.notna().sum())
    json.dump({"source_of_state_map": "Sar et al., bioRxiv 2025.04.25.650369v2 (2025-04-29); the Genome Medicine "
                                      "version was unreachable (Springer 503) and is not assumed to be identical",
               "cells": int(len(C)), "clusters": int(C.seurat_clusters.nunique()),
               "time_points": int(C.time.nunique()),
               "claims_checked": n_test, "claims_agreeing": n_ok,
               "claims_disagreeing": [r["claim"] for r in rows if r["agrees"] is False],
               "claims_reported_without_a_pass_fail": [r["claim"] for r in rows if r["agrees"] is None],
               "clusters_in_no_gep": sorted(set(STATE_MAP) - {c for cs in GEPS.values() for c in cs}),
               "states": STATE_ORDER,
               "changed_from_the_project_s_earlier_map": DIFFERENCES,
               "qc_applied_here": "none; the deposited matrix is the authors' QC-passed set and every cell is used"},
              open(a.out / "annotation_check.json", "w"), indent=1)
    print(P.to_string(index=False))
    print()
    print(M.to_string(index=False))
    print()
    print(f"claims with a pass/fail: {n_ok}/{n_test} agree")


if __name__ == "__main__":
    main()

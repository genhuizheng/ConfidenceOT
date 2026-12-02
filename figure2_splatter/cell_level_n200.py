"""Cell-level matching at N = 200 for the gate-free solvers (Figure 2 panel e, right): the only size where their per-cell
couplings were kept. Read-only.

    python figure2_splatter/cell_level_n200.py

Couplings: results/ot_depth_benchmark_20261117/splatter/couplings_s1_INVALID_pairid_collision/, levels L0_matched and
L1_depth only. That folder is marked invalid because L2-L5 / A4 / A5 shared L2's pair_id and overwrote each other; the
L0 and L1 files carry their own pair_id and were checked against METRICS_s1.tsv (correct_mass equal to 5 decimals for
every solver checked). Cost C1, replicates 1-8, cases all_shared / population_lost / population_emerged, solvers exact
BOT (emd), BOT (sinkhorn), UOT, partial OT and ConfidenceOT-UOT (confidenceot; ConfidenceOT-BOT couplings were not kept
at N = 200). Gates of ConfidenceOT-UOT from GATES_s1.tsv.gz. Groups from the conditions' source / target h5ad.

Per fit and query side (the side holding the unmatched population; source for all_shared), same definitions as
tacc/score_cell_level_cot.py: top-1 partner population of each query cell over the other side's retained cells (all
cells for gate-free solvers); assigned = retained by the gate and with a non-zero coupling row (every cell for exact BOT, BOT and UOT;
UOT mass loss is not a rejection; partial OT leaves rows exactly zero, which are unassigned); TP / FP / FN, precision, recall and F1 of the cell-level population correspondence; coverage = assigned
cells / cells; mass_correct = same-group share of the assigned rows' mass over the other side's retained cells.
Writes figure2_splatter/data/e_cell_level_n200.tsv.
"""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CPL = ROOT / "results/ot_depth_benchmark_20261117/splatter/couplings_s1_INVALID_pairid_collision"
GATES = ROOT / "results/ot_depth_benchmark_20261117/splatter/GATES_s1.tsv.gz"
COND = ROOT / "results/splatter_local_20261103/conditions"
OUT = Path(__file__).resolve().parent / "data"
SOLV = {"emd": "Exact BOT", "sinkhorn": "BOT (entropic)", "uot": "UOT (entropic)", "partial": "Partial OT (m 0.8)",
        "confidenceot": "ConfidenceOT-UOT"}
QSIDE = {"all_shared": "source", "population_lost": "source", "population_emerged": "target"}


def score(P, ret_q, ret_o, gq, go, unm):
    cols = np.where(ret_o)[0]
    B = P[:, cols]
    # a cell whose coupling row is exactly zero over the other side's retained cells has no partner (partial OT leaves
    # 20% of the cells untransported); it is unassigned. Soft mass loss (UOT) is not: its rows are never zero.
    ret_q = ret_q & (B.sum(1) > 0)
    top1 = go[cols][B.argmax(1)] == gq if cols.size else np.zeros(len(gq), bool)
    same = gq[:, None] == go[None, cols]
    sh = ~unm
    tp = int((ret_q & top1 & sh).sum()); fp = int((ret_q & ~(top1 & sh)).sum()); nsh = int(sh.sum())
    prec = tp / (tp + fp) if tp + fp else np.nan
    rec = tp / nsh if nsh else np.nan
    f1 = 2 * prec * rec / (prec + rec) if nsh and np.isfinite(prec) and prec + rec > 0 else (0.0 if nsh else np.nan)
    rm = B[ret_q].sum()
    return {"coverage": ret_q.mean(), "top1_correct_assigned": top1[ret_q].mean() if ret_q.any() else np.nan,
            "mass_correct": (B[ret_q] * same[ret_q]).sum() / rm if rm > 0 else np.nan,
            "corr_TP": tp, "corr_FP": fp, "corr_FN": nsh - tp, "corr_precision": prec, "corr_recall": rec, "corr_F1": f1}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    g = pd.read_csv(GATES, sep="\t")
    g = g[(g.cost == "C1") & g.level.isin(["L0_matched", "L1_depth"])]   # ConfidenceOT-UOT was the only gated solver of this run
    g["cid"] = g.cell.str.split(":").str[-1]
    rows = []
    for rep in range(1, 9):
        for lv in ("L0_matched", "L1_depth"):
            for case, qs in QSIDE.items():
                pid = f"N200_rep{rep}_{lv}_{case}"
                d = COND / f"rep{rep}" / lv / pid
                S, T = ad.read_h5ad(d / "source.h5ad"), ad.read_h5ad(d / "target.h5ad")
                gs, gt = S.obs.group.astype(str).to_numpy(), T.obs.group.astype(str).to_numpy()
                us, ut = ~np.isin(gs, gt), ~np.isin(gt, gs)
                for sv, name in SOLV.items():
                    f = CPL / f"{pid}__C1__{sv}.npz"
                    if not f.exists():
                        continue
                    P = np.load(f)["coupling"].astype(float)
                    if sv == "confidenceot":
                        gg = g[(g.pair_id == pid) & (g.level == lv) & (g.replicate == rep)]
                        rs = gg[gg.side == "source"].set_index("cid").reindex([x.split(":")[-1] for x in S.obs_names.astype(str)]).rejected.to_numpy(bool)
                        rt = gg[gg.side == "target"].set_index("cid").reindex([x.split(":")[-1] for x in T.obs_names.astype(str)]).rejected.to_numpy(bool)
                        assert len(rs) == len(gs) and len(rt) == len(gt) and not pd.isna(rs).any()
                        ret_s, ret_t = ~rs, ~rt
                    else:
                        ret_s, ret_t = np.ones(len(gs), bool), np.ones(len(gt), bool)
                    if qs == "source":
                        r = score(P, ret_s, ret_t, gs, gt, us)
                    else:
                        r = score(P.T, ret_t, ret_s, gt, gs, ut)
                    rows.append({"replicate": rep, "level": lv, "case": case, "query_side": qs, "method": name} | r)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "e_cell_level_n200.tsv", sep="\t", index=False)
    print(out.groupby(["case", "method"])[["coverage", "top1_correct_assigned", "corr_precision", "corr_recall", "corr_F1"]].mean().round(3).to_string())


if __name__ == "__main__":
    main()

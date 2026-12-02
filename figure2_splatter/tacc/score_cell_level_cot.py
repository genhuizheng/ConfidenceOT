"""Cell-level matching of ConfidenceOT-UOT and ConfidenceOT-BOT on the 60 Splatter N = 5,000 units (Figure 2 panel e),
read-only on the saved v3-grid M4-E couplings and gates of the main configuration C1.

    python score_cell_level_cot.py --worklist WORKLIST.tsv --out DIR [--procs 24]

Per unit x version x query side (source cells as queries over retained target columns, and target cells as queries over
retained source rows):
  Accuracy-coverage curve. Cells of the query side are ordered by the gate's signed_rejection_margin (decision cost minus
  rejection cost; most confident first, retained cells before rejected ones). For the first k cells (k on a grid up to
  the number of retained cells; the curve stops at the actual gate because the coupling rows of rejected cells carry
  uniform mass and are not matches):
    coverage_k        k / cells of the side
    mass_correct_k    same-group mass / mass of the k rows (or columns) restricted to the other side's retained cells
    top1_correct_k    share of the k cells whose largest coupling entry (over the other side's retained cells) is in
                      their own group
    unmatched_in_k    share of the k cells that belong to a population without a counterpart
  At the gate (per unit): per-cell correct-mass share of retained cells (quantiles; shared and unmatched cells separately).
  Cell-level population-correspondence counts (a metric defined here, user request 2026-12-01): a query cell is
  "assigned" when the gate retains it; its predicted partner population is the group of its top-1 partner among the
  other side's retained cells. TP = assigned cells whose predicted partner population is their own population (only
  possible for shared populations); FP = assigned cells with a wrong predicted population (including every assigned
  cell of a population without a counterpart); FN = cells of shared populations without a correct assignment (rejected,
  or assigned to a wrong population). precision = TP / (TP + FP), recall = TP / (cells of shared populations),
  F1 = 2PR / (P + R); undefined when the side has no shared cells.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

C1_DIR = "ranknm256-midrank__none/ranknm256-midrank__none__scale__cos__pca50"
GRIDS = {"uot": "/scratch/10119/ghzheng/OT_project/v3_grid_20261104/splatter/rows",
         "balanced": "/scratch/10119/ghzheng/OT_project/v3_grid_bot_20261118/splatter/rows"}
GRID_Q = np.round(np.linspace(0.01, 1.0, 100), 3)


def side_curves(P, ret_q, ret_o, grp_q, grp_o, unm_q, margin_q):
    """P rows = query cells, columns = other side. Returns (curve rows, gate summary)."""
    n = P.shape[0]
    cols = np.where(ret_o)[0]
    same = grp_q[:, None] == grp_o[None, cols]
    B = P[:, cols]
    rowmass = B.sum(1)
    corr = (B * same).sum(1)
    top1 = np.full(n, False)
    if cols.size:
        top1 = grp_o[cols][B.argmax(1)] == grp_q
    order = np.lexsort((margin_q, ~ret_q))          # retained first, then by margin
    nret = int(ret_q.sum())
    rows = []
    cm, cr, ct, cu = np.cumsum(rowmass[order]), np.cumsum(corr[order]), np.cumsum(top1[order]), np.cumsum(unm_q[order])
    for q in GRID_Q:
        k = int(round(q * n))
        if k < 1 or k > nret:
            continue
        rows.append({"coverage": k / n, "mass_correct": cr[k - 1] / cm[k - 1] if cm[k - 1] > 0 else np.nan,
                     "top1_correct": ct[k - 1] / k, "unmatched_in": cu[k - 1] / k})
    # gate summary
    share = np.where(rowmass > 0, corr / np.where(rowmass > 0, rowmass, 1), np.nan)
    sh = ~unm_q
    tp = int((ret_q & top1 & sh).sum()); fp = int((ret_q & ~(top1 & sh)).sum()); nsh = int(sh.sum())
    prec = tp / (tp + fp) if tp + fp else np.nan
    rec = tp / nsh if nsh else np.nan
    f1 = np.nan if not nsh else (0.0 if not np.isfinite(prec) or prec + rec == 0 else 2 * prec * rec / (prec + rec))
    g = {"cells": n, "retained": nret, "coverage_gate": nret / n, "shared_cells": nsh, "unmatched_cells": int(unm_q.sum()),
         "mass_correct_gate": corr[ret_q].sum() / rowmass[ret_q].sum() if rowmass[ret_q].sum() > 0 else np.nan,
         "top1_correct_gate": top1[ret_q].mean() if nret else np.nan,
         "corr_TP": tp, "corr_FP": fp, "corr_FN": nsh - tp, "corr_precision": prec, "corr_recall": rec, "corr_F1": f1}
    for lab, msk in (("shared", ret_q & sh), ("unmatched", ret_q & ~sh)):
        v = share[msk]; v = v[np.isfinite(v)]
        for qq in (0.1, 0.25, 0.5, 0.75, 0.9):
            g[f"cellshare_{lab}_q{int(qq * 100)}"] = float(np.quantile(v, qq)) if v.size else np.nan
        g[f"cellshare_{lab}_mean"] = float(v.mean()) if v.size else np.nan
    return rows, g


def score(task):
    u, b, out = task["unit"], task["backbone"], Path(task["out"])
    f = out / f"{u['unit']}__{b}.json"
    if f.exists():
        return str(f)
    try:
        run = Path(GRIDS[b]) / u["unit"] / C1_DIR
        z = np.load(run / "coupling_m4e.npz")
        P = z["coupling"].astype(np.float64)
        ids = {"source": z["source_ids"].astype(str), "target": z["target_ids"].astype(str)}
        cc = pd.read_csv(run / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
        tr = pd.read_csv(u["truth"], sep="\t")
        side = {}
        for s in ("source", "target"):
            gq = cc[cc.side == s].set_index("observation_id").reindex(ids[s])
            tq = tr[tr.side == s].set_index("observation_id").reindex(ids[s])
            if gq.retained.isna().any() or tq.group.isna().any():
                raise ValueError(f"{s}: ids do not match")
            side[s] = {"ret": gq.retained.to_numpy(bool), "margin": gq.signed_rejection_margin.to_numpy(float),
                       "grp": tq.group.astype(str).to_numpy(), "unm": tq.should_reject.to_numpy(bool)}
        S, T = side["source"], side["target"]
        rec = {"meta": {k: u[k] for k in ("level", "replicate", "pair_id", "case", "unit")} | {"backbone": b}, "curves": {}, "gate": {}}
        for q, Pq, A, O in (("source", P, S, T), ("target", P.T, T, S)):
            rows, g = side_curves(Pq, A["ret"], O["ret"], A["grp"], O["grp"], A["unm"], A["margin"])
            rec["curves"][q] = rows; rec["gate"][q] = g
        out.mkdir(parents=True, exist_ok=True)
        f.with_suffix(".tmp").write_text(json.dumps(rec, default=float)); f.with_suffix(".tmp").rename(f)
        return str(f)
    except Exception:
        (out / f"{u['unit']}__{b}.error.txt").write_text(traceback.format_exc()[-3000:])
        return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--worklist", type=Path, required=True); p.add_argument("--out", type=Path, required=True)
    p.add_argument("--procs", type=int, default=24)
    a = p.parse_args()
    wl = pd.read_csv(a.worklist, sep="\t")
    units = {}
    for j in wl.job:
        j = json.loads(j); m = j["meta"]
        units[m["unit"]] = {**m, "truth": j["truth"]}
    tasks = [{"unit": u, "backbone": b, "out": str(a.out / "rows")} for u in units.values() for b in GRIDS]
    print(len(tasks), "tasks", flush=True)
    from multiprocessing import Pool
    with Pool(a.procs) as pool:
        done = [r for r in pool.imap_unordered(score, tasks) if r]
    curves, gates = [], []
    for fjs in sorted((a.out / "rows").glob("*.json")):
        r = json.loads(fjs.read_text()); m = r["meta"]
        for q in ("source", "target"):
            for c in r["curves"][q]:
                curves.append(m | {"query_side": q} | c)
            gates.append(m | {"query_side": q} | r["gate"][q])
    pd.DataFrame(curves).to_csv(a.out / "CELL_CURVES.tsv", sep="\t", index=False)
    pd.DataFrame(gates).to_csv(a.out / "CELL_GATE.tsv", sep="\t", index=False)
    print(len(done), "scored;", len(list((a.out / "rows").glob("*.error.txt"))), "errors", flush=True)


if __name__ == "__main__":
    main()

"""Cell-level view of ConfidenceOT's gate on one full-scale Splatter Case 2 unit (Figure 2 f, user 2026-12-17).
Read-only on the stored gates; runs on TACC.

    python cell_level_unit.py --repo CODE --worklist .../v3_grid_20261104/splatter/WORKLIST.tsv --unit UNIT_ID --out DIR

Selection rule (fixed before any cell-level plot was drawn): level L5 (the last level with 5,000 cells per side, every
technical factor added), configuration C1 (ranknm256-midrank|none|scale|cos|pca50) with ConfidenceOT-UOT M4-E, one unit
per Case 2 direction, the replicate whose Case 2 F1 is the median of the three (source lost: rep 1, F1 0.973 of 0.786 /
0.973 / 0.980; target emerged: rep 1, F1 0.437 of 0.287 / 0.437 / 0.590).

What it does, per unit:
  1. gates: the stored M4-E cell_confidence.csv.gz of the 2026-11-04 v3 grid row (the C1 gates of Figure 2; equal to the
     S1 C1 gates), joined to the unit's population_truth.tsv by observation_id.
  2. coordinates: the C1 coordinates are not stored. They are recomputed with the grid's own code
     (v3_common.representations, the worker's seed 20260925 + manifest index), i.e. the corrected, unit-normalised
     coordinates the gate was fitted on.
  3. check: 02_run_pair is refitted on those coordinates with the worker's arguments (v3 worker.fit_args, UOT); the
     refitted M4-E gate is compared cell by cell with the stored one. The figure uses the stored gate.
  4. embedding: UMAP (umap-learn, cosine metric, n_neighbors 30, min_dist 0.3, random_state 20261217) of the joint source
     + target coordinates, for display only; one embedding per unit, shared by the truth and gate plots.
Writes OUT/<unit>/cells.tsv (per cell: side, observation_id, group, shared, should_reject, retained, rejected,
outcome, umap1, umap2, refit_retained) and OUT/<unit>/summary.json (counts, per-side precision / recall / F1 from the
stored gate, refit differences).
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

C1 = "ranknm256-midrank|none|scale|cos|pca50"
KEY = "ranknm256-midrank|none"


def prf(d: pd.DataFrame) -> dict:
    tp = int((d.rejected & d.should_reject).sum()); fp = int((d.rejected & ~d.should_reject).sum())
    fn = int((~d.rejected & d.should_reject).sum()); pos = int(d.should_reject.sum())
    p = tp / (tp + fp) if tp + fp else float("nan"); r = tp / pos if pos else float("nan")
    f1 = (2 * p * r / (p + r) if p + r else 0.0) if pos and np.isfinite(p) else (0.0 if pos else float("nan"))
    return {"cells": len(d), "should_reject": pos, "rejected": int(d.rejected.sum()), "tp": tp, "fp": fp, "fn": fn,
            "tn": int((~d.rejected & ~d.should_reject).sum()), "precision": p, "recall": r, "f1": f1,
            "false_rejection_rate": fp / (len(d) - pos) if len(d) - pos else float("nan")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, required=True)
    ap.add_argument("--worklist", type=Path, required=True)
    ap.add_argument("--unit", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args()
    sys.path.insert(0, str(a.repo / "realdata_benchmark" / "v3_grid"))
    import anndata as ad
    import umap
    import v3_common as v3
    import worker as W

    wl = pd.read_csv(a.worklist, sep="\t")
    row = wl[(wl.unit_id == a.unit) & (wl.key == KEY)].iloc[0]
    out = a.out / a.unit; out.mkdir(parents=True, exist_ok=True)
    man = pd.read_csv(row.manifest); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == str(row.pair_id)
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    truth = pd.read_csv(row.truth, sep="\t")
    gate_dir = Path(row.out) / C1.replace("|", "__")
    cc = pd.read_csv(gate_dir / "cell_confidence.csv.gz")
    cc = cc[cc.method == "M4-E"]

    # 2. coordinates of C1 (the grid's code and seed)
    X = Y = None
    for cid, Xc, Yc, cos, diag in v3.representations(json.loads(row.spec), S, T, seed):
        if cid == C1:
            X, Y, is_cos = Xc, Yc, cos; break
    assert X is not None, "C1 not produced"

    # 3. refit check (same arguments as the grid worker, UOT backbone)
    os.environ.pop("V3_BACKBONE", None)
    obs = {"source": S.obs.copy(), "target": T.obs.copy()}
    work = out / "_refit"
    code, log, run = v3.fit(X, Y, is_cos, obs, man, i, W.fit_args("splatter", "cpu", a.workers), work)
    if code != 0 or run is None:
        (out / "refit.log").write_text(log[-20000:]); sys.exit("refit failed")
    rc = pd.read_csv(run / "cell_confidence.csv"); rc = rc[rc.method == "M4-E"]
    shutil.copy2(run / "pair_metrics.csv", out / "refit_pair_metrics.csv")
    shutil.rmtree(work, ignore_errors=True)

    # 4. UMAP of the joint coordinates
    Z = np.vstack([X, Y]).astype(np.float32)
    emb = umap.UMAP(n_neighbors=30, min_dist=0.3, metric="cosine" if is_cos else "euclidean", random_state=20261217).fit_transform(Z)
    # the h5ad obs names already carry the sample prefix ("<sample>:Batch1_Cell1"), as the truth and the gates do
    pre = lambda smp, n: n if str(n).startswith(f"{smp}:") else f"{smp}:{n}"  # noqa: E731
    ids = [pre(r.source_sample, n) for n in S.obs_names] + [pre(r.target_sample, n) for n in T.obs_names]
    sides = ["source"] * S.n_obs + ["target"] * T.n_obs
    cells = pd.DataFrame({"side": sides, "observation_id": ids, "umap1": emb[:, 0], "umap2": emb[:, 1]})
    cells = cells.merge(truth[["side", "observation_id", "group", "shared", "should_reject", "perturbed"]],
                        on=["side", "observation_id"], how="left", validate="one_to_one")
    cells = cells.merge(cc[["side", "observation_id", "retained", "rejected", "signed_rejection_margin"]],
                        on=["side", "observation_id"], how="left", validate="one_to_one")
    cells = cells.merge(rc[["side", "observation_id", "retained"]].rename(columns={"retained": "refit_retained"}),
                        on=["side", "observation_id"], how="left", validate="one_to_one")
    miss = {c: int(cells[c].isna().sum()) for c in ("group", "retained", "refit_retained")}
    if any(miss.values()):
        sys.exit(f"unmatched cells: {miss}")
    for c in ("shared", "should_reject", "retained", "rejected", "refit_retained"):
        cells[c] = cells[c].astype(bool)
    cells["outcome"] = np.select(
        [cells.rejected & cells.should_reject, cells.rejected & ~cells.should_reject, ~cells.rejected & cells.should_reject],
        ["correct rejection", "false rejection", "missed rejection"], "correct retention")
    cells.to_csv(out / "cells.tsv", sep="\t", index=False)
    per_pop = (cells.groupby(["side", "group", "shared"]).agg(cells=("rejected", "size"), rejected=("rejected", "sum"))
               .reset_index())
    per_pop["rejected_fraction"] = per_pop.rejected / per_pop.cells
    per_pop.to_csv(out / "per_population.tsv", sep="\t", index=False)
    summ = {"unit": a.unit, "pair_id": row.pair_id, "level": row.level, "replicate": int(row.replicate), "case": row.case,
            "config": C1, "method": "ConfidenceOT-UOT M4-E", "gate_file": str(gate_dir / "cell_confidence.csv.gz"),
            "seed": seed, "sides": {s: prf(cells[cells.side == s]) for s in ("source", "target")},
            "refit_check": {"cells_with_different_gate": int((cells.retained != cells.refit_retained).sum()), "cells": len(cells)},
            "umap": {"n_neighbors": 30, "min_dist": 0.3, "metric": "cosine" if is_cos else "euclidean", "random_state": 20261217}}
    (out / "summary.json").write_text(json.dumps(summ, indent=1, default=float))
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main()

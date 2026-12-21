"""Cell-level data for Figure 2 g from the Phase 2 evaluation (user 2026-12-21). Read-only on the Phase 2 rows; runs on TACC.

    python p2_cell_level.py --worklist P2/out_v1/WORKLIST.tsv --out P2/cell_level_v1 \
        --units L5_batch_perturb_imbalance:101:population_lost L5_batch_perturb_imbalance:101:population_emerged

Unit rule (the Figure 2 rule, fixed before plotting): level L5, ConfidenceOT-UOT (M4-E), one unit per Case 2 direction,
the replicate whose Case 2 F1 is the median of the three (source lost: rep 101, 0.9709 of 0.9069 / 0.9709 / 0.9946;
target emerged: rep 101, 0.3881 of 0.3433 / 0.3881 / 0.4343).

Per unit:
  1. coordinates: the selected-configuration W_full coordinates are not stored. They are recomputed exactly as
     wfull_min_rerun.run_task does (rep_balance.weighted_coordinates, seed 20260925 + manifest index; symmetric min gate;
     local displacement of the target when the gate is open) and checked against the stored record (E_X_sha, E_Y_sha,
     gate open, anchors, median displacement). A mismatch stops the unit.
  2. gates: the stored M4-E cell_confidence.csv.gz of the cot_uot row, joined to population_truth.tsv by observation_id.
  3. embedding: UMAP (umap-learn, cosine metric when the configuration is cosine, n_neighbors 30, min_dist 0.3,
     random_state 20261217; the parameters of the earlier Figure 2 g) of the joint source + corrected target coordinates,
     for display only.
Writes OUT/<level>__rep<r>__<case>/cells.tsv, per_population.tsv, summary.json.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
for p in (BENCH, BENCH / "gate_diagnosis_20261218", BENCH / "config_selection_20261219"):
    sys.path.insert(0, str(p))
if os.environ.get("PROD_CODE"):
    sys.path.insert(0, str(Path(os.environ["PROD_CODE"]) / "realdata_benchmark" / "v3_grid"))


VARIANTS = ((1.0, 2.0), (2.0, 4.0))   # (min_dist, spread) display-only UMAP layouts besides the default


def prf(d: pd.DataFrame) -> dict:
    tp = int((d.rejected & d.should_reject).sum()); fp = int((d.rejected & ~d.should_reject).sum())
    fn = int((~d.rejected & d.should_reject).sum()); pos = int(d.should_reject.sum()); neg = len(d) - pos
    return {"cells": len(d), "should_reject": pos, "rejected": int(d.rejected.sum()), "tp": tp, "fp": fp, "fn": fn,
            "tn": int((~d.rejected & ~d.should_reject).sum()),
            "precision": tp / (tp + fp) if tp + fp else float("nan"), "recall": tp / pos if pos else float("nan"),
            "f1": 2 * tp / (2 * tp + fp + fn) if pos else float("nan"),
            "false_rejection_rate": fp / neg if neg else float("nan")}


def one(row: pd.Series, out_root: Path) -> None:
    import anndata as ad
    import umap
    import gate_diag as gd
    import fixed_cost as fc
    import rep_balance as rbl
    import v3_common as v3

    rd = Path(row.out)
    rec = json.loads((rd / "record.json").read_text())
    man = pd.read_csv(row.manifest); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == str(row.pair_id)
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    _, _, cos = gd.coordinates(row.config_id, S, T, seed, v3)
    XE, YE = rbl.weighted_coordinates(row.config_id, S, T, seed, v3)
    shift, anchors, gf = gd.gate_copy(XE, YE)
    _, _, gs = gd.gate_copy(YE, XE)
    ref, dis = min(gf["ref"], gs["ref"]), min(gf["dis"], gs["dis"])
    is_open = bool(ref > dis and gf["obs"] > dis)
    if is_open:
        Yf = (YE - np.broadcast_to(np.asarray(shift, YE.dtype), YE.shape)) if anchors is None or len(anchors[0]) < 5 \
            else gd.local_shift(YE, shift, anchors)
    else:
        Yf = YE.copy()
    check = {"E_X_sha": fc.sha(XE) == rec["E_X_sha"], "E_Y_sha": fc.sha(YE) == rec["E_Y_sha"],
             "open": is_open == bool(rec["open"]),
             "anchors": (0 if anchors is None else int(len(anchors[0]))) == int(rec["anchors"]),
             "disp_norm_median": float(np.median(np.linalg.norm(YE - Yf, axis=1))) == float(rec["disp_norm_median"])}
    if not all(check.values()):
        sys.exit(f"{row.pair_id}: recomputed coordinates differ from the stored fit: {check}")

    Z = np.vstack([XE, Yf]).astype(np.float32)
    emb = umap.UMAP(n_neighbors=30, min_dist=0.3, metric="cosine" if cos else "euclidean",
                    random_state=20261217).fit_transform(Z)
    # display variants (user 2026-12-21: the clusters were too compact): same input, looser layouts
    variants = {f"md{md:g}_sp{sp:g}": umap.UMAP(n_neighbors=30, min_dist=md, spread=sp, metric="cosine" if cos else
                                                  "euclidean", random_state=20261217).fit_transform(Z)
                for md, sp in VARIANTS}
    pre = lambda smp, n: n if str(n).startswith(f"{smp}:") else f"{smp}:{n}"  # noqa: E731
    ids = [pre(r.source_sample, n) for n in S.obs_names] + [pre(r.target_sample, n) for n in T.obs_names]
    cells = pd.DataFrame({"side": ["source"] * S.n_obs + ["target"] * T.n_obs, "observation_id": ids,
                          "umap1": emb[:, 0], "umap2": emb[:, 1]})
    for k, e in variants.items():
        cells[f"umap1_{k}"], cells[f"umap2_{k}"] = e[:, 0], e[:, 1]
    truth = pd.read_csv(row.truth, sep="\t")
    cc = pd.read_csv(rd / "cell_confidence.csv.gz"); cc = cc[cc.method == "M4-E"]
    cells = cells.merge(truth[["side", "observation_id", "group", "shared", "should_reject"]], on=["side", "observation_id"],
                        how="left", validate="one_to_one")
    cells = cells.merge(cc[["side", "observation_id", "retained", "rejected"]], on=["side", "observation_id"], how="left",
                        validate="one_to_one")
    miss = {c: int(cells[c].isna().sum()) for c in ("group", "rejected")}
    if any(miss.values()):
        sys.exit(f"{row.pair_id}: unmatched cells {miss}")
    for c in ("shared", "should_reject", "retained", "rejected"):
        cells[c] = cells[c].astype(bool)
    cells["outcome"] = np.select(
        [cells.rejected & cells.should_reject, cells.rejected & ~cells.should_reject, ~cells.rejected & cells.should_reject],
        ["correct rejection", "false rejection", "missed rejection"], "correct retention")
    out = out_root / f"{row.level}__rep{int(row.replicate)}__{row.biological_case}"
    out.mkdir(parents=True, exist_ok=False)
    cells.to_csv(out / "cells.tsv", sep="\t", index=False)
    np.savez_compressed(out / "coordinates.npz", source=XE.astype(np.float32), target_corrected=Yf.astype(np.float32))
    pp = cells.groupby(["side", "group", "shared"]).agg(cells=("rejected", "size"), rejected=("rejected", "sum")).reset_index()
    pp["rejected_fraction"] = pp.rejected / pp.cells
    pp.to_csv(out / "per_population.tsv", sep="\t", index=False)
    summ = {"pair_id": row.pair_id, "level": row.level, "replicate": int(row.replicate), "case": row.biological_case,
            "config": row.config_id, "method": "ConfidenceOT-UOT M4-E", "row": str(rd), "seed": seed,
            "coordinates_check": check, "gate_open": is_open,
            "sides": {s: prf(cells[cells.side == s]) for s in ("source", "target")},
            "umap_display_variants": {k: {"min_dist": md, "spread": sp} for k, (md, sp) in
                                      zip(variants, VARIANTS)},
            "umap": {"n_neighbors": 30, "min_dist": 0.3, "metric": "cosine" if cos else "euclidean", "random_state": 20261217,
                     "input": "joint W_full source + corrected target coordinates (the coordinates the gate was fitted on)"}}
    (out / "summary.json").write_text(json.dumps(summ, indent=1, default=float))
    print(json.dumps(summ, indent=1, default=float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--worklist", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--units", nargs="+", required=True, help="LEVEL:REP:CASE")
    a = ap.parse_args()
    wl = pd.read_csv(a.worklist, sep="\t")
    for u in a.units:
        lv, rep, case = u.split(":")
        row = wl[(wl.kind == "cot_uot") & (wl.level == lv) & (wl.replicate == int(rep)) & (wl.biological_case == case)]
        assert len(row) == 1, u
        one(row.iloc[0], a.out)


if __name__ == "__main__":
    main()

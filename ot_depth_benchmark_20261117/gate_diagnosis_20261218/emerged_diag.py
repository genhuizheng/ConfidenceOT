"""Diagnosis of low Case 2 population_emerged rejection F1 (user 2026-12-18). Read-only, NO OT fit: reads the grid's
production fits (cell gates, coupling_m4e.npz, run.json) and the opposite-state fits of job 1248612 (score.tsv,
retained-block group mass, run.json); recomputes costs from the frozen production coordinates (gate_diag.coordinates) with
the production correction forced on (gate_diag.gate_copy + local_shift; global shift when < 5 anchors) or off, divided by
each fit's own recorded cost_scale. Truth is used only for this retrospective diagnosis.

    python emerged_diag.py run --out OUT --procs 18

Units: L5, L6 S25, L6 T25 x population_lost, population_emerged x replicates 1-3 x the two representations (36).
Per unit:
  states   production state (grid row, cell level) and the opposite state (1248612, aggregate): per side n, positives,
           rejected, TP, FP, FN, precision, recall, F1 (grid: recomputed from cells and checked against its score.tsv)
  cells    (grid row only) per side x group: n, raw-rejected and final-rejected share, median decision cost / c; retained
           cells whose retained x retained partner mass is 0 / < 1% of their marginal (effectively unmatched); for the
           unmatched group: retained share, retained-with-partner share, retained-block mass by partner group
  blockmass  retained x retained group mass (grid: from the coupling; 1248612: its saved table)
  cost     for ON and OFF coordinates: per side x group, median of (min cost to the other side) / c and the share below c,
           the group of each cell's cheapest partner (unmatched group: which partner groups), cheapest same-group partner
           for shared groups; nearest other-side Euclidean distance per group (ON vs OFF)
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
import json
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gate_diag as gd  # noqa: E402
import fixed_cost as fc  # noqa: E402
import decision_diag as dd  # noqa: E402

ROOT = Path("/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/gate_diagnosis_20261218")


def counts(rej, pos):
    tp, fp, fn = int((rej & pos).sum()), int((rej & ~pos).sum()), int((~rej & pos).sum())
    prec = tp / (tp + fp) if tp + fp else np.nan
    rec = tp / (tp + fn) if tp + fn else np.nan
    f1 = np.nan if not pos.any() else (0.0 if tp == 0 else 2 * prec * rec / (prec + rec))
    return {"n": int(len(rej)), "positives": int(pos.sum()), "rejected": int(rej.sum()), "TP": tp, "FP": fp, "FN": fn,
            "precision": prec, "recall": rec, "f1": f1, "frr_shared": fp / int((~pos).sum()) if (~pos).any() else np.nan}


def from_score(sc: pd.DataFrame) -> dict:
    o = {}
    for side in ("source", "target"):
        r = sc[(sc.method == "M4-E") & (sc.side == side)].iloc[0]
        pos = int(r.to_reject); tp = int(round(r.recall * pos)) if pos else 0
        fp = int(r.rejected) - tp
        o[side] = {"n": int(r.cells), "positives": pos, "rejected": int(r.rejected), "TP": tp, "FP": fp, "FN": pos - tp,
                   "precision": r.precision, "recall": r.recall, "f1": r.f1, "frr_shared": r.false_rejection_rate}
    return o


def cell_level(run: Path, tr: pd.DataFrame) -> dict:
    f = run / "cell_confidence.csv"
    cells = pd.read_csv(f if f.exists() else run / "cell_confidence.csv.gz")
    c = cells[cells.method == "M4-E"]
    sc, tc = c[c.side == "source"].copy(), c[c.side == "target"].copy()
    for d in (sc, tc):
        t = tr.reindex(pd.MultiIndex.from_frame(d[["side", "observation_id"]]))
        d["group"] = t.group.astype(str).to_numpy(); d["pos"] = t.should_reject.astype(str).str.lower().isin(["true", "1"]).to_numpy()
    P = np.load(run / "coupling_m4e.npz")["coupling"]
    assert P.shape == (len(sc), len(tc))
    ks, kt = sc.retained.to_numpy(bool), tc.retained.to_numpy(bool)
    blk = P * np.outer(ks, kt)
    sc["partner_mass"] = blk.sum(1); tc["partner_mass"] = blk.sum(0)
    out = {"states": {}, "groups": [], "block": None}
    for side, d in (("source", sc), ("target", tc)):
        out["states"][side] = counts(d.rejected.to_numpy(bool), d.pos.to_numpy(bool))
        out["states"][side]["raw_rejected"] = int(d.raw_rejected.astype(bool).sum())
        out["states"][side]["raw_vs_final_differ"] = int((d.raw_rejected.astype(bool) != d.rejected.astype(bool)).sum())
        m = 1.0 / len(d)
        for g, h in d.groupby("group"):
            ret = h.retained.astype(bool)
            out["groups"].append({"side": side, "group": g, "unmatched": bool(h.pos.all()), "n": int(len(h)),
                                  "raw_rejected": float(h.raw_rejected.astype(bool).mean()), "rejected": float(h.rejected.astype(bool).mean()),
                                  "retained_no_partner": float((ret & (h.partner_mass == 0)).mean()),
                                  "retained_partner_lt1pct": float((ret & (h.partner_mass < 0.01 * m)).mean()),
                                  "retained_with_partner": float((ret & (h.partner_mass >= 0.01 * m)).mean()),
                                  "decision_cost_over_c_median": float(np.nanmedian(h.decision_cost / h.rejection_cost)) if h.decision_cost.notna().any() else np.nan,
                                  "partner_mass_sum": float(h.partner_mass.sum())})
    gs, gt = sc.group.to_numpy(), tc.group.to_numpy()
    M = pd.DataFrame(blk, index=gs, columns=gt).T.groupby(level=0).sum().T.groupby(level=0).sum()
    out["block"] = M.to_dict()
    out["transported_mass"] = float(P.sum()); out["block_mass"] = float(blk.sum())
    out["rejected_channel_mass"] = float(P.sum() - blk.sum())
    return out


def cost_evidence(Xc, Yc, cos, scale, c, gX, gY, posX, posY) -> dict:
    from confidenceot.preprocessing import squared_euclidean, unit_rows
    a = np.asarray(Xc, np.float32).astype(np.float64); b = np.asarray(Yc, np.float32).astype(np.float64)
    if cos:
        a, b = unit_rows(a), unit_rows(b)
    C = squared_euclidean(a, b) / scale
    o = {"cost_max": float(C.max()), "cost_median": float(np.median(C)), "rows": []}
    for side, Cm, g_own, g_oth, pos in (("source", C, gX, gY, posX), ("target", C.T, gY, gX, posY)):
        amin = Cm.argmin(1); cmin = Cm[np.arange(len(Cm)), amin]
        for g in np.unique(g_own):
            m = g_own == g
            row = {"side": side, "group": g, "unmatched": bool(pos[m].all()), "n": int(m.sum()),
                   "min_cost_over_c_median": float(np.median(cmin[m] / c)), "share_min_cost_below_c": float(np.mean(cmin[m] < c)),
                   "nearest_partner_groups": pd.Series(g_oth[amin[m]]).value_counts(normalize=True).round(4).to_dict()}
            same = g_oth == g
            if same.any():
                cs = Cm[np.ix_(m, same)].min(1)
                row["same_group_min_cost_over_c_median"] = float(np.median(cs / c))
            o["rows"].append(row)
    return o


def run_unit(row: dict) -> None:
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    import v3_common as v3
    lb = v3.lb
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    truth = pd.read_csv(row["truth"], sep="\t"); tr = truth.set_index(["side", "observation_id"])
    X, Y, cos = gd.coordinates(row["config_id"], S, T, 20260925 + i, v3)
    rec = {k: row[k] for k in ("level", "replicate", "bc", "config_id", "pair_id")}
    rec["frozen_checks"] = {"X": fc.sha(X) == row["exp_X_sha"], "Y": fc.sha(Y) == row["exp_Y_sha"],
                            "src_ids": dd.ids_sha(S.obs_names) == row["exp_src_ids"], "tgt_ids": dd.ids_sha(T.obs_names) == row["exp_tgt_ids"]}
    assert all(rec["frozen_checks"].values())
    grid = Path(row["grid"]); opp = Path(row["opp"])
    w_prod = float(row["w_prod"]); prod_state = "on" if w_prod == 1 else "off"; opp_state = "off" if w_prod == 1 else "on"
    rec["production_state"] = prod_state
    rec[f"cells_{prod_state}"] = cell_level(grid, tr)
    rec[f"cells_{prod_state}"]["score_check"] = from_score(pd.read_csv(grid / "score.tsv", sep="\t"))
    rec[f"agg_{opp_state}"] = from_score(pd.read_csv(opp / "score.tsv", sep="\t"))
    gm = pd.read_csv(opp / "group_mass_m4e_block.tsv", sep="\t", index_col=0)
    rec[f"agg_{opp_state}"]["block"] = gm.to_dict()
    # cost evidence for both states on the frozen coordinates
    gX = tr.loc[[("source", x) for x in S.obs_names]].group.astype(str).to_numpy()
    gY = tr.loc[[("target", x) for x in T.obs_names]].group.astype(str).to_numpy()
    pX = tr.loc[[("source", x) for x in S.obs_names]].should_reject.astype(str).str.lower().isin(["true", "1"]).to_numpy()
    pY = tr.loc[[("target", x) for x in T.obs_names]].should_reject.astype(str).str.lower().isin(["true", "1"]).to_numpy()
    shift, anchors, g = gd.gate_copy(X, Y)
    assert float(g["w"]) == float(row["w_prod"]), "production gate differs from stage 1"
    Yon = gd.local_shift(Y, shift, anchors) if anchors is not None and len(anchors[0]) >= 5 else Y - shift[None, :]
    rec["anchors"] = 0 if anchors is None else int(len(anchors[0]))
    runs = {prod_state: grid, opp_state: opp}
    for st, Yc in (("on", Yon), ("off", Y)):
        rj = json.loads((runs[st] / "run.json").read_text())
        ev = cost_evidence(X, Yc, cos, float(rj["cost_scale"]), float(rj["rejection_cost"]), gX, gY, pX, pY)
        ev["recorded_cost_max"] = rj.get("cost_max"); ev["recorded_cost_median"] = rj.get("cost_median")
        ev["rejection_cost"] = float(rj["rejection_cost"]); ev["cost_scale"] = float(rj["cost_scale"])
        rec[f"cost_{st}"] = ev
        # nearest other-side Euclidean distance per group, in the coordinates the cost uses
        from sklearn.neighbors import NearestNeighbors
        from confidenceot.preprocessing import unit_rows
        a = np.asarray(X, np.float32).astype(np.float64); b = np.asarray(Yc, np.float32).astype(np.float64)
        if cos:
            a, b = unit_rows(a), unit_rows(b)
        dY = NearestNeighbors(n_neighbors=1).fit(a).kneighbors(b)[0][:, 0]
        dX = NearestNeighbors(n_neighbors=1).fit(b).kneighbors(a)[0][:, 0]
        rec[f"nn_dist_{st}"] = {"target": pd.Series(dY).groupby(gY).median().to_dict(), "source": pd.Series(dX).groupby(gX).median().to_dict()}
    (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text("")


def worklist() -> list[dict]:
    """Case 2 units from job 1248612's worklist (its frozen-coordinate fingerprints and production gate state)."""
    w = pd.read_csv(ROOT / "out_decision_v2" / "WORKLIST.tsv", sep="\t")
    w = w[(w.task == "gate") & w.case.str.startswith("Case2")]
    rows = []
    for r in w.itertuples():
        unit = Path(r.out).parent  # .../rows/{level}__rep{r}__{bc}/{cid}
        bc = unit.parent.name.split("__")[-1]
        enc = r.config_id.split("|")[0]
        gbase = dd.GRID_L5 if r.level.startswith("L5") else dd.GRID_L6
        opp = unit / ("fit_off" if float(r.w_prod) == 1 else "fit_on")
        rows.append({"level": r.level, "replicate": int(r.replicate), "bc": bc, "pair_id": r.pair_id, "manifest": r.manifest,
                     "index": int(r.index), "config_id": r.config_id, "truth": r.truth, "w_prod": float(r.w_prod),
                     "grid": f"{gbase}/{r.level}__rep{r.replicate}__{r.pair_id}/{enc}__none/{r.config_id.replace('|', '__')}",
                     "opp": str(opp), "exp_X_sha": r.exp_X_sha, "exp_Y_sha": r.exp_Y_sha,
                     "exp_src_ids": r.exp_src_ids, "exp_tgt_ids": r.exp_tgt_ids,
                     "out": str(ROOT / "out_emerged" / "rows" / unit.parent.name / unit.name)})
    assert len(rows) == 36, len(rows)
    return rows


def _one(row):
    try:
        run_unit(row)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("run",))
    p.add_argument("--procs", type=int, default=18)
    a = p.parse_args()
    rows = worklist()
    from multiprocessing import get_context
    with get_context("spawn").Pool(a.procs, maxtasksperchild=2) as pool:
        for _ in pool.imap_unordered(_one, rows):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()

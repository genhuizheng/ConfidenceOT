"""Local analysis of rep_fit.py (job 1249445) plus the MNN-only arms already on disk. Read-only on downloaded results.

    python rep_fit_analysis.py RES

RES/out_repfit/rows/<level>__rep<r>__<bc>/<cfg>/<arm>/{score.tsv, record.json, cell_confidence.csv.gz}
RES/decision_envelope.tsv   ON / OFF fits on the production coordinates (jobs 1248612, 1246710, grid)

Arms compared (no truth in any decision; truth only in the outcome columns):
  prod      the grid's production fit (prod_grid: score and CMR of the grid row)
  B1        weighted E decides the gate only; ON = production correction in C (forced-on fit), OFF = no correction;
            read from the envelope at the state the weighted gate chooses (the weighted gate is the W_full record's)
  B2        weighted E decides the gate and the anchors, correction estimated in C (B2_mass)
  W_full    weighted E for anchors, gate and OT cost, c recalibrated in E
  A_full    balanced E (draw 0) for anchors, gate and OT cost, c recalibrated in E
Readouts are decision_analysis.outcome (production score rows, raw and effective) and the CMR of the retained block.
Writes RES/repfit_units.tsv (one row per unit x arm) and RES/repfit_summary.tsv (means over replicates).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from decision_analysis import BC, CFG, LV, outcome  # noqa: E402

ARM_NAME = {"prod_grid": "prod", "B2_mass": "B2", "W_full": "W_full", "A_full": "A_full"}


def group_rejection(cc: Path, truth: pd.DataFrame) -> dict:
    c = pd.read_csv(cc); c = c[c.method == "M4-E"]
    t = truth.set_index(["side", "observation_id"])
    g = t.reindex(pd.MultiIndex.from_frame(c[["side", "observation_id"]]))
    d = pd.DataFrame({"side": c.side.to_numpy(), "group": g.group.astype(str).to_numpy(),
                      "rej": ~c.retained.to_numpy(bool), "should": g.should_reject.to_numpy(bool)})
    out = {}
    for (side, grp), x in d.groupby(["side", "group"]):
        out[f"rej_{side[:3]}_{grp}"] = float(x.rej.mean())
    return out


def main(res: Path) -> None:
    rows = []
    for rec_f in sorted((res / "out_repfit" / "rows").glob("*/*/*/record.json")):
        arm_dir = rec_f.parent; unit = arm_dir.parent.parent.name; cfg = arm_dir.parent.name
        level, rep, bc = unit.split("__")
        rec = json.loads(rec_f.read_text())
        sc_f = arm_dir / "score.tsv"
        if not sc_f.exists():
            rows.append({"lv": LV[level], "rep": int(rep[3:]), "case": BC[bc], "cfg": CFG[cfg],
                         "arm": ARM_NAME[arm_dir.name], "status": "failed"}); continue
        sc = pd.read_csv(sc_f, sep="\t")
        r = {"lv": LV[level], "rep": int(rep[3:]), "case": BC[bc], "cfg": CFG[cfg], "arm": ARM_NAME[arm_dir.name],
             "status": "ok"} | outcome(sc, BC[bc])
        r["cmr"] = rec.get("mass", {}).get("cmr")
        run = rec.get("run", {})
        r["c"] = run.get("rejection_cost"); r["cost_scale"] = run.get("cost_scale"); r["cost_median"] = run.get("cost_median")
        g = rec.get("gate", {})
        r["gate_w"] = g.get("mnncred_weight"); r["obs"] = g.get("mnncred_share")
        r["ref"] = g.get("mnncred_reference"); r["dis"] = g.get("mnncred_disjoint_reference")
        r["E_equals_C"] = rec.get("E_equals_C"); r["E_minus_C_maxabs"] = rec.get("E_minus_C_maxabs")
        r["moved"] = rec.get("moved")
        cc = next((arm_dir / f for f in ("cell_confidence.csv.gz", "cell_confidence.csv") if (arm_dir / f).exists()), None)
        if cc is not None:
            truth_f = res / "out_repfit" / "truth" / f"{unit}.tsv"
            if truth_f.exists():
                r |= group_rejection(cc, pd.read_csv(truth_f, sep="\t"))
        rows.append(r)
    u = pd.DataFrame(rows)
    # B1: the weighted gate (W_full's gate is computed on the same weighted E as B2's) selects ON / OFF from the envelope
    env = pd.read_csv(res / "decision_envelope.tsv", sep="\t")
    env = env[env.state.isin(["on", "off"])].copy()
    env["pref"] = env.source.map({"grid": 0, "1248612": 1, "1246710": 2}).fillna(3)
    b1 = []
    for w in u[u.arm == "W_full"].itertuples():
        state = "on" if (w.gate_w or 0) > 0 else "off"
        e = env[(env.lv == w.lv) & (env.rep == w.rep) & (env.case == w.case) & (env.cfg == w.cfg) & (env.state == state)]
        if e.empty:
            b1.append({"lv": w.lv, "rep": w.rep, "case": w.case, "cfg": w.cfg, "arm": "B1", "status": "missing"}); continue
        # prefer a fit that carries CMR, then the grid
        e = e.assign(has_cmr=e.cmr.notna()).sort_values(["has_cmr", "pref"], ascending=[False, True]).iloc[0]
        d = {k: e[k] for k in e.index if k not in ("lv", "rep", "case", "cfg", "state", "strength", "source", "pref", "has_cmr")}
        b1.append({"lv": w.lv, "rep": w.rep, "case": w.case, "cfg": w.cfg, "arm": "B1", "status": "ok", "gate_w": float(state == "on"),
                   "envelope_source": e.source} | d)
    u = pd.concat([u, pd.DataFrame(b1)], ignore_index=True)
    order = {"prod": 0, "B1": 1, "B2": 2, "W_full": 3, "A_full": 4}
    u = u.sort_values(["lv", "case", "cfg", "rep", "arm"], key=lambda s: s.map(order) if s.name == "arm" else s)
    u.to_csv(res / "repfit_units.tsv", sep="\t", index=False)
    cols = ["gate_w", "c", "f1_eff", "f1", "precision", "recall", "frr_shared_pos_side", "frr_other",
            "frr_src_eff", "frr_tgt_eff", "rec_src_eff", "rec_tgt_eff", "asserted_mass", "false_asserted_mass", "cmr"]
    cols = [c for c in cols if c in u]
    s = u[u.status == "ok"].groupby(["lv", "case", "cfg", "arm"], sort=False)[cols].mean().reset_index()
    s.to_csv(res / "repfit_summary.tsv", sep="\t", index=False)
    print("units", len(u), "failed", int((u.status != "ok").sum()))
    with pd.option_context("display.width", 250, "display.max_rows", 500, "display.max_columns", 30):
        print(s.round(3).to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))

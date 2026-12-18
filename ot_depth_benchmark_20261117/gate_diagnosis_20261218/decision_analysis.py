"""Local analysis of decision_diag.py (job 1248612). Read-only on downloaded results.

    python decision_analysis.py RES

RES = results/ot_depth_benchmark_20261117/gate_diagnosis_20261218 with
  out_decision_v2/rows/...            gate.json, fit score.tsv / record.json, prod_mass record.json (job 1248612)
  rows/<level>__rep<r>/<cfg>/fit_on|fit_off/score.tsv   Case 1 forced on / off (job 1246710)
  grid_scores/<level>__rep<r>__<bc>/<cfg>/score.tsv     the grid's production fits (the production state)

Writes RES/decision_envelope.tsv (one row per unit x state: on / off / dose) and RES/decision_gate_stats.tsv.
Every unit's outcome under ON and OFF comes from fits on the same frozen coordinates; a decision rule is scored by
reading the state it chooses. Truth enters only the outcome columns, never a rule.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

LV = {"L5_batch_perturb_imbalance": "L5", "L6_cells0p25_source": "S25", "L6_cells0p25_target": "T25"}
BC = {"all_shared": "Case1_all_shared", "population_lost": "Case2_source_unmatched",
      "population_emerged": "Case2_target_unmatched", "populations_disjoint": "Case3_none_shared"}
CFG = {"ranknm256-midrank__none__scale__cos__pca50": "C1", "ranknm256-production__none__noscale__cos__pca30": "base"}


def outcome(sc: pd.DataFrame, case: str) -> dict:
    """Per-unit outcome from production lb.score rows (M4-E), raw and effective (summarize_local.per_fit rule)."""
    g = sc[(sc.method == "M4-E")]
    s, t = g[g.side == "source"].iloc[0], g[g.side == "target"].iloc[0]
    o = {"src_rej": float(s.rejected_fraction), "tgt_rej": float(t.rejected_fraction),
         "asserted_mass": float(s.asserted_mass), "false_asserted_mass": float(s.false_asserted_mass),
         "m4e_valid": s.m4e_inference_valid}
    eff = {}
    for side, d, other in (("source", s, t), ("target", t, s)):
        if float(other.rejected_fraction) == 1.0:
            n, pos = int(d.cells), int(d.to_reject)
            eff[side] = {"rec": 1.0 if pos else np.nan, "prec": pos / n if n else np.nan, "frr": 1.0 if n - pos else np.nan}
        else:
            eff[side] = {"rec": float(d.recall), "prec": float(d.precision), "frr": float(d.false_rejection_rate)}
        r_, p_ = eff[side]["rec"], eff[side]["prec"]
        eff[side]["f1"] = np.nan if not np.isfinite(r_) else (0.0 if r_ == 0 or not np.isfinite(p_) else 2 * p_ * r_ / (p_ + r_))
    if case.startswith("Case1"):
        o |= {"frr_src": float(s.false_rejection_rate), "frr_tgt": float(t.false_rejection_rate),
              "frr_src_eff": eff["source"]["frr"], "frr_tgt_eff": eff["target"]["frr"]}
    elif case.startswith("Case2"):
        pos, oth = ("source", "target") if case == "Case2_source_unmatched" else ("target", "source")
        p = s if pos == "source" else t; q = t if pos == "source" else s
        o |= {"f1": float(p.f1), "f1_eff": eff[pos]["f1"], "recall": float(p.recall), "precision": float(p.precision),
              "frr_shared_pos_side": float(p.false_rejection_rate), "frr_other": float(q.false_rejection_rate)}
    else:
        o |= {"rec_src": float(s.recall), "rec_tgt": float(t.recall),
              "rec_src_eff": eff["source"]["rec"], "rec_tgt_eff": eff["target"]["rec"]}
    return o


def main(res: Path) -> None:
    out = res / "out_decision_v2" / "rows"
    rows, gates, mass = [], [], {}
    for unit in sorted(out.iterdir()):
        level, rep, bc = unit.name.split("__")
        rep = int(rep[3:]); case = BC[bc]
        for cdir in sorted(unit.iterdir()):
            cfg = CFG[cdir.name]
            key = {"lv": LV[level], "rep": rep, "case": case, "cfg": cfg}
            g = json.loads((cdir / "gate" / "gate.json").read_text())
            gates.append(key | {"gate": g})
            w_prod = g["w_prod"]
            # production state from the grid
            gs = res / "grid_scores" / unit.name / cdir.name / "score.tsv"
            prod = outcome(pd.read_csv(gs, sep="\t"), case)
            pm = cdir / "prod_mass" / "record.json"
            if pm.exists():
                prod["cmr"] = json.loads(pm.read_text())["mass"]["cmr"]
            rows.append(key | {"state": "on" if w_prod == 1 else "off", "strength": w_prod, "source": "grid"} | prod)
            for task in ("fit_on", "fit_off", "fit_w0.25", "fit_w0.5", "fit_w0.75"):
                f = cdir / task / "score.tsv"
                if not f.exists():
                    continue
                rec = json.loads((cdir / task / "record.json").read_text())
                assert all(rec["frozen_checks"].values()) and rec["source_unchanged"]
                o = outcome(pd.read_csv(f, sep="\t"), case)
                if "mass" in rec:
                    o["cmr"] = rec["mass"]["cmr"]
                st = {"fit_on": "on", "fit_off": "off"}.get(task, "dose")
                rows.append(key | {"state": st, "strength": rec["applied_strength"], "source": "1248612",
                                   "global_fallback": rec.get("global_fallback", False), "base_cost_sha": rec["base_cost_sha"],
                                   "base_X_sha": rec["base_X_sha"], "base_Y_sha": rec["base_Y_sha"]} | o)
            if case == "Case1_all_shared":
                c1 = res / "rows" / f"{level}__rep{rep}" / cdir.name
                for task, st in (("fit_on", "on"), ("fit_off", "off")):
                    if w_prod == (1.0 if st == "on" else 0.0):
                        continue  # the grid row is this state
                    rows.append(key | {"state": st, "strength": 1.0 if st == "on" else 0.0, "source": "1246710"}
                                | outcome(pd.read_csv(c1 / task / "score.tsv", sep="\t"), case))
    env = pd.DataFrame(rows)
    env.to_csv(res / "decision_envelope.tsv", sep="\t", index=False)
    pd.to_pickle(gates, res / "decision_gates.pkl")
    print(env.groupby(["state", "source"]).size())


if __name__ == "__main__":
    main(Path(sys.argv[1]))

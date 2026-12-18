"""Summarise emerged_diag.py records (job 1248731) into the report tables. Read-only, local.

    python emerged_analysis.py --rows RESULTS/out_emerged/rows --out RESULTS

Writes emerged_states.tsv (per unit x state x side: n, positives, rejected, TP, FP, FN, precision, recall, F1, FRR on
shared cells), emerged_groups.tsv (grid production-state cells: per side x group raw / final rejected share, effectively
unmatched retained share), emerged_block.tsv (retained x retained group mass, per state), emerged_cost.tsv (per state x
side x group: median min cost / c, share below c, nearest partner group shares, same-group min cost / c) and
emerged_checks.tsv (frozen fingerprints, recomputed cost median / max vs the fit's run.json, score.tsv vs cell recount).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

LEV = {"L5_batch_perturb_imbalance": "L5", "L6_cells0p25_source": "S25", "L6_cells0p25_target": "T25"}
CFG = {"ranknm256-midrank|none|scale|cos|pca50": "C1", "ranknm256-production|none|noscale|cos|pca30": "base"}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--rows", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    S, G, B, C, K = [], [], [], [], []
    for f in sorted(a.rows.glob("*/*/record.json")):
        r = json.loads(f.read_text())
        key = {"level": LEV[r["level"]], "config": CFG[r["config_id"]], "rep": int(r["replicate"]),
               "bc": "emerged" if r["bc"].endswith("emerged") else "lost", "production_state": r["production_state"]}
        ps = r["production_state"]; os_ = "off" if ps == "on" else "on"
        cl = r[f"cells_{ps}"]
        chk = dict(key, **{f"frozen_{k}": v for k, v in r["frozen_checks"].items()}, anchors=r["anchors"])
        for side in ("source", "target"):
            st = cl["states"][side]; sc = cl["score_check"][side]
            S.append(dict(key, state=ps, source_of_state="grid", side=side, **{k: st[k] for k in sc}))
            chk[f"{side}_recount_equals_score"] = all(st[k] == sc[k] for k in ("n", "positives", "rejected", "TP", "FP", "FN"))
            chk[f"{side}_raw_vs_final_differ"] = st["raw_vs_final_differ"]
            ag = r[f"agg_{os_}"][side]
            S.append(dict(key, state=os_, source_of_state="1248612", side=side, **ag))
        for g in cl["groups"]:
            G.append(dict(key, state=ps, **g))
        for st, blk in ((ps, cl["block"]), (os_, r[f"agg_{os_}"]["block"])):
            for tg, col in blk.items():
                for sg, m in col.items():
                    B.append(dict(key, state=st, source_group=sg, target_group=tg, mass=m))
        chk["rejected_channel_mass"] = cl["rejected_channel_mass"]; chk["block_mass"] = cl["block_mass"]
        for st in ("on", "off"):
            ev = r[f"cost_{st}"]
            if ev["recorded_cost_median"] is not None:
                chk[f"cost_{st}_median_rel_err"] = abs(ev["cost_median"] - ev["recorded_cost_median"]) / ev["recorded_cost_median"]
                chk[f"cost_{st}_max_rel_err"] = abs(ev["cost_max"] - ev["recorded_cost_max"]) / ev["recorded_cost_max"]
            for row in ev["rows"]:
                nb = row.pop("nearest_partner_groups")
                C.append(dict(key, state=st, rejection_cost=ev["rejection_cost"], cost_scale=ev["cost_scale"], **row,
                              nearest=";".join(f"{k}:{v:.3f}" for k, v in sorted(nb.items())),
                              nn_dist_median=r[f"nn_dist_{st}"][row["side"]].get(row["group"], np.nan)))
        K.append(chk)
    for name, rows in (("states", S), ("groups", G), ("block", B), ("cost", C), ("checks", K)):
        pd.DataFrame(rows).to_csv(a.out / f"emerged_{name}.tsv", sep="\t", index=False)
        print(name, len(rows))


if __name__ == "__main__":
    main()

"""Pre-submission check of the Phase 2 code on one selection unit (L5 rep1 population_emerged), against stored fits:
  cot_uot    config_selection_20261219/out_full row of the selected configuration (same fit path): per-cell gates and
             every unified value
  cot_bot    no stored reference (W_full + min was never run on the balanced backbone): runs, gates and values listed
  classical  splatter_n5000 S1 row, cost C2 (same path): transported mass, correct-group share, marginal error and the
             transported shares of shared / unmatched cells per side, per solver
  natives    cell_mass_natives_20261218 (moscot balanced / temporal, CINEMA-OT x2, WOT) and cell_mass_cutoff_20261217
             (moscot unbalanced) refits: per-cell mass on the common scale

    python p2_check.py --check CHECK_OUT --bench BENCH_ROOT --out OUT_DIR
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

UNIT = "L5_batch_perturb_imbalance__rep1__population_emerged"
PAIR = "N5000_rep1_L2_depth_dropout_population_emerged"
SEL = "ranknm512-expected__none__scale__cos__pca50"


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--check", type=Path, required=True)
    p.add_argument("--bench", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rows_dir = a.check / "rows" / UNIT
    res = []
    for k in sorted(x.name for x in rows_dir.iterdir()):
        d = rows_dir / k
        st = next((f for f in ("DONE", "FAILED", "TIMEOUT", "ERROR") if (d / f).exists()), "missing")
        sec = (d / "seconds.txt").read_text().strip() if (d / "seconds.txt").exists() else ""
        res.append({"kind": k, "status": st, "seconds": sec,
                    "error": (d / "ERROR").read_text().strip().splitlines()[-1][:200] if st == "ERROR" else ""})
    pd.DataFrame(res).to_csv(a.out / "CHECK_status.tsv", sep="\t", index=False)
    print(pd.DataFrame(res).to_string(index=False))
    cmp = []
    # ConfidenceOT-UOT vs the selection run (same configuration, same unit)
    ref = a.bench / "config_selection_20261219" / "out_full" / "rows" / UNIT / SEL
    new = rows_dir / "cot_uot"
    if (new / "DONE").exists():
        ca, cb = pd.read_csv(new / "cell_confidence.csv.gz"), pd.read_csv(ref / "cell_confidence.csv.gz")
        m = ca.merge(cb, on=["method", "side", "observation_id"], suffixes=("_n", "_r"))
        ua, ub = pd.read_csv(new / "unified_per_fit.tsv", sep="\t"), pd.read_csv(ref / "unified_per_fit.tsv", sep="\t")
        ua["m"] = np.where(ua.method.str.contains("M4-R"), "M4-R", "M4-E")
        u = ua.merge(ub, left_on=["m", "metric", "side"], right_on=["method", "metric", "side"], suffixes=("_n", "_r"))
        cmp.append({"kind": "cot_uot", "reference": str(ref), "cells": len(m), "cells_gate_differ": int((m.rejected_n != m.rejected_r).sum()),
                    "max_abs_diff_values": float(np.nanmax([(u.value_n - u.value_r).abs().max(), (u.f1_n - u.f1_r).abs().max(),
                                                            (u.cmr_n - u.cmr_r).abs().max()]))})
    if (rows_dir / "cot_bot" / "DONE").exists():
        u = pd.read_csv(rows_dir / "cot_bot" / "unified_per_fit.tsv", sep="\t")
        rec = json.loads((rows_dir / "cot_bot" / "record.json").read_text())
        cmp.append({"kind": "cot_bot", "reference": "none", "backbone_in_fit_args": "--backbone" in rec.get("fit_args", []),
                    "values": "; ".join(f"{r.method}/{r.metric}/{r.side}={r.value:.4f}" for r in u.itertuples() if r.primary)})
    # classical vs S1 C2
    s1 = pd.read_csv(a.bench / "splatter_n5000" / "rows" / f"s1__L5_batch_perturb_imbalance__{PAIR}__C2" / "metrics.tsv", sep="\t")
    d = rows_dir / "classical"
    if (d / "unified_per_fit.tsv").exists():
        cells = pd.read_csv(d / "cell_mass.tsv.gz", sep="\t")
        rec = json.loads((d / "record.json").read_text())
        for s, name in (("emd", "Exact BOT"), ("sinkhorn", "Entropic BOT"), ("uot", "Entropic UOT")):
            r = s1[s1.solver == s].iloc[0]
            M = pd.read_csv(d / f"group_mass_{s}.tsv", sep="\t", index_col=0)
            tot = M.values.sum(); same = sum(M.loc[g, g] for g in M.index if g in M.columns)
            c = cells[cells.method == name]
            row = {"kind": f"classical/{s}", "reference": "S1 C2 row",
                   "d_transported_mass": abs(tot - r.transported_mass), "d_correct_mass": abs(same / tot - r.correct_mass)}
            for side in ("source", "target"):
                x = c[c.side == side]
                for lab, msk in (("shared", ~x.should_reject), ("unmatched", x.should_reject)):
                    ref_v = r.get(f"transported_share_{lab}_{side}", np.nan)
                    if msk.any() and pd.notna(ref_v):
                        row[f"d_share_{lab}_{side}"] = abs(x.mass[msk].mean() - ref_v)
            row["marginal_error_new"] = rec["solvers"][s].get("marginal_error"); row["marginal_error_stored"] = r.marginal_error
            cmp.append(row)
    # natives vs per-cell refits
    for kind, root in (("moscot_bal", "cell_mass_natives_20261218"), ("moscot_temporal", "cell_mass_natives_20261218"),
                       ("cinemaot_tutorial", "cell_mass_natives_20261218"), ("cinemaot_default", "cell_mass_natives_20261218"),
                       ("wot", "cell_mass_natives_20261218"), ("moscot_unbal", "cell_mass_cutoff_20261217")):
        d = rows_dir / kind
        f = a.bench / root / "rows" / f"{kind}__L5_batch_perturb_imbalance__rep1__{PAIR}" / "cell_mass.tsv.gz"
        if not (d / "cell_mass.tsv.gz").exists() or not f.exists():
            cmp.append({"kind": kind, "reference": str(f), "note": "missing output or reference"}); continue
        x, y = pd.read_csv(d / "cell_mass.tsv.gz", sep="\t"), pd.read_csv(f, sep="\t")
        m = x.merge(y, on=["side", "observation_id"], suffixes=("_n", "_r"))
        cmp.append({"kind": kind, "reference": str(f), "cells": len(m), "max_abs_diff_mass": float((m.mass_n - m.mass_r).abs().max()),
                    "cells_label_differ": int((m.rejected_n != m.rejected_r).sum())})
    c = pd.DataFrame(cmp)
    c.to_csv(a.out / "CHECK_vs_stored.tsv", sep="\t", index=False)
    print(c.T.to_string())


if __name__ == "__main__":
    main()

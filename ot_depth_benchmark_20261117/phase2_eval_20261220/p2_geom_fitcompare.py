"""Controlled geometry comparison (user 2026-12-28, item 5): the same aligned OT parameters, device and environment,
only the coordinates differ.

  G  out_aligned_v1/rows/<unit>/<kind>            job 1263814, geometry rebuilt in the GPU env
  P  out_aligned_geomcheck_v1/rows/<unit>/<kind>  job 1284993, frozen Phase 2 coordinates (P-env dump)

The 3 units were fixed before the fits by a rule stated in advance (largest full-cost relative Frobenius difference among
the 24 units whose anchors differ). Note that epsilon and lambda are 1e-2 / 0.19 x mean(C) of the geometry each fit
used, so they differ by the cost-mean difference; that is part of the geometry effect, not a parameter change.

Per (unit, kind): M4-E per-cell gate flips per side, decision-cost differences, Rejection F1 / FRR per side (effective
rule, from unified_per_fit.tsv), Matching accuracy (TP_m / M_eval), rejection cost c, epsilon, lambda, convergence.

  python p2_geom_fitcompare.py --g ROWS_G --p ROWS_P --out GEOMETRY_FIT_COMPARE.tsv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "figure2_splatter"))
import supp3_aligned as s3  # noqa: E402

COLS = ["rejection_f1_source", "rejection_f1_target", "frr_source", "frr_target", "frr_pooled", "matching_accuracy",
        "TP_m", "M_eval", "rejection_cost", "epsilon", "lambda", "cost_mean", "outer_converged", "inner_converged",
        "calibration_m4e_inference_valid"]


def gates(d: Path) -> pd.DataFrame:
    c = pd.read_csv(d / "cell_confidence.csv.gz", usecols=["method", "side", "observation_id", "rejected",
                                                             "decision_cost"])
    return c[c.method == "M4-E"].set_index(["side", "observation_id"])


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--g", type=Path, required=True); p.add_argument("--p", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    P = s3.read_rows(a.p).set_index(["level", "replicate", "case", "kind"])
    G = s3.read_rows(a.g).set_index(["level", "replicate", "case", "kind"]).loc[P.index]
    out = []
    for k in P.index:
        unit = f"{k[0]}__rep{k[1]}__{k[2]}"
        gp, gg = gates(a.p / unit / k[3]), gates(a.g / unit / k[3])
        assert gp.index.equals(gg.index), unit
        rec = dict(zip(["level", "replicate", "case", "kind"], k)) | {"status_P": P.loc[k, "status"],
                                                                     "status_G": G.loc[k, "status"]}
        for s in ("source", "target"):
            x, y = gp.loc[s], gg.loc[s]
            rec |= {f"cells_{s}": len(x), f"rejected_P_{s}": int(x.rejected.sum()), f"rejected_G_{s}": int(y.rejected.sum()),
                    f"gate_flips_{s}": int((x.rejected != y.rejected).sum()),
                    f"decision_cost_maxabs_{s}": float(np.abs(x.decision_cost - y.decision_cost).max())}
        for c in COLS:
            rec |= {f"{c}_P": P.loc[k, c], f"{c}_G": G.loc[k, c]}
            if c not in ("outer_converged", "inner_converged", "calibration_m4e_inference_valid"):
                rec[f"{c}_diff"] = float(P.loc[k, c]) - float(G.loc[k, c])
        out.append(rec)
    t = pd.DataFrame(out)
    t.to_csv(a.out, sep="\t", index=False)
    show = ["level", "replicate", "case", "kind", "gate_flips_source", "gate_flips_target", "rejected_P_target",
            "rejected_G_target", "rejection_f1_source_diff", "rejection_f1_target_diff", "frr_source_diff",
            "frr_target_diff", "matching_accuracy_diff", "rejection_cost_diff", "epsilon_diff", "outer_converged_P",
            "outer_converged_G", "calibration_m4e_inference_valid_P", "calibration_m4e_inference_valid_G"]
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(t[show].T.to_string())


if __name__ == "__main__":
    main()

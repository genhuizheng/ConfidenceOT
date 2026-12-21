"""Input audit of the full-cell application rerun (user 2026-12-20): for every dataset and unit, the cells of each side
as written for the OT fit, next to the preparation script's own count of the sample before any cap (units.tsv
*_all), so a hidden cap or filter shows up as a difference.

    python -I 03_audit_inputs.py --inputs ROOT/inputs --out ROOT/audit

Writes audit/INPUT_AUDIT_units.tsv (one row per unit) and audit/INPUT_AUDIT_samples.tsv (one row per distinct input
sample file: cells, genes, integer counts). Reads h5ad files in backed mode; nothing is changed.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    import anndata as ad
    a.out.mkdir(parents=True, exist_ok=True)
    rows, samples, seen = [], [], {}
    for man in sorted(a.inputs.glob("*/manifest.csv")):
        ds = man.parent.name
        m = pd.read_csv(man)
        prep = man.parent / "prep" / "units.tsv"
        pu = pd.read_csv(prep, sep="\t").set_index("pair_id") if prep.exists() else None
        for i, r in m.iterrows():
            rec = {"dataset": ds, "unit": r.pair_id, "manifest_index": i, "eligible": r.get("eligible", True)}
            for side in ("source", "target"):
                f = str(r[f"{side}_h5ad"])
                if f not in seen:
                    A = ad.read_h5ad(f, backed="r")
                    X = A.X[: min(500, A.n_obs)]
                    v = X.data if hasattr(X, "data") else np.asarray(X).ravel()
                    seen[f] = {"cells": A.n_obs, "genes": A.n_vars, "integer_counts_first_500_cells": bool(np.allclose(v, np.round(v)) and (v >= 0).all())}
                    A.file.close()
                    samples.append({"dataset": ds, "file": f, **seen[f]})
                rec[f"{side}_cells_ot_input"] = seen[f]["cells"]
                rec[f"{side}_genes"] = seen[f]["genes"]
                if pu is not None and r.pair_id in pu.index:
                    for k in (f"{side}_all", f"{side}_cells"):
                        if k in pu:
                            rec[f"{side}_prep_{k.split('_', 1)[1]}"] = pu.loc[r.pair_id, k]
            if pu is not None and f"source_all" in pu and r.pair_id in pu.index:
                rec["cells_equal_prep_all"] = bool(rec["source_cells_ot_input"] == pu.loc[r.pair_id, "source_all"]
                                                   and rec["target_cells_ot_input"] == pu.loc[r.pair_id, "target_all"])
            rows.append(rec)
        if pu is not None:   # units the preparation listed but did not form (zero cells on a side)
            for u in sorted(set(pu.index) - set(m.pair_id)):
                rows.append({"dataset": ds, "unit": u, "eligible": False, "note": "not formed in preparation (units.tsv)"})
    U = pd.DataFrame(rows); S = pd.DataFrame(samples)
    U.to_csv(a.out / "INPUT_AUDIT_units.tsv", sep="\t", index=False)
    S.to_csv(a.out / "INPUT_AUDIT_samples.tsv", sep="\t", index=False)
    print(U.groupby("dataset").agg(units=("unit", "size"), source_cells=("source_cells_ot_input", "sum"),
                                   target_cells=("target_cells_ot_input", "sum")).to_string())
    if "cells_equal_prep_all" in U:
        bad = U[U.cells_equal_prep_all.eq(False)]
        print("units whose OT input differs from the preparation's sample count:", len(bad))
        if len(bad):
            print(bad.to_string())


if __name__ == "__main__":
    main()

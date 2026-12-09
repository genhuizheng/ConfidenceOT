"""Export the raw counts of the 9 L23 CRISPR lineage units for the moscot baseline (user 2026-12-08: "moscot写好脚本").
Runs in the otbench environment (it needs the v3 worker); 03_fit_moscot.py then runs in the moscot environment.

    python lineage_validation/baseline_ot_clade_20261208/02_export_units.py --units UNITS.tsv --out EXPORT [--unit-ids ...]

Each unit is loaded by the v3 worker's own Inputs (realdata_benchmark/v3_grid/worker.py), so these are exactly the
cells and raw counts the ConfidenceOT rows read. Writes EXPORT/<unit>/{source,target}.h5ad (X = raw counts, CSR,
float32; obs_names = cell ids; var_names = genes) and EXPORT/<unit>/export.json. Skips a unit whose export exists.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(os.environ.get("CONFIDENCEOT_REPO") or Path(__file__).resolve().parents[2])
_s = importlib.util.spec_from_file_location("v3_worker_export", REPO / "realdata_benchmark" / "v3_grid" / "worker.py")
W = importlib.util.module_from_spec(_s); _s.loader.exec_module(W)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--units", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--unit-ids", nargs="*", default=None, help="default: every L23 unit of UNITS.tsv")
    a = ap.parse_args()
    import anndata as ad
    import scipy.sparse as sp
    units = pd.read_csv(a.units, sep="\t", dtype={"mouse": str})
    ids = a.unit_ids or units.loc[units.level == "L23", "unit_id"].tolist()
    inputs = W.Inputs()
    for u in ids:
        d = a.out / u
        if (d / "export.json").exists():
            print(f"{u}: exists, skipped", flush=True); continue
        v = inputs.get(pd.Series({"unit_id": u, "dataset": "kp", "units": str(a.units)}))
        d.mkdir(parents=True, exist_ok=True)
        rec = {"unit": u}
        for side, A in (("source", v["S"]), ("target", v["T"])):
            B = ad.AnnData(X=sp.csr_matrix(A.X, dtype=np.float32), obs=pd.DataFrame(index=A.obs_names.astype(str)),
                           var=pd.DataFrame(index=A.var_names.astype(str)))
            if B.obs_names.has_duplicates:
                raise SystemExit(f"{u} {side}: duplicate cell ids")
            B.write_h5ad(d / f"{side}.h5ad", compression="gzip")
            rec[f"n_{side}"], rec[f"n_genes_{side}"] = int(B.n_obs), int(B.n_vars)
        (d / "export.json").write_text(json.dumps(rec, indent=1))
        print(rec, flush=True)


if __name__ == "__main__":
    main()

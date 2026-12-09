"""moscot baseline on one exported L23 unit (user 2026-12-08). Runs in the moscot environment (otdb_moscot: moscot 0.4.3,
ott-jax 0.5.2, jax 0.6.2).

    <otdb_moscot python> lineage_validation/baseline_ot_clade_20261208/03_fit_moscot.py --unit EXPORT/<unit> \
        --method moscot_bal|moscot_unbal --out FITS

The fit is ot_depth_benchmark_20261117/run_external.py's run_moscot, imported, not copied, so the protocol is the one
already used in the Splatter external-method benchmark (METHOD_PREPROCESSING.md, moscot tutorial 700):
    input        log1p CP10k of the raw counts, sc.pp.pca 50 components, SinkhornProblem(key="side",
                 joint_attr="X_pca", policy="explicit"), squared Euclidean cost
    moscot_bal   solve(epsilon=1e-3, tau_a=1.0, tau_b=1.0, scale_cost="mean")   (balanced; moscot defaults)
    moscot_unbal solve(epsilon=1e-2, tau_a=0.95, tau_b=0.95)                     (tutorial 700 unbalanced)
Genes: the intersection of the two sides. moscot has no rejection gate; for the clade readout every cell counts as
retained (04_score_moscot.py). Neither CRISPR data nor clades are read here.

Writes FITS/<unit>/<method>/coupling.npz (coupling float32, source_ids, target_ids) and run.json (converged, seconds,
row / column mass, shapes); a failure writes FAILED with the traceback. Skips a finished fit.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(os.environ.get("CONFIDENCEOT_REPO") or Path(__file__).resolve().parents[2])
sys.path.insert(0, str(REPO / "ot_depth_benchmark_20261117"))
_s = importlib.util.spec_from_file_location("run_external_moscot", REPO / "ot_depth_benchmark_20261117" / "run_external.py")
RE = importlib.util.module_from_spec(_s); _s.loader.exec_module(RE)


def joint(unit: Path):
    import anndata as ad
    import scipy.sparse as sp
    S, T = ad.read_h5ad(unit / "source.h5ad"), ad.read_h5ad(unit / "target.h5ad")
    genes = S.var_names.intersection(T.var_names)
    X = sp.vstack([sp.csr_matrix(S[:, genes].X, dtype=np.float32), sp.csr_matrix(T[:, genes].X, dtype=np.float32)], format="csr")
    n = S.n_obs
    obs = pd.DataFrame({"side": pd.Categorical(["src"] * n + ["tgt"] * T.n_obs, categories=["src", "tgt"]),
                        "day": [0.0] * n + [1.0] * T.n_obs},
                       index=[f"s{i}" for i in range(n)] + [f"t{j}" for j in range(T.n_obs)])
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes.astype(str))), S.obs_names.to_numpy(str), T.obs_names.to_numpy(str)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--unit", type=Path, required=True)
    ap.add_argument("--method", choices=("moscot_bal", "moscot_unbal"), required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    d = a.out / a.unit.name / a.method
    if (d / "coupling.npz").exists():
        print(f"{d}: done, skipped"); return
    d.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    try:
        A, sid, tid = joint(a.unit)
        P, extra = RE.run_moscot(A, a.method)
        P = np.asarray(P, dtype=np.float64)
        if P.shape != (len(sid), len(tid)):
            raise SystemExit(f"coupling {P.shape} != {len(sid)} x {len(tid)}")
        rec = {"unit": a.unit.name, "method": a.method, "n_source": len(sid), "n_target": len(tid), "n_genes": int(A.n_vars),
               "finite": bool(np.isfinite(P).all()), "total_mass": float(P.sum()),
               "row_mass_min": float(P.sum(1).min()), "row_mass_max": float(P.sum(1).max()),
               "col_mass_min": float(P.sum(0).min()), "col_mass_max": float(P.sum(0).max()),
               "seconds": time.time() - t0, **extra}
        np.savez_compressed(d / "coupling.npz", coupling=P.astype(np.float32), source_ids=sid, target_ids=tid)
        (d / "run.json").write_text(json.dumps(rec, indent=1))
        print(rec, flush=True)
    except BaseException:
        (d / "FAILED").write_text(traceback.format_exc())
        raise


if __name__ == "__main__":
    main()

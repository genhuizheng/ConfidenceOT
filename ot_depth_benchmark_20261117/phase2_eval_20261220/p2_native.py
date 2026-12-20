"""One native-pipeline fit for Phase 2, run with the method's own environment python (-I).

    <env python> -I p2_native.py --kind KIND --source S.h5ad --target T.h5ad --truth population_truth.tsv --out DIR

The fit is run_external.py's, unchanged (load, run_moscot / run_cinemaot / run_wot with the authors' preprocessing and
settings; WOT seed 20261118, run_external's default). The plan is put on the common scale exactly as
cell_mass_natives_20261218/cell_mass_row.py does (WOT: pi / n; every other method already is).
Writes DIR/cell_mass.tsv.gz (side, observation_id, group, should_reject, mass r = n * row sum or m * column sum),
DIR/group_mass_common.tsv (source group x target group, common scale), DIR/metrics.tsv (run_external.coupling_metrics on
the raw plan + the method's own diagnostics) and DIR/native.json (diagnostics). The coupling itself is not stored.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH))
sys.path.insert(0, str(BENCH / "cell_mass_natives_20261218"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", required=True, choices=("moscot_bal", "moscot_temporal", "moscot_unbal", "cinemaot_tutorial",
                                                       "cinemaot_default", "wot"))
    ap.add_argument("--source", required=True); ap.add_argument("--target", required=True); ap.add_argument("--truth", required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    import cell_mass_row as cm            # its external(): run_external.load + the method, and the common-scale rule
    t0 = time.time()
    P, Pc, s_ids, t_ids, gs, gt, rs, rt, new, sel, extra = cm.external(a.kind, {"source": a.source, "target": a.target,
                                                                              "truth": a.truth})
    finite = bool(np.isfinite(Pc).all())
    cm.cell_table(Pc, s_ids, t_ids, gs, gt, rs, rt).to_csv(a.out / "cell_mass.tsv.gz", sep="\t", index=False)
    pd.DataFrame(Pc, index=gs, columns=gt).T.groupby(level=0).sum().T.groupby(level=0).sum().to_csv(
        a.out / "group_mass_common.tsv", sep="\t")
    n = len(s_ids)
    row ={"method": a.kind, "transported_mass_raw": float(P.sum()), "transported_mass_common": float(Pc.sum())} | \
          {k: (v if isinstance(v, (bool, int, float, str)) else str(v)) for k, v in extra.items()}
    pd.DataFrame([row]).to_csv(a.out / "metrics.tsv", sep="\t", index=False)
    info = {k: (v if isinstance(v, (bool, int, float, str)) else str(v)) for k, v in extra.items()}
    info |= {"kind": a.kind, "finite": finite, "seconds": round(time.time() - t0, 1), "python": sys.executable,
             "transported_mass_raw": float(P.sum()), "transported_mass_common": float(Pc.sum()), "n_source": n,
             "n_target": len(t_ids)}
    (a.out / "native.json").write_text(json.dumps(info, indent=1))
    print(a.kind, "ok", f"{info['seconds']}s")
    sys.exit(0 if finite else 3)


if __name__ == "__main__":
    main()

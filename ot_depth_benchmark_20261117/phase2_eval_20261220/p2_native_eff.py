"""Refit of one Phase 2 native-pipeline row, to score its effective (retained x retained) coupling (user 2026-12-21:
unified effective coupling; the original native plans were never stored, p2_native.py line 10).

    <env python> -I p2_native_eff.py --kind KIND --source S.h5ad --target T.h5ad --truth population_truth.tsv
                                     --stored OLD_ROW_DIR --out DIR

The fit is exactly p2_native.py's: cell_mass_row.external (run_external.load + run_moscot / run_cinemaot / run_wot with
the authors' preprocessing and settings, WOT seed 20261118), the same data files, the same common scale (WOT: pi / n).
Nothing is tuned. From the plan Pc (common scale, a_i = 1/n, b_j = 1/m):
    r_i = n * sum_j Pc_ij,  r_j = m * sum_i Pc_ij,  delta_i = [r_i >= 0.5],  eta_j = [r_j >= 0.5]   (unified_metrics)
    pi_eff = diag(delta) Pc diag(eta)        (no renormalisation)
Writes DIR/cell_mass.tsv.gz (as p2_native.py), DIR/group_mass_common.tsv (whole plan, as p2_native.py),
DIR/group_mass_eff.tsv (pi_eff, source group x target group), DIR/native.json and DIR/check.json: the refit compared
with the stored row (per-cell r: max |diff|, number of cells whose r < 0.5 label differs; group mass: max |diff|).
The coupling itself is not stored.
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
CUTOFF = 0.5


def group_mass(P, gs, gt) -> pd.DataFrame:
    return pd.DataFrame(P, index=gs, columns=gt).T.groupby(level=0).sum().T.groupby(level=0).sum()


def compare(cells: pd.DataFrame, M: pd.DataFrame, stored: Path, cell_file: str, method: str | None) -> dict:
    """Refit vs stored row: per-cell r and its r < 0.5 label, and the whole-plan group mass."""
    old = pd.read_csv(stored / cell_file, sep="\t")
    if method is not None and "method" in old:
        old = old[old.method == method]
    out = {}
    for side in ("source", "target"):
        a = cells[cells.side == side].reset_index(drop=True)
        b = old[old.side == side].reset_index(drop=True)
        assert list(a.observation_id) == list(b.observation_id), (side, stored)
        out[f"max_abs_diff_r_{side}"] = float(np.abs(a.mass.to_numpy(float) - b.mass.to_numpy(float)).max())
        out[f"label_flips_{side}"] = int(((a.mass.to_numpy(float) < CUTOFF) != (b.mass.to_numpy(float) < CUTOFF)).sum())
    return out


def compare_group(M: pd.DataFrame, stored_file: Path) -> float:
    S = pd.read_csv(stored_file, sep="\t", index_col=0)
    S.index = S.index.astype(str); S.columns = S.columns.astype(str)
    S = S.reindex(index=M.index, columns=M.columns)
    return float(np.abs(M.to_numpy(float) - S.to_numpy(float)).max())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", required=True, choices=("moscot_bal", "moscot_temporal", "moscot_unbal", "cinemaot_tutorial",
                                                       "cinemaot_default", "wot"))
    ap.add_argument("--source", required=True); ap.add_argument("--target", required=True); ap.add_argument("--truth", required=True)
    ap.add_argument("--stored", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    import cell_mass_row as cm
    t0 = time.time()
    P, Pc, s_ids, t_ids, gs, gt, rs, rt, new, sel, extra = cm.external(a.kind, {"source": a.source, "target": a.target,
                                                                              "truth": a.truth})
    Pc = np.asarray(Pc, np.float64)
    finite = bool(np.isfinite(Pc).all())
    n, m = Pc.shape
    cells = cm.cell_table(Pc, s_ids, t_ids, gs, gt, rs, rt)
    cells.to_csv(a.out / "cell_mass.tsv.gz", sep="\t", index=False)
    M = group_mass(Pc, gs, gt)
    M.to_csv(a.out / "group_mass_common.tsv", sep="\t")
    keep_s, keep_t = Pc.sum(1) * n >= CUTOFF, Pc.sum(0) * m >= CUTOFF
    Me = group_mass(Pc * np.outer(keep_s, keep_t), gs, gt)
    Me.to_csv(a.out / "group_mass_eff.tsv", sep="\t")
    info = {k: (v if isinstance(v, (bool, int, float, str)) else str(v)) for k, v in extra.items()}
    info |= {"kind": a.kind, "finite": finite, "seconds": round(time.time() - t0, 1), "python": sys.executable,
             "transported_mass_raw": float(P.sum()), "transported_mass_common": float(Pc.sum()),
             "effective_mass_common": float(Me.to_numpy().sum()), "n_source": n, "n_target": m,
             "retained_source": int(keep_s.sum()), "retained_target": int(keep_t.sum())}
    (a.out / "native.json").write_text(json.dumps(info, indent=1))
    chk = compare(cells, M, a.stored, "cell_mass.tsv.gz", None)
    chk["max_abs_diff_group_mass"] = compare_group(M, a.stored / "group_mass_common.tsv")
    st = json.loads((a.stored / "native.json").read_text())
    chk["stored_transported_mass_common"] = st.get("transported_mass_common")
    chk["refit_transported_mass_common"] = float(Pc.sum())
    (a.out / "check.json").write_text(json.dumps(chk, indent=1))
    print(a.kind, "ok", f"{info['seconds']}s", json.dumps(chk))
    sys.exit(0 if finite else 3)


if __name__ == "__main__":
    main()

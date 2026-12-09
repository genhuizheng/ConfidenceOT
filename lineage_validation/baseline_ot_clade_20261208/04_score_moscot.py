"""met_cell_match for the moscot baseline fits (03_fit_moscot.py), read-only.

    python lineage_validation/baseline_ot_clade_20261208/04_score_moscot.py --fits FITS --bundles CRISPR_BUNDLES \
        --clades CELLS_TSV_GZ (--out OUT | --stdout)

The scoring is 01_score_level2_baselines.py's score() (30_'s met_cell_match and 10_'s same_clade_mass with every cell
retained, since moscot has no gate). The coupling's cell ids are checked against the bundle unit (n_source_v3 /
n_target_v3). A fit without coupling.npz is reported as missing (FAILED if it failed). Writes
OUT/met_cell_match_moscot.tsv; refuses to overwrite.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(os.environ.get("CONFIDENCEOT_REPO") or Path(__file__).resolve().parents[2])
_s = importlib.util.spec_from_file_location("score_level2_01", REPO / "lineage_validation" / "baseline_ot_clade_20261208" / "01_score_level2_baselines.py")
S01 = importlib.util.module_from_spec(_s); _s.loader.exec_module(S01)
METHODS = ("moscot_bal", "moscot_unbal")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fits", type=Path, required=True)
    ap.add_argument("--bundles", type=Path, required=True)
    ap.add_argument("--clades", type=Path, required=True)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--stdout", action="store_true")
    a = ap.parse_args()
    if not a.stdout:
        if a.out is None:
            raise SystemExit("--out or --stdout")
        if (a.out / "met_cell_match_moscot.tsv").exists():
            raise SystemExit(f"{a.out}/met_cell_match_moscot.tsv exists; not overwritten")
    c = pd.read_csv(a.clades, sep="\t", usecols=["cell", "family", "clade"], dtype=str)
    ok = ~c.clade.fillna("").isin(S01.S10.NO_CLADE)
    kp_map = dict(zip(c.cell[ok], c.family[ok] + "/" + c.clade[ok]))
    rows = []
    for ud in sorted(p for p in a.fits.iterdir() if p.is_dir()):
        b = pickle.load(open(a.bundles / f"{ud.name}.pkl", "rb"))
        for meth in METHODS:
            d = ud / meth
            base = {"unit": ud.name, "method": meth}
            if not (d / "coupling.npz").exists():
                rows.append(base | {"status": "FAILED" if (d / "FAILED").exists() else "missing"}); continue
            z = np.load(d / "coupling.npz", allow_pickle=True)
            P, sid, tid = z["coupling"].astype(np.float64), z["source_ids"].astype(str), z["target_ids"].astype(str)
            run = json.loads((d / "run.json").read_text())
            base |= {"n_source_v3": int(np.isin(sid, np.asarray(b["source_ids"]).astype(str)).sum()),
                     "n_target_v3": int(np.isin(tid, np.asarray(b["target_ids"]).astype(str)).sum()),
                     "converged": run.get("converged"), "total_mass": run.get("total_mass")}
            rows.append(base | S01.score(P, sid, tid, b, kp_map))
        print(ud.name, flush=True, file=sys.stderr)
    t = pd.DataFrame(rows)
    if a.stdout:
        with pd.option_context("display.width", 250, "display.max_columns", 30):
            print(t.to_string(index=False))
        return
    a.out.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out / "met_cell_match_moscot.tsv", sep="\t", index=False)
    print(f"{len(t)} rows -> {a.out}/met_cell_match_moscot.tsv")


if __name__ == "__main__":
    main()

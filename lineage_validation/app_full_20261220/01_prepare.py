"""Full-cell unit inputs for the applications that lineage_validation/app_search_20261117/06_prepare_tacc.py does not
write (user 2026-12-20: every application rerun with the benchmark-selected preprocessing, every cell, no cap).

    python -I 01_prepare.py larry_invitro --counts <counts_recovered.h5ad> --out ROOT/inputs
    python -I 01_prepare.py cancer --h5ad-root <cancer_pilots_20261201/h5ad> --out ROOT/inputs

Writes ROOT/inputs/<dataset>/inputs/<unit>__{source,target}.h5ad (integer counts; obs: sample_id, malignant =
"malignant" so every cell is in scope, and the labels used for scoring / figures only), ROOT/inputs/<dataset>/manifest.csv
(02_run_pair columns) and ROOT/inputs/<dataset>/prep/units.tsv (cells per side; every cell of the sample is kept).

larry_invitro  LARRY in vitro (Weinreb 2020), units of larry_20261112/02_prepare.py (day 2 -> day 4 / day 6 per starting
               population) without its 10,000 cap and without the informative-first order.
cancer         the units of cancer_pilots_20261201/02_four_methods.jobs() (Watermelon PC9, França 2024 Kuramochi acute /
               adapted and escalation, A375 and PC9 escalation, CLL ibrutinib) without its 4,000 subsample. CLL (user
               2026-12-20): every PBMC the authors deposited for the sample (GSE111014); our marker-based CLL B-cell call
               (obs cll_cell, broad_type, light_chain from 03_annotate_cll.py) is kept as a label only, never a filter.
No cell is dropped or reordered; the cell order is the order in the source h5ad.
"""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CANCER_DATASET = {"wm": "watermelon", "ku": "kuramochi_acute_adapted", "fk": "franca_kuramochi", "fa": "franca_a375",
                  "fp": "franca_pc9", "cll": "cll"}


def write_side(A, idx, unit, side, path, extra=None):
    B = A[idx].copy()
    o = B.obs.copy()
    for c in o.columns:
        if str(o[c].dtype) == "category":
            o[c] = o[c].astype(str)
    # an author column already named sample_id / malignant is kept, renamed author_<name> (job 1254485 failed on it)
    o = o.rename(columns={c: f"author_{c}" for c in ("sample_id", "malignant") if c in o.columns})
    o.insert(0, "malignant", "malignant"); o.insert(0, "sample_id", f"{unit}__{side}")
    if extra:
        for k, v in extra.items():
            o[k] = v
    o.index = [f"{unit}_{side}_{i}" for i in idx]
    B.obs = o; B.var_names = B.var_names.astype(str)
    B.write_h5ad(path, compression="gzip")


def check_counts(A, name):
    X = A.X
    v = X.data if hasattr(X, "data") else np.asarray(X).ravel()
    v = v[:2_000_000]
    if not np.allclose(v, np.round(v)) or (v < 0).any():
        raise SystemExit(f"{name}: X is not integer counts")


def larry_invitro(a):
    import anndata as ad
    A = ad.read_h5ad(a.counts)
    check_counts(A, "larry_invitro")
    o = A.obs
    time = o["Time point"].astype(float).astype(int).to_numpy()
    pop = np.where(o["Starting population"].astype(str).str.contains("Sca1+", regex=False), "LSK", "LK")
    clone = o["clone"].astype(int).to_numpy()
    d = a.out / "larry_invitro"; (d / "inputs").mkdir(parents=True, exist_ok=True); (d / "prep").mkdir(exist_ok=True)
    rows, man = [], []
    for p in ("LSK", "LK"):
        for day in (4, 6):
            u = f"LARRY_{p}_d2_to_d{day}"
            src = np.flatnonzero((pop == p) & (time == 2)); tgt = np.flatnonzero((pop == p) & (time == day))
            shared = (set(clone[src]) - {-1}) & (set(clone[tgt]) - {-1})
            for side, idx in (("source", src), ("target", tgt)):
                B = A[idx]
                ex = {"time": time[idx], "population": p, "cell_type": o["Cell type annotation"].astype(str).to_numpy()[idx],
                      "well": o["Well"].astype(str).to_numpy()[idx], "clone": clone[idx],
                      "library": o["Library"].astype(str).to_numpy()[idx]}
                Bo = ad.AnnData(X=B.X, obs=pd.DataFrame(ex), var=B.var)
                write_side(Bo, np.arange(len(idx)), u, side, d / "inputs" / f"{u}__{side}.h5ad")
            rows.append({"pair_id": u, "source_cells": len(src), "target_cells": len(tgt), "shared_clones": len(shared),
                         "cap": "none"})
            man.append({"pair_id": u, "dataset_id": "larry_invitro", "patient_id": p, "source_sample": f"{u}__source",
                        "target_sample": f"{u}__target", "source_h5ad": str(d / "inputs" / f"{u}__source.h5ad"),
                        "target_h5ad": str(d / "inputs" / f"{u}__target.h5ad"), "eligible": True})
            print(rows[-1], flush=True)
    pd.DataFrame(man).to_csv(d / "manifest.csv", index=False)
    pd.DataFrame(rows).to_csv(d / "prep" / "units.tsv", sep="\t", index=False)


def select(fm, A, rule):
    """02_four_methods.select, except CLL: every cell of the sample (no cll_cell filter; user 2026-12-20)."""
    if rule[0] == "cll_sample":
        return (A.obs["sample"].astype(str) == rule[1]).to_numpy()
    return fm.select(A, rule)


def cancer(a):
    import anndata as ad
    spec = importlib.util.spec_from_file_location("fm02", HERE.parent / "cancer_pilots_20261201" / "02_four_methods.py")
    fm = importlib.util.module_from_spec(spec); spec.loader.exec_module(fm)
    jobs = fm.jobs()
    cache = {}
    rows, man = {}, {}
    for job, (fname, rs, rt) in jobs.items():
        ds = CANCER_DATASET[job.split("_")[0]]
        if fname not in cache:
            cache.clear(); cache[fname] = ad.read_h5ad(a.h5ad_root / fname); check_counts(cache[fname], fname)
        A = cache[fname]
        ms, mt = select(fm, A, rs), select(fm, A, rt)
        d = a.out / ds; (d / "inputs").mkdir(parents=True, exist_ok=True); (d / "prep").mkdir(exist_ok=True)
        u = f"{ds}__{job}"
        if ms.sum() < 2 or mt.sum() < 2:
            rows.setdefault(ds, []).append({"pair_id": u, "source_cells": int(ms.sum()), "target_cells": int(mt.sum()),
                                            "formed": False, "cap": "none"})
            print("not formed", u, int(ms.sum()), int(mt.sum()), flush=True); continue
        for side, m in (("source", ms), ("target", mt)):
            write_side(A, np.flatnonzero(m), u, side, d / "inputs" / f"{u}__{side}.h5ad")
        rows.setdefault(ds, []).append({"pair_id": u, "source_cells": int(ms.sum()), "target_cells": int(mt.sum()),
                                        "formed": True, "cap": "none", "source_rule": "=".join(rs), "target_rule": "=".join(rt)})
        man.setdefault(ds, []).append({"pair_id": u, "dataset_id": ds, "patient_id": job, "source_sample": f"{u}__source",
                                       "target_sample": f"{u}__target",
                                       "source_h5ad": str(d / "inputs" / f"{u}__source.h5ad"),
                                       "target_h5ad": str(d / "inputs" / f"{u}__target.h5ad"), "eligible": True})
        print(rows[ds][-1], flush=True)
    for ds in rows:
        d = a.out / ds
        pd.DataFrame(man.get(ds, [])).to_csv(d / "manifest.csv", index=False)
        pd.DataFrame(rows[ds]).to_csv(d / "prep" / "units.tsv", sep="\t", index=False)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="what", required=True)
    s1 = sub.add_parser("larry_invitro"); s1.add_argument("--counts", type=Path, required=True); s1.add_argument("--out", type=Path, required=True)
    s2 = sub.add_parser("cancer"); s2.add_argument("--h5ad-root", type=Path, required=True); s2.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    {"larry_invitro": larry_invitro, "cancer": cancer}[a.what](a)


if __name__ == "__main__":
    main()

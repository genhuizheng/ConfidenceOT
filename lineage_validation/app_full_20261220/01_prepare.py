"""Full-cell unit inputs for the applications that lineage_validation/app_search_20261117/06_prepare_tacc.py does not
write (user 2026-12-20: every application rerun with the benchmark-selected preprocessing, every cell, no cap).

    python -I 01_prepare.py larry_invitro --counts <counts_recovered.h5ad> --out ROOT/inputs
    python -I 01_prepare.py cancer --h5ad-root <cancer_pilots_20261201/h5ad> --out ROOT/inputs
    python -I 01_prepare.py franca_pdx --h5ad-root <data/franca2024_pdx/h5ad> --out ROOT/inputs

Writes ROOT/inputs/<dataset>/inputs/<unit>__{source,target}.h5ad (integer counts; obs: sample_id, malignant =
"malignant" so every cell is in scope, and the labels used for scoring / figures only), ROOT/inputs/<dataset>/manifest.csv
(02_run_pair columns) and ROOT/inputs/<dataset>/prep/units.tsv (cells per side; every cell of the sample is kept).

larry_invitro  LARRY in vitro (Weinreb 2020), units of larry_20261112/02_prepare.py (day 2 -> day 4 / day 6 per starting
               population) without its 10,000 cap and without the informative-first order.
cancer         the units of cancer_pilots_20261201/02_four_methods.jobs() (Watermelon PC9, França 2024 Kuramochi acute /
               adapted and escalation, A375 and PC9 escalation, CLL ibrutinib) without its 4,000 subsample. CLL (user
               2026-12-20): every PBMC the authors deposited for the sample (GSE111014); our marker-based CLL B-cell call
               (obs cll_cell, broad_type, light_chain from 03_annotate_cll.py) is kept as a label only, never a filter.
franca_pdx     Franca et al. 2024 HGSOC PDX (GSE247690), written by 04_franca_pdx_convert.py. Replicates of one
               condition are pooled into one side; the 11 units are the paper's two designs (FRANCA_PDX_UNITS below),
               never a replicate-number match. Every authors' QC-passed cell is kept; the authors' G1 restriction is
               carried as the label is_g1, not applied.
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


# ------------------------------------------------------------------------------------------------------- franca_pdx
# Franca et al., Nature 2024, HGSOC PDX treated with talazoparib (GSE247690). The two experiments are kept apart.
# Persistence (dose response, NextSeq 500): vehicle V (V1, V2) and D1 0.13, D2 0.23, D3 0.33, D4 0.66 mg/kg, 2 mice
#   each, collected after 50-57 days of treatment; the vehicles at the humane endpoint. The dose pairs are a
#   correspondence between dose arms, not a time course: no mouse appears on both sides of any unit.
# Resistance (serial passaging, NovaSeq 6000): passage-1 vehicles V (V1, V2) and the relapsed, re-treated tumours
#   R1 (R1.1, R1.2); one R1 replicate was re-implanted for passage 2 (R2, not sequenced) and then passage 3, giving
#   R3 (R3.1, R3.2, talazoparib) and R3V (R3.V, vehicle). R3V is the vehicle arm of passage 3 inside the resistant
#   lineage, NOT the passage-1 vehicle, so V -> R3 and R3V -> R3 ask different questions and both are formed.
# Replicates of a condition are pooled into one side. The design pairs cohorts, not animals: a dose replicate is not
# the descendant of a particular vehicle mouse, so matching replicate numbers would invent a pairing.
FRANCA_PDX_CONDITIONS = {
    "per_V":   ("persistence", ["persistence_V1", "persistence_V2"]),
    "per_D1":  ("persistence", ["persistence_D11", "persistence_D12"]),
    "per_D2":  ("persistence", ["persistence_D21", "persistence_D22"]),
    "per_D3":  ("persistence", ["persistence_D31", "persistence_D32"]),
    "per_D4":  ("persistence", ["persistence_D41", "persistence_D42"]),
    "res_V":   ("resistance",  ["resistance_V1", "resistance_V2"]),
    "res_R1":  ("resistance",  ["resistance_R11", "resistance_R12"]),
    "res_R3":  ("resistance",  ["resistance_R31", "resistance_R32"]),
    "res_R3V": ("resistance",  ["resistance_R3V"]),
}
FRANCA_PDX_UNITS = [
    ("FrancaPDX_per_V_to_D1",   "per_V",   "per_D1",  "persistence", "primary",   "vehicle -> talazoparib 0.13 mg/kg"),
    ("FrancaPDX_per_V_to_D2",   "per_V",   "per_D2",  "persistence", "primary",   "vehicle -> talazoparib 0.23 mg/kg"),
    ("FrancaPDX_per_V_to_D3",   "per_V",   "per_D3",  "persistence", "primary",   "vehicle -> talazoparib 0.33 mg/kg"),
    ("FrancaPDX_per_V_to_D4",   "per_V",   "per_D4",  "persistence", "primary",   "vehicle -> talazoparib 0.66 mg/kg"),
    ("FrancaPDX_per_D1_to_D2",  "per_D1",  "per_D2",  "persistence", "auxiliary", "dose 0.13 -> 0.23 mg/kg (between dose arms, not time)"),
    ("FrancaPDX_per_D2_to_D3",  "per_D2",  "per_D3",  "persistence", "auxiliary", "dose 0.23 -> 0.33 mg/kg (between dose arms, not time)"),
    ("FrancaPDX_per_D3_to_D4",  "per_D3",  "per_D4",  "persistence", "auxiliary", "dose 0.33 -> 0.66 mg/kg (between dose arms, not time)"),
    ("FrancaPDX_res_V_to_R1",   "res_V",   "res_R1",  "resistance",  "primary",   "passage-1 vehicle -> passage-1 resistant"),
    ("FrancaPDX_res_V_to_R3",   "res_V",   "res_R3",  "resistance",  "primary",   "passage-1 vehicle -> passage-3 resistant"),
    ("FrancaPDX_res_R1_to_R3",  "res_R1",  "res_R3",  "resistance",  "primary",   "passage-1 resistant -> passage-3 resistant"),
    ("FrancaPDX_res_R3V_to_R3", "res_R3V", "res_R3",  "resistance",  "primary",   "passage-3 vehicle arm -> passage-3 treated, same lineage"),
]


def franca_pdx(a):
    """One side per condition: the condition's samples concatenated in the order of FRANCA_PDX_CONDITIONS, every
    authors' QC-passed cell, no cap and no subsample. A condition that is a side of several units is written once per
    unit, with identical cells and counts."""
    import anndata as ad
    ds = "franca_pdx"
    d = a.out / ds; (d / "inputs").mkdir(parents=True, exist_ok=True); (d / "prep").mkdir(exist_ok=True)
    sides, srows = {}, []
    for cond, (exp, samples) in FRANCA_PDX_CONDITIONS.items():
        parts = []
        for s in samples:
            A = ad.read_h5ad(a.h5ad_root / f"{s}.h5ad")
            check_counts(A, s)
            A.obs["source_h5ad"] = s
            parts.append(A)
        for B in parts[1:]:
            if not (B.var_names == parts[0].var_names).all():
                raise SystemExit(f"{cond}: gene order differs between samples")
        C = ad.concat(parts, join="outer", merge="same") if len(parts) > 1 else parts[0]
        if not C.obs_names.is_unique:
            raise SystemExit(f"{cond}: duplicate cell ids")
        C.obs["condition"] = cond
        C.obs["experiment"] = exp
        sides[cond] = C
        srows.append({"condition": cond, "experiment": exp, "samples": ",".join(samples), "cells": int(C.n_obs),
                      "genes": int(C.n_vars), "cells_g1": int(C.obs.is_g1.astype(bool).sum())})
        print(srows[-1], flush=True)
    rows, man = [], []
    for u, cs, ct, exp, kind, note in FRANCA_PDX_UNITS:
        S, T = sides[cs], sides[ct]
        for side, A in (("source", S), ("target", T)):
            write_side(A, np.arange(A.n_obs), u, side, d / "inputs" / f"{u}__{side}.h5ad")
        rows.append({"pair_id": u, "experiment": exp, "kind": kind, "comparison": note, "source_condition": cs,
                     "target_condition": ct, "source_cells": int(S.n_obs), "target_cells": int(T.n_obs),
                     "source_cells_g1": int(S.obs.is_g1.astype(bool).sum()),
                     "target_cells_g1": int(T.obs.is_g1.astype(bool).sum()), "cap": "none"})
        man.append({"pair_id": u, "dataset_id": ds, "patient_id": exp, "source_sample": f"{u}__source",
                    "target_sample": f"{u}__target", "source_h5ad": str(d / "inputs" / f"{u}__source.h5ad"),
                    "target_h5ad": str(d / "inputs" / f"{u}__target.h5ad"), "eligible": True})
        print(rows[-1], flush=True)
    pd.DataFrame(man).to_csv(d / "manifest.csv", index=False)
    pd.DataFrame(rows).to_csv(d / "prep" / "units.tsv", sep="\t", index=False)
    pd.DataFrame(srows).to_csv(d / "prep" / "conditions.tsv", sep="\t", index=False)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="what", required=True)
    s1 = sub.add_parser("larry_invitro"); s1.add_argument("--counts", type=Path, required=True); s1.add_argument("--out", type=Path, required=True)
    s2 = sub.add_parser("cancer"); s2.add_argument("--h5ad-root", type=Path, required=True); s2.add_argument("--out", type=Path, required=True)
    s3 = sub.add_parser("franca_pdx"); s3.add_argument("--h5ad-root", type=Path, required=True); s3.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    {"larry_invitro": larry_invitro, "cancer": cancer, "franca_pdx": franca_pdx}[a.what](a)


if __name__ == "__main__":
    main()

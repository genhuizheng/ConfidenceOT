"""L6 of the Splatter N = 5,000 benchmark: L5 + unequal cell numbers per side (user 2026-12-16).

    python build_l6.py build     --src-root SROOT --root ROOT [--reps 1 2 3]
    python build_l6.py worklists --root ROOT --code CODE --envs CODE/ot_depth_benchmark_20261117/tacc/external_envs.json

Design (README.md):
  L6 inherits every factor of L5 (target depth x 0.5, dropout on both sides, batch, Group1 perturbation, target
  proportions 0.40 / 0.25 / 0.15 / 0.12 / 0.08) and adds one: one side keeps a fraction f of its cells.
    f            0.75, 0.5, 0.25 (user 2026-12-16)
    smaller side source or target (both)
  The cells are the L5 cells of the same replicate and case (paired with L5): the smaller side is a subset drawn per
  population (stratified, so the composition of that side is unchanged; per-population counts by largest remainder of
  f x n_group, total round(f x n_side)), nested across f (the 0.25 subset lies inside the 0.5 subset, inside the 0.75
  subset: one random order per population, seed 20261216 + 1000 x replicate + case index + 10 x side index). The other
  side is the L5 file, copied byte for byte. Truth is the L5 truth restricted to the kept cells: nothing is relabelled.
  Every case of L5 (all_shared, population_lost, population_emerged, populations_disjoint) and replicates 1-3.
  Levels: L6_cells0p75_source, L6_cells0p5_source, L6_cells0p25_source, and the same with _target.

build writes ROOT/data/conditions/N5000/rep<r>/<level>/ in the layout of the L5 folder (manifest.csv, generation.json,
CONSTRUCTION_DONE, <pair_id>/{source.h5ad, target.h5ad, truth/, truth.csv.gz, readouts.json, SUBSAMPLE.json}). An
existing level folder is never overwritten.
worklists writes ROOT/{internal,external,cellot}/WORKLIST.tsv in the otdb_tacc.py row format:
  internal  unit x C1-C4, every solver of otdb_common.SOLVERS (run_splatter.fit_one, stage s1)
  external  unit x the 9 external methods of external_envs.json except CellOT (run_external.py)
  cellot    unit x CellOT (8 threads per row)
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

L5 = "L5_batch_perturb_imbalance"
FRACTIONS = (0.75, 0.5, 0.25)
SIDES = ("source", "target")
CASES = ("all_shared", "population_lost", "population_emerged", "populations_disjoint")
SEED = 20261216
COSTS = ("C1", "C2", "C3", "C4")


def ftag(f: float) -> str:
    return f"{f:g}".replace(".", "p")


def level_name(f: float, side: str) -> str:
    return f"L6_cells{ftag(f)}_{side}"


LEVELS = [level_name(f, s) for s in SIDES for f in FRACTIONS]


def alloc(counts: pd.Series, f: float) -> pd.Series:
    """Per-population counts: largest remainder of f x n_group, summing to round(f x n_side)."""
    total = int(round(f * counts.sum()))
    raw = f * counts.astype(float)
    k = np.floor(raw).astype(int)
    rem = raw - k
    extra = total - int(k.sum())
    if extra > 0:
        k[rem.sort_values(ascending=False, kind="stable").index[:extra]] += 1
    assert int(k.sum()) == total and (k <= counts).all()
    return k


def nested_subsets(groups: np.ndarray, seed: int) -> dict[float, np.ndarray]:
    """Boolean keep-masks for every f, stratified by population and nested across f."""
    rng = np.random.default_rng(seed)
    g = pd.Series(groups)
    counts = g.value_counts().sort_index()
    order = {k: rng.permutation(np.flatnonzero(groups == k)) for k in counts.index}
    masks = {}
    for f in sorted(FRACTIONS, reverse=True):
        k = alloc(counts, f)
        m = np.zeros(len(groups), bool)
        for grp, n in k.items():
            m[order[grp][:n]] = True
        masks[f] = m
    fs = sorted(FRACTIONS)
    for a, b in zip(fs, fs[1:]):
        assert not (masks[a] & ~masks[b]).any(), "subsets are not nested"
    return masks


def medians(adata) -> dict:
    X = adata.X
    nc = np.asarray(X.sum(1)).ravel()
    nf = np.asarray((X > 0).sum(1)).ravel()
    return {"n_cells": int(adata.n_obs), "median_nCount": float(np.median(nc)), "median_nFeature": float(np.median(nf)),
            "min_nFeature": int(nf.min())}


def build(a) -> None:
    import anndata as ad
    for rep in a.reps:
        src = a.src_root / "conditions" / "N5000" / f"rep{rep}" / L5
        if not (src / "CONSTRUCTION_DONE").exists():
            sys.exit(f"L5 conditions missing: {src}")
        man = pd.read_csv(src / "manifest.csv")
        assert sorted(man.biological_case) == sorted(CASES), man.biological_case.tolist()
        dest_rep = a.root / "data" / "conditions" / "N5000" / f"rep{rep}"
        for lv in LEVELS:
            if (dest_rep / lv).exists():
                sys.exit(f"{dest_rep / lv} exists; not overwritten (use a new root)")
        rows = {lv: [] for lv in LEVELS}
        for r in man.itertuples():
            ci = CASES.index(r.biological_case)
            pdir = src / r.pair_id
            truth = pd.read_csv(pdir / "truth" / "population_truth.tsv", sep="\t")
            sides = {"source": ad.read_h5ad(pdir / "source.h5ad"), "target": ad.read_h5ad(pdir / "target.h5ad")}
            for si, side in enumerate(SIDES):
                A = sides[side]
                grp = A.obs.group.astype(str).to_numpy()
                tside = truth[truth.side == side].set_index("observation_id").loc[A.obs_names]
                assert (tside.group.astype(str).to_numpy() == grp).all(), "truth and h5ad groups differ"
                masks = nested_subsets(grp, SEED + 1000 * rep + ci + 10 * si)
                for f in FRACTIONS:
                    lv = level_name(f, side)
                    out = dest_rep / lv / r.pair_id
                    (out / "truth").mkdir(parents=True)
                    keep = masks[f]
                    sub = A[keep].copy()
                    sub.write_h5ad(out / f"{side}.h5ad")
                    other = "target" if side == "source" else "source"
                    shutil.copy2(pdir / f"{other}.h5ad", out / f"{other}.h5ad")
                    kept_ids = set(sub.obs_names)
                    t = truth[(truth.side != side) | truth.observation_id.isin(kept_ids)]
                    assert (t.side == side).sum() == keep.sum()
                    t.to_csv(out / "truth" / "population_truth.tsv", sep="\t", index=False)
                    for extra in sorted((pdir / "truth").glob("*")):
                        if extra.name != "population_truth.tsv":
                            shutil.copy2(extra, out / "truth" / extra.name)
                    t[["side", "group", "should_reject"]].to_csv(out / "truth.csv.gz", index=False)
                    ro = json.loads((pdir / "readouts.json").read_text())
                    S = sub if side == "source" else sides["source"]
                    T = sub if side == "target" else sides["target"]
                    ro["l6"] = {"inherits": L5, "fraction": f, "smaller_side": side, "source": medians(S), "target": medians(T),
                                "note": "source / target medians recomputed on the L6 cells; the other readouts are L5's"}
                    (out / "readouts.json").write_text(json.dumps(ro, indent=1))
                    per_group = pd.Series(grp[keep]).value_counts().sort_index().to_dict()
                    (out / "SUBSAMPLE.json").write_text(json.dumps({
                        "from": str(pdir), "smaller_side": side, "fraction": f, "seed": SEED + 1000 * rep + ci + 10 * si,
                        "n_before": int(A.n_obs), "n_after": int(keep.sum()), "per_group_after": per_group,
                        "per_group_before": pd.Series(grp).value_counts().sort_index().to_dict(),
                        "kept_observation_ids": sorted(kept_ids)}, indent=1))
                    row = r._asdict(); row.pop("Index")
                    row["source_h5ad"] = str(out / "source.h5ad"); row["target_h5ad"] = str(out / "target.h5ad")
                    row["truth_csv"] = str(out / "truth.csv.gz")
                    row["technical_level"] = lv; row["benchmark_level"] = lv; row["level_inherits"] = "L5"
                    row["level_adds"] = f"{side} keeps {f:g} of its cells, stratified by population, nested across fractions"
                    row["benchmark_pair_id"] = str(r.benchmark_pair_id).replace(L5, lv)
                    row["n_source"] = int(S.n_obs); row["n_target"] = int(T.n_obs)
                    row["l6_fraction"] = f; row["l6_smaller_side"] = side
                    rows[lv].append(row)
                    print(f"rep{rep} {lv} {r.biological_case}: source {S.n_obs:,} target {T.n_obs:,}", flush=True)
        for lv in LEVELS:
            d = dest_rep / lv
            pd.DataFrame(rows[lv]).to_csv(d / "manifest.csv", index=False)
            gen = json.loads((src / "generation.json").read_text())
            gen["l6"] = {"inherits": L5, "level": lv, "built_by": "ot_depth_benchmark_20261117/l6_cellnumber_20261216/build_l6.py"}
            (d / "generation.json").write_text(json.dumps(gen, indent=1))
            (d / "CONSTRUCTION_DONE").write_text("done\n")


def safe(x: str) -> str:
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in str(x))


def worklists(a) -> None:
    sys.path[:0] = [str(a.code / "ot_depth_benchmark_20261117"), str(a.code / "src"), str(a.code / "realdata_benchmark"),
                    str(a.code / "cancer_metastasis"), str(a.code)]
    import run_splatter as rs
    data = a.root / "data"
    envs = json.loads(Path(a.envs).read_text())
    n2 = 5000 * 5000
    internal, external, cellot = [], [], []
    for j in rs.jobs_for("s1", a.reps, False, data, a.root / "internal", LEVELS, "N5000"):
        j.pop("save_dir", None)
        for cost in COSTS:
            internal.append({"dataset": "splatter", "row_id": safe(f"s1__{j['fit_name']}__{cost}"), "stage": "s1", "cost": cost,
                             "size": n2, "job": json.dumps(j)})
    for rep in a.reps:
        for lv in LEVELS:
            cond = data / "conditions" / "N5000" / f"rep{rep}" / lv
            for r in pd.read_csv(cond / "manifest.csv").itertuples():
                unit = f"{lv}__rep{rep}__{r.pair_id}"
                for method, env in envs["methods"].items():
                    job = {"method": method, "python": envs["envs"][env], "source": r.source_h5ad, "target": r.target_h5ad,
                           "truth": str(cond / str(r.pair_id) / "truth" / "population_truth.tsv"),
                           "meta": {"level": lv, "replicate": rep, "pair_id": r.pair_id, "case": r.case, "unit": unit},
                           "extra": envs.get("extra", {}).get(method, [])}
                    row = {"dataset": "splatter_ext", "row_id": safe(f"{unit}__{method}"), "stage": method, "cost": "own",
                           "size": int(r.n_source) * int(r.n_target), "job": json.dumps(job)}
                    (cellot if method == "cellot" else external).append(row)
    for name, rows in (("internal", internal), ("external", external), ("cellot", cellot)):
        t = pd.DataFrame(rows)
        assert not t.row_id.duplicated().any()
        t["out"] = [str(a.root / name / "rows" / x) for x in t.row_id]
        t = t.sort_values("size", ascending=False, kind="stable").reset_index(drop=True)
        dest = a.root / name / "WORKLIST.tsv"
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists() and not pd.read_csv(dest, sep="\t").row_id.equals(t.row_id):
            sys.exit(f"{dest} exists and differs; not overwritten")
        t.to_csv(dest, sep="\t", index=False)
        print(f"{name}: {len(t)} rows -> {dest}")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--src-root", type=Path, required=True)
    b.add_argument("--root", type=Path, required=True)
    b.add_argument("--reps", type=int, nargs="+", default=[1, 2, 3])
    w = sub.add_parser("worklists")
    w.add_argument("--root", type=Path, required=True)
    w.add_argument("--code", type=Path, required=True)
    w.add_argument("--envs", type=Path, required=True)
    w.add_argument("--reps", type=int, nargs="+", default=[1, 2, 3])
    a = p.parse_args()
    {"build": build, "worklists": worklists}[a.cmd](a)


if __name__ == "__main__":
    main()

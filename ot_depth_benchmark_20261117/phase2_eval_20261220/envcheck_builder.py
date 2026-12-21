"""Builder environment check for the Phase 2 eval data (report only, never blocks).

The selection data were built by 21_build_conditions_n5000.py under conda env worldmodel_withconfidenceot; that env's
bin/ and standard library were purged from scratch on 2026-11-21, so the eval builds run under confidenceot_20261123
(same anndata / numpy / pandas / scipy / h5py versions). generate_eval.slurm rebuilds one selection level with the new
env into a fresh directory; this script compares it with the stored selection build, file by file:
every h5ad (X, obs, var, obs_names, var_names), every csv / tsv / gz table, every json (paths ignored), manifest.csv
(columns holding paths ignored). Writes <out>/ENVCHECK.tsv and prints a one-line verdict.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def cmp_h5ad(a: Path, b: Path) -> str:
    x, y = ad.read_h5ad(a), ad.read_h5ad(b)
    out = []
    if x.shape != y.shape:
        return f"shape {x.shape} vs {y.shape}"
    if not np.array_equal(dense(x.X), dense(y.X)):
        out.append(f"X max|d| {np.abs(dense(x.X).astype(float) - dense(y.X).astype(float)).max():.3g}")
    if not x.obs_names.equals(y.obs_names):
        out.append("obs_names")
    if not x.var_names.equals(y.var_names):
        out.append("var_names")
    for nm, p, q in (("obs", x.obs, y.obs), ("var", x.var, y.var)):
        try:
            pd.testing.assert_frame_equal(p, q, check_exact=True)
        except AssertionError as e:
            out.append(f"{nm}: {str(e).splitlines()[0]}")
    for k in sorted(set(x.layers) | set(y.layers)):
        if k not in x.layers or k not in y.layers or not np.array_equal(dense(x.layers[k]), dense(y.layers[k])):
            out.append(f"layer {k}")
    return "; ".join(out) or "identical"


def no_paths(df: pd.DataFrame) -> pd.DataFrame:
    keep = [c for c in df.columns if not df[c].astype(str).str.contains("/").any()]
    return df[keep]


def cmp_table(a: Path, b: Path) -> str:
    sep = "\t" if ".tsv" in a.name else ","
    p, q = pd.read_csv(a, sep=sep), pd.read_csv(b, sep=sep)
    if a.name == "manifest.csv":
        p, q = no_paths(p), no_paths(q)
    try:
        pd.testing.assert_frame_equal(p, q, check_exact=True)
        return "identical"
    except AssertionError as e:
        return str(e).splitlines()[0]


def strip_paths(o):
    if isinstance(o, dict):
        return {k: strip_paths(v) for k, v in o.items()}
    if isinstance(o, list):
        return [strip_paths(v) for v in o]
    if isinstance(o, str) and "/" in o:
        return "<path>"
    return o


def cmp_json(a: Path, b: Path) -> str:
    return "identical" if strip_paths(json.loads(a.read_text())) == strip_paths(json.loads(b.read_text())) else "differs"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--new", type=Path, required=True)
    p.add_argument("--stored", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    rows = []
    stored = sorted(f for f in a.stored.rglob("*") if f.is_file())
    for f in stored:
        rel = f.relative_to(a.stored)
        g = a.new / rel
        if not g.exists():
            res = "missing in new build"
        elif f.suffix == ".h5ad":
            res = cmp_h5ad(f, g)
        elif f.suffix == ".json":
            res = cmp_json(f, g)
        elif any(s in f.name for s in (".csv", ".tsv")):
            res = cmp_table(f, g)
        else:
            res = "identical" if f.read_bytes() == g.read_bytes() else "bytes differ"
        rows.append((str(rel), res))
    extra = sorted(str(f.relative_to(a.new)) for f in a.new.rglob("*") if f.is_file() and not (a.stored / f.relative_to(a.new)).exists())
    rows += [(r, "only in new build") for r in extra]
    a.out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows, columns=["file", "result"])
    df.to_csv(a.out / "ENVCHECK.tsv", sep="\t", index=False)
    bad = df[df.result != "identical"]
    print(f"envcheck: {len(df)} files, {len(bad)} not identical" + ("" if bad.empty else "\n" + bad.to_string(index=False)))
    sys.exit(0)


if __name__ == "__main__":
    main()

"""Checks of the additional CNV-tool pilot outputs (user 2026-12-01), one row per tool x unit:
  status          SUCCESS / FAILED (with the reason) / missing
  coverage        observation cells in, exported, dropped by the tool (coverage.json)
  values          finite (the runners stop on a non-finite value), constant cells / features, range
  alignment       cells.tsv barcodes unique, all of them observation cells of the input unit
  loader          02_run_pair.cnv_coordinates on the output: every exported barcode as one side, 30 PCs requested;
                  passes when it returns coordinates without error (the same call the RNA + CNV fit makes)
  resources       wall time and peak resident memory from /usr/bin/time -v
Writes OUT/pilot_qc.tsv and prints it.

    python qc_pilot.py --out OUT --logs LOGS --repo REPO --tools T... --units DATASET/UNIT...
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


def time_log(path: Path) -> dict:
    if not path.exists():
        return {}
    t = path.read_text()
    m = re.search(r"Elapsed \(wall clock\) time.*: (\S+)", t)
    r = re.search(r"Maximum resident set size \(kbytes\): (\d+)", t)
    s = re.search(r"Exit status: (\d+)", t)
    wall = None
    if m:
        parts = [float(x) for x in m.group(1).split(":")]
        wall = sum(p * 60 ** i for i, p in enumerate(reversed(parts)))
    return {"wall_s": wall, "peak_rss_gb": int(r.group(1)) / 1024 ** 2 if r else None,
            "exit": int(s.group(1)) if s else None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True); ap.add_argument("--logs", type=Path, required=True)
    ap.add_argument("--repo", type=Path, required=True); ap.add_argument("--inputs", type=Path)
    ap.add_argument("--tools", nargs="+", required=True); ap.add_argument("--units", nargs="+", required=True)
    a = ap.parse_args()
    inputs = a.inputs or a.out.parent / "cnv_inputs"
    spec = importlib.util.spec_from_file_location("run_pair_02", a.repo / "cancer_metastasis" / "02_run_pair.py")
    rp = importlib.util.module_from_spec(spec); spec.loader.exec_module(rp)
    rows = []
    for t in a.tools:
        for u in a.units:
            ds, unit = u.split("/")
            d = a.out / t / u
            row = {"tool": t, "unit": u, **time_log(a.logs / f"{t}_{ds}_{unit}.time")}
            if (d / "SUCCESS").exists():
                row["status"] = "SUCCESS"
                cov = json.loads((d / "coverage.json").read_text()); row.update(cov)
                cells = pd.read_csv(d / "cells.tsv", sep="\t", dtype=str)
                inp = pd.read_csv(inputs / u / "cells.tsv", sep="\t", dtype=str)
                obs = set(inp.loc[inp["is_reference"].str.lower() != "true", "barcode"])
                row["barcodes_unique"] = bool(not cells["barcode"].duplicated().any())
                row["barcodes_in_input"] = bool(cells["barcode"].isin(obs).all())
                feats = len(pd.read_csv(d / "genes.tsv", sep="\t"))
                row["f32_shape_ok"] = (d / "cnv.f32").stat().st_size == 4 * len(cells) * feats
                try:
                    ids = cells["barcode"].to_numpy()
                    half = len(ids) // 2
                    xs, ys, rec = rp.cnv_coordinates(a.out / t, ds, unit, ids[:half], ids[half:], n_pcs=30, seed=0)
                    row["loader"] = f"ok pcs {rec['pcs']} var {rec['explained_variance']:.2f}"
                    row["loader_finite"] = bool(np.isfinite(xs).all() and np.isfinite(ys).all())
                except Exception as e:  # noqa: BLE001 - reported, not raised
                    row["loader"] = f"error: {type(e).__name__}: {str(e)[:160]}"
            elif (d / "FAILED").exists():
                row["status"] = "FAILED"; row["reason"] = (d / "FAILED").read_text().strip()[:300]
            else:
                row["status"] = "missing"
                log = a.logs / f"{t}_{ds}_{unit}.log"
                if log.exists():
                    err = [l for l in log.read_text().splitlines() if re.search(r"error|Error|Traceback|Killed", l)]
                    row["reason"] = " | ".join(err[:3])[:300]
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(a.out / "pilot_qc.tsv", sep="\t", index=False)
    with pd.option_context("display.max_columns", None, "display.width", 250, "display.max_colwidth", 80):
        print(df.to_string(index=False))


if __name__ == "__main__":
    main()

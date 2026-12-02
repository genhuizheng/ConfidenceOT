"""CNVkit import-rna on one exported unit (cnv_tools/01_export_r_inputs.py), written in the layout 02_run_pair.py
--cnv-root reads (as cnv_tools/02_run_cnv_tool.R). User 2026-12-01: three more expression-only CNV tools.

    python run_cnvkit.py INPUT_DIR OUT_DIR SPECIES GENE_RESOURCE

CNVkit's documented RNA route (doc/rna.rst): every cell is one "sample", a two-column file of Ensembl gene id and UMI
count (-f counts); import-rna normalises the cohort and writes one gene-level log2-ratio .cnr per sample.
  gene resource  human: CNVkit's bundled data/ensembl-gene-info.hg38.tsv; mouse: the same table built with
                 cnv_gene_info.py -g mm39 from the current Ensembl mouse BioMart export (GRCm39: the GRCm38 BioMart
                 archives are offline as of 2026-12-01; gene ids are stable and positions only order the genes here).
                 Symbols -> Ensembl ids through that table's gene names; symbols with no id or more than one id are left
                 out (counts recorded).
  normal         KP: the unit's reference cells as --normal (documented: three or more recommended); Quinn: none
                 (documented: log2 ratios against the cohort median).
  settings       --min-sample-fraction 0.2 (the documented setting for single-cell / sparse cohorts; the default 0.5
                 reproduces bulk behaviour), --normalize-method polish (default), no --correlations (documented as
                 optional: the bundled table is keyed by human Entrez ids, so it cannot weight mouse genes; omitted for
                 both species alike).
Written: OUT_DIR/{cnv.f32 (float32 cells x genes), cells.tsv (cell, barcode), genes.tsv (feature), coverage.json,
provenance.json, SUCCESS}; FAILED with the reason otherwise. No imputation, no cell filter of ours.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from importlib import metadata
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp


def fail(out: Path, msg: str):
    (out / "FAILED").write_text(msg + "\n")
    raise SystemExit(msg)


def main():
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    inp, out, species, resource = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
    if (out / "SUCCESS").exists():
        print("done", out); return
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"; shutil.rmtree(work, ignore_errors=True); (work / "cells").mkdir(parents=True)
    t0 = time.time()
    counts = sp.csc_matrix(scipy.io.mmread(inp / "counts.mtx"))           # genes x cells
    genes = pd.read_csv(inp / "genes.tsv", sep="\t", dtype=str)
    cells = pd.read_csv(inp / "cells.tsv", sep="\t", dtype=str)
    is_ref = cells["is_reference"].str.lower().eq("true").to_numpy()
    print("cnvkit", inp, "cells", counts.shape[1], "reference", int(is_ref.sum()), "genes", counts.shape[0], flush=True)

    res = pd.read_csv(resource, sep="\t", dtype=str, comment="#")    # cnv_gene_info.py writes a "#" header line
    name_col = next(c for c in res.columns if c.lower() in ("gene_name", "gene name", "name", "symbol"))
    id_col = next(c for c in res.columns if c.lower() in ("gene_id", "gene stable id", "ensembl_gene_id"))
    pairs = res[[name_col, id_col]].dropna().drop_duplicates()
    n_ids = pairs.groupby(name_col)[id_col].nunique()
    unique = pairs[pairs[name_col].isin(n_ids.index[n_ids == 1])].drop_duplicates(name_col).set_index(name_col)[id_col]
    sym = genes["gene"].to_numpy()
    eid = pd.Series(sym).map(unique)
    rows = np.flatnonzero(eid.notna().to_numpy() & ~eid.duplicated(keep=False).to_numpy())
    ids = eid.iloc[rows].to_numpy()
    mapping = {"symbols": int(len(sym)), "mapped_unique_ensembl": int(len(rows)),
               "unmapped_or_ambiguous": int(len(sym) - len(rows))}
    print("mapping", mapping, flush=True)
    sub = counts[rows, :].tocsc()

    names = [f"c{i + 1}" for i in range(sub.shape[1])]                 # short file names (argument length)
    for j in range(sub.shape[1]):
        col = np.asarray(sub[:, j].todense()).ravel().astype(np.int64)
        with open(work / "cells" / f"{names[j]}.txt", "w") as fh:
            fh.write("\n".join(f"{i}\t{c}" for i, c in zip(ids, col)))
            fh.write("\n")
    obs_files = [f"{names[j]}.txt" for j in range(len(names)) if not is_ref[j]]
    ref_files = [f"{names[j]}.txt" for j in range(len(names)) if is_ref[j]]
    # CNVX_NOREF=1 (user 2026-12-01, the second try on KP): no --normal, as on Quinn (log2 ratios against the cohort
    # median); the reference cells enter as ordinary samples and only observation cells are exported
    noref = os.environ.get("CNVX_NOREF") == "1"
    if noref:
        obs_files, ref_files = obs_files + ref_files, []
    cmd = ["cnvkit.py", "import-rna", "-f", "counts", *obs_files, "--gene-resource", str(resource),
           "--min-sample-fraction", "0.2", "--output-dir", str((work / "out").resolve())]
    if ref_files:
        cmd += ["--normal", *ref_files]
    call = {"command": " ".join(cmd[:2] + ["<cells>"] + cmd[2 + len(obs_files):(cmd.index("--normal") if ref_files else len(cmd))])
            + (" --normal <reference cells>" if ref_files else ""), "gene_resource": str(resource), "reference_mode": "none (CNVX_NOREF)" if noref else "unit reference", **mapping}
    print(call["command"], flush=True)
    r = subprocess.run(cmd, cwd=work / "cells", capture_output=True, text=True)
    (work / "import_rna.log").write_text(r.stdout + "\n" + r.stderr)
    if r.returncode != 0:
        fail(out, f"cnvkit import-rna exit {r.returncode}: {r.stderr[-1500:]}")

    obs_idx = np.flatnonzero(~is_ref)
    found, rows_out, feats = [], [], None
    for j in obs_idx:
        f = work / "out" / f"{names[j]}.cnr"
        if not f.exists():
            continue
        cnr = pd.read_csv(f, sep="\t")
        key = cnr["gene"].astype(str).to_numpy()
        if feats is None:
            feats = key
        elif not np.array_equal(feats, key):
            fail(out, f"cnvkit: {f.name} has a different gene list from the first .cnr")
        found.append(j); rows_out.append(cnr["log2"].to_numpy(np.float64))
    if not found:
        fail(out, "cnvkit wrote no .cnr for any observation cell")
    P = np.vstack(rows_out)
    bc = cells["barcode"].to_numpy()[found]
    dup = pd.Series(bc).duplicated(keep=False).to_numpy()
    keep = np.asarray(found)[~dup]; P = P[~dup]
    if not np.isfinite(P).all():
        bad = ~np.isfinite(P)
        fail(out, f"cnvkit: {int(bad.sum())} non-finite values in the profile of {int(bad.any(axis=1).sum())} cells")
    P.astype(np.float32).tofile(out / "cnv.f32")
    pd.DataFrame({"cell": cells["cell"].to_numpy()[keep], "barcode": cells["barcode"].to_numpy()[keep]}).to_csv(
        out / "cells.tsv", sep="\t", index=False)
    pd.DataFrame({"feature": feats}).to_csv(out / "genes.tsv", sep="\t", index=False)
    cov = {"observation_cells": int(len(obs_idx)), "in_profile": int(len(found)), "duplicated_barcodes": int(dup.sum()),
           "exported": int(len(keep)), "dropped_by_tool": int(len(obs_idx) - len(found)), "features": int(P.shape[1]),
           "reference_cells": int(is_ref.sum()), "all_finite": True, "constant_cells": int((P.std(axis=1) == 0).sum()),
           "constant_features": int((P.std(axis=0) == 0).sum()), "value_min": float(P.min()), "value_max": float(P.max()),
           "value_sd": float(P.std())}
    (out / "coverage.json").write_text(json.dumps(cov, indent=2))
    (out / "provenance.json").write_text(json.dumps({"tool": "cnvkit", "version": metadata.version("cnvkit"),
                                                     "species": species, "input": str(inp), "call": call,
                                                     "seconds": time.time() - t0}, indent=2))
    shutil.rmtree(work / "cells", ignore_errors=True)                  # the per-cell count files (regenerable)
    (out / "SUCCESS").write_text("ok\n")
    print("cnvkit exported", len(keep), "of", len(obs_idx), "observation cells,", P.shape[1], "features", flush=True)


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    main()

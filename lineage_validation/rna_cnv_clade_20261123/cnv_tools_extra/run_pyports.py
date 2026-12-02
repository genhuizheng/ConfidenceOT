"""The Python re-implementations of CopyKAT and inferCNV on one exported unit (cnv_tools/01_export_r_inputs.py), written
in the layout 02_run_pair.py --cnv-root reads (as cnv_tools/02_run_cnv_tool.R). User 2026-12-01: run the ports too
(so few tools handle mouse tumours and reference-free human data); py-SCEVAN is out (its port requires known normal
cells, Quinn has none).

    python run_pyports.py TOOL INPUT_DIR OUT_DIR SPECIES THREADS
      TOOL  pycopykat | pyinfercnv

Settings follow the R runs of cnv_tools/02_run_cnv_tool.R:
  pycopykat   pycopykat.copykat(counts genes x cells, CopykatConfig(id_type = "Symbol", genome = "mm10" / "hg20",
              cell_line = True without reference cells (Quinn), norm_cell_names = the reference cells (KP), n_jobs:
              results do not depend on it, seed 1234: the default)). Profile: res.cna_mat (220 kb bins x cells) without
              its (chrom, chrompos, abspos) index. Cells that fail its filters are absent.
  pyinfercnv  pyinfercnv.infercnv(AnnData with layers["counts"] and var chromosome / start / end = this unit's own gene
              positions, InferCNVConfig(cutoff = 0.1 [the documented 10x setting, as the R run], analysis_mode the
              default (0.2.1 accepts only "subclusters"; it acts in the HMM phase only), HMM off: the defaults), reference_key / reference_cat = the unit's reference group
              (KP) or None (Quinn: every cell is the baseline, as R ref_group_names = NULL)). Profile: result.cnv_matrix
              (cells x genes; chrX / chrY / chrM excluded by the package default, as R).
Written: OUT_DIR/{cnv.f32, cells.tsv (cell, barcode), genes.tsv (feature), coverage.json, provenance.json, SUCCESS};
FAILED with the reason otherwise. No imputation, no cell filter of ours.
"""

from __future__ import annotations

import json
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
    if len(sys.argv) != 6:
        raise SystemExit(__doc__)
    tool, inp, out, species, threads = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], int(sys.argv[5])
    if (out / "SUCCESS").exists():
        print("done", out); return
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    counts = sp.csc_matrix(scipy.io.mmread(inp / "counts.mtx"))           # genes x cells
    genes = pd.read_csv(inp / "genes.tsv", sep="\t", dtype={"gene": str, "chr": str})
    cells = pd.read_csv(inp / "cells.tsv", sep="\t", dtype=str)
    is_ref = cells["is_reference"].str.lower().eq("true").to_numpy()
    ref = cells["cell"].to_numpy()[is_ref].tolist()
    print(tool, inp, "cells", counts.shape[1], "reference", len(ref), "genes", counts.shape[0], flush=True)

    if tool == "pycopykat":
        from pycopykat import CopykatConfig, copykat
        cfg = CopykatConfig(id_type="Symbol", genome="mm10" if species == "mouse" else "hg20", cell_line=not ref,
                            norm_cell_names=ref or None, n_jobs=threads, sam_name="unit", output_dir=out / "work")
        (out / "work").mkdir(exist_ok=True)
        call = {"id_type": "Symbol", "genome": cfg.genome, "cell_line": cfg.cell_line,
                "norm_cell_names": "reference cells" if ref else None, "seed": cfg.seed}
        import anndata as ad                                          # AnnData: the sparse path, no dense copy
        res = copykat(ad.AnnData(X=counts.T.tocsr().astype(np.float64), obs=pd.DataFrame(index=cells["cell"].to_numpy()),
                                 var=pd.DataFrame(index=genes["gene"].to_numpy())), cfg)
        m = res.cna_mat
        profile = pd.DataFrame(m.to_numpy(np.float64).T, index=m.columns.astype(str))
        feats = ["|".join(map(str, k)) if isinstance(k, tuple) else str(k) for k in m.index]
    elif tool == "pyinfercnv":
        import anndata as ad
        from pyinfercnv import infercnv
        from pyinfercnv.config import InferCNVConfig
        var = pd.DataFrame({"chromosome": genes["chr"].to_numpy(), "start": genes["start"].astype(float).to_numpy(),
                            "end": genes["stop"].astype(float).to_numpy()}, index=genes["gene"].to_numpy())
        a = ad.AnnData(X=counts.T.tocsr().astype(np.float64), obs=pd.DataFrame({"group": cells["group"].to_numpy()},
                                                                               index=cells["cell"].to_numpy()), var=var)
        a.layers["counts"] = a.X.copy()
        cfg = InferCNVConfig(cutoff=0.1, num_threads=threads)   # analysis_mode: the default (0.2.1 rejects "samples"; it only acts in the HMM phase, off here)
        groups = sorted(set(cells["group"].to_numpy()[is_ref]))
        call = {"cutoff": 0.1, "analysis_mode": cfg.analysis_mode, "HMM": bool(getattr(cfg, "HMM", False)),
                "reference": groups or None, "chr_exclude": list(cfg.chr_exclude)}
        res = infercnv(a, config=cfg, reference_key="group" if groups else None, reference_cat=groups or None,
                       inplace=False)
        profile = pd.DataFrame(np.asarray(res.cnv_matrix, np.float64), index=res.cell_meta.index.astype(str))
        feats = [str(g) for g in res.gene_names]
    else:
        raise SystemExit(f"unknown tool {tool}")

    if profile.shape[1] != len(feats):
        fail(out, f"{tool}: {profile.shape[1]} profile columns, {len(feats)} feature names")
    obs = cells.loc[~is_ref, ["cell", "barcode"]]
    present = obs[obs["cell"].isin(profile.index)]
    dup = present["barcode"].duplicated(keep=False).to_numpy()
    keep = present[~dup]
    P = profile.loc[keep["cell"]].to_numpy(np.float64)
    if not np.isfinite(P).all():
        bad = ~np.isfinite(P)
        fail(out, f"{tool}: {int(bad.sum())} non-finite values in the profile of {int(bad.any(axis=1).sum())} cells")
    P.astype(np.float32).tofile(out / "cnv.f32")
    keep.to_csv(out / "cells.tsv", sep="\t", index=False)
    pd.DataFrame({"feature": feats}).to_csv(out / "genes.tsv", sep="\t", index=False)
    cov = {"observation_cells": int(len(obs)), "in_profile": int(len(present)), "duplicated_barcodes": int(dup.sum()),
           "exported": int(len(keep)), "dropped_by_tool": int(len(obs) - len(present)), "features": int(P.shape[1]),
           "reference_cells": int(len(ref)), "all_finite": True, "constant_cells": int((P.std(axis=1) == 0).sum()),
           "constant_features": int((P.std(axis=0) == 0).sum()), "value_min": float(P.min()), "value_max": float(P.max()),
           "value_sd": float(P.std())}
    (out / "coverage.json").write_text(json.dumps(cov, indent=2))
    (out / "provenance.json").write_text(json.dumps({"tool": tool, "version": metadata.version(tool), "species": species,
                                                     "input": str(inp), "call": call, "threads": threads,
                                                     "seconds": time.time() - t0}, indent=2))
    (out / "SUCCESS").write_text("ok\n")
    print(tool, "exported", len(keep), "of", len(obs), "observation cells,", P.shape[1], "features", flush=True)


if __name__ == "__main__":
    main()

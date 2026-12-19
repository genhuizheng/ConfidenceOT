"""Claim-and-run worker over WORKLIST.tsv (copy of cell_mass_cutoff_20261217/worker.py; one process per slot; claims are atomic mkdir, so several workers on several
nodes share one worklist; rows with SUCCESS are skipped, so a rerun resumes).

    python worker.py --root ROOT [--slot K]
"""
from __future__ import annotations

import argparse
import os
import socket
import subprocess
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--slot", default="0")
    a = ap.parse_args()
    wl = pd.read_csv(a.root / "WORKLIST.tsv", sep="\t")
    env = {**os.environ, "PYTHONNOUSERSITE": "1", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
           "MKL_NUM_THREADS": "1"}   # XLA left at its default, as in the original external run
    for r in wl.itertuples():
        out = a.root / "rows" / r.row_id
        out.mkdir(parents=True, exist_ok=True)
        if (out / "SUCCESS").exists():
            continue
        try:
            (out / ".claim").mkdir()
        except FileExistsError:
            continue
        (out / ".claim" / "owner").write_text(f"{socket.gethostname()} slot {a.slot} job {os.environ.get('SLURM_JOB_ID', '-')}")
        t0 = time.time()
        cmd = [r.python, str(HERE / "cell_mass_row.py"), "--kind", r.kind, "--job", r.job, "--stored", r.stored,
               "--out", str(out)]
        p = subprocess.run(cmd, capture_output=True, text=True, env=env)
        (out / "run.log").write_text(p.stdout[-20000:] + "\n--- stderr ---\n" + p.stderr[-20000:])
        (out / ("SUCCESS" if p.returncode == 0 else "FAILED")).write_text(f"{time.time() - t0:.0f}s rc {p.returncode}\n")
        print(r.row_id, "ok" if p.returncode == 0 else "FAILED", f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()

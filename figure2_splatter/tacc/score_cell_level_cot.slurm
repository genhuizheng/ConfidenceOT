#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 01:30:00
#SBATCH -A MCB26031
#SBATCH -J fig2_cell
# Figure 2 panel e: cell-level matching of ConfidenceOT-UOT / -BOT (C1) on the 60 Splatter N = 5,000 units from the
# saved v3-grid couplings and gates; read-only, no fit. Code runs from W/code, the TACC repository checkout is untouched.
# No set -e / -u / pipefail (TACC rules).
D=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117
W=$D/fig2_cell_20261201
COT=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
for v in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS; do export $v=1; done
echo "start $(date -Iseconds) on $(hostname)"
"$COT" "$W/code/score_cell_level_cot.py" --worklist "$D/splatter_ext/WORKLIST.tsv" --out "$W/out" --procs 30
echo "finished $(date -Iseconds)"

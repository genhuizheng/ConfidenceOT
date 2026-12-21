#!/bin/bash
#SBATCH -J p2mdiag
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
# Mass-F1 diagnosis with the full stored M4-E couplings (p2_massf1_diag.py --full). Read-only. No set -e / -u / pipefail.
P2=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 PYTHONDONTWRITEBYTECODE=1
/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python -I "$P2/code/ot_depth_benchmark_20261117/phase2_eval_20261220/p2_massf1_diag.py" --out "$P2/out_v1" --dest "$P2/out_v1/massf1_diag_full" --full
echo "finished $(date -Iseconds)"

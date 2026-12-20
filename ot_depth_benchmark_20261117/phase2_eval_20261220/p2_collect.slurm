#!/bin/bash
#SBATCH -J p2col
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 03:00:00
#SBATCH -A MCB26031
# Collect Phase 2 rows (p2_collect.py). Usage: sbatch p2_collect.slurm OUT. No set -e / -u / pipefail.
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
P2=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python "$P2/code/ot_depth_benchmark_20261117/phase2_eval_20261220/p2_collect.py" --out "$1"
echo "finished $(date -Iseconds)"

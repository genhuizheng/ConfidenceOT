#!/bin/bash
#SBATCH -J cselcol
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
# Collect cs_run.py outputs, then apply the frozen selection rule (select_config.py). Usage: sbatch cs_collect.slurm OUT
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
CS=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/config_selection_20261219
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
OUT=$1
python "$CS/code/cs_collect.py" --out "$OUT"
python "$CS/code/select_config.py" --unified "$OUT/UNIFIED_per_fit.tsv" --status "$OUT/STATUS.tsv" --out "$OUT/selection"
echo "finished $(date -Iseconds)"

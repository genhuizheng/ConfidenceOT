#!/bin/bash
#SBATCH -J growthspl
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 04:00:00
#SBATCH -A MCB26031
# Growth-aware ConfidenceOT, exploratory (growth_splatter.py, user 2026-12-18): Splatter L4/L5 x lost/emerged x 3 reps x
# 2 representations; baseline refit (must equal grid gates) + B (fit_B, g0 = 1, rounds 2, shrink 1). Production snapshot
# (commit 247d0a6) imported read-only; growth_confidenceot.py copied unchanged. No set -e / -u / pipefail (TACC rules).
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
ROOT=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/gate_diagnosis_20261218
export PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
export PYTHONPATH=$PROD_CODE/src:$PROD_CODE/cancer_metastasis:$PROD_CODE/realdata_benchmark:$PROD_CODE
export PYTHONDONTWRITEBYTECODE=1
echo "job ${SLURM_JOB_ID:-local} on $(hostname) $(date -Iseconds); python $(command -v python); prod $(cat $PROD_CODE/COMMIT)"
python "$ROOT/code/growth_splatter.py" run --procs 24 --threads 5
echo "finished $(date -Iseconds)"

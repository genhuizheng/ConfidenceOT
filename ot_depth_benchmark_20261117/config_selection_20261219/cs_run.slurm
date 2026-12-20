#!/bin/bash
#SBATCH -J csel
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 05:00:00
#SBATCH -A MCB26031
# Step 1 of PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md: 296 configurations under W_full + min (cs_run.py).
# Usage: sbatch [--array=0-(N-1)] cs_run.slurm OUT NSHARDS. Resumable (DONE markers). No set -e / -u / pipefail.
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
CS=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/config_selection_20261219
export PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
export PYTHONPATH=$PROD_CODE/src:$PROD_CODE/cancer_metastasis:$PROD_CODE/realdata_benchmark:$PROD_CODE
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
OUT=$1
NS=${2:-1}
SHARD=${SLURM_ARRAY_TASK_ID:-0}
export DIAG_SCRATCH=/tmp/csel_${SLURM_JOB_ID:-local}_${SHARD}
mkdir -p "$DIAG_SCRATCH"
echo "job ${SLURM_JOB_ID:-local} shard $SHARD/$NS on $(hostname) $(date -Iseconds); prod $(cat $PROD_CODE/COMMIT)"
python "$CS/code/cs_run.py" run --out "$OUT" --procs 36 --fit-workers 4 --shard "$SHARD" --nshards "$NS"
rm -rf "$DIAG_SCRATCH"
echo "finished $(date -Iseconds)"

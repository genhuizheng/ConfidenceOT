#!/bin/bash
#SBATCH -J p2run
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 24:00:00
#SBATCH -A MCB26031
# Phase 2 rows (p2_run.py). Usage: sbatch [--array=0-(N-1)] p2_run.slurm OUT NSHARDS [PROCS]. Resumable: a row with
# DONE / FAILED / TIMEOUT is not rerun. No set -e / -u / pipefail (TACC rules).
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
P2=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220
export PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
export PYTHONPATH=$PROD_CODE/src:$PROD_CODE/cancer_metastasis:$PROD_CODE/realdata_benchmark:$PROD_CODE
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
OUT=$1
NS=${2:-1}
PROCS=${3:-36}
SHARD=${SLURM_ARRAY_TASK_ID:-0}
export DIAG_SCRATCH=/tmp/p2_${SLURM_JOB_ID:-local}_${SHARD}
mkdir -p "$DIAG_SCRATCH"
echo "job ${SLURM_JOB_ID:-local} shard $SHARD/$NS on $(hostname) $(date -Iseconds); prod $(cat $PROD_CODE/COMMIT); code $(cat $P2/code/COMMIT)"
python "$P2/code/ot_depth_benchmark_20261117/phase2_eval_20261220/p2_run.py" run --out "$OUT" --procs "$PROCS" --fit-workers 4 --shard "$SHARD" --nshards "$NS"
rm -rf "$DIAG_SCRATCH"
echo "finished $(date -Iseconds)"

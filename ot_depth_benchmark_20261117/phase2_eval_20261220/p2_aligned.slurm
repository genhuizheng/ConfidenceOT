#!/bin/bash
#SBATCH -J p2align
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 48:00:00
#SBATCH -A MCB26031
# Phase 2 moscot-aligned ConfidenceOT (p2_aligned.py; PLAN 19c-19d). CPU path and env of Phase 2 (otdb_otbench, PROD_CODE).
# Usage: sbatch [--array=0-(N-1)] p2_aligned.slurm OUT NSHARDS KIND [PROCS]
P2=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
export PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
export PYTHONPATH=$PROD_CODE/src:$PROD_CODE/cancer_metastasis:$PROD_CODE/realdata_benchmark:$PROD_CODE
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
OUT=$1
NS=${2:-1}
KIND=$3
PROCS=${4:-36}
SHARD=${SLURM_ARRAY_TASK_ID:-0}
export DIAG_SCRATCH=/tmp/p2align_${SLURM_JOB_ID:-local}_${SHARD}
mkdir -p "$DIAG_SCRATCH"
echo "job ${SLURM_JOB_ID:-local} shard $SHARD/$NS kind $KIND on $(hostname) $(date -Iseconds); prod $(cat $PROD_CODE/COMMIT); code $(cat $P2/code/COMMIT_p2_aligned)"
python "$P2/code/ot_depth_benchmark_20261117/phase2_eval_20261220/p2_aligned.py" run --out "$OUT" --procs "$PROCS" --fit-workers 4 --shard "$SHARD" --nshards "$NS" --kinds "$KIND" --device cpu
rm -rf "$DIAG_SCRATCH"
echo "end $(date -Iseconds)"

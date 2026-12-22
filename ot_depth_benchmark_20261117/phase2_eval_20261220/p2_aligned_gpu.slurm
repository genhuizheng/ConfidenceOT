#!/bin/bash
#SBATCH -J p2alignG
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 24:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220/logs_aligned/gpu_%A_%a.out
# Phase 2 moscot-aligned ConfidenceOT on GPU (user 2026-12-22): device cuda, ConfidenceOT default cuda_dtype float32,
# env confidenceot_20261123 (CUDA torch 2.12.1+cu130; numpy / sklearn / scanpy newer than Phase 2's otdb_otbench).
# Usage: sbatch --array=0-(N-1) p2_aligned_gpu.slurm OUT NSHARDS [PROCS]     (both kinds, strided shards; resumable)
P2=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220
export PATH=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin:$PATH
export PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
export PYTHONPATH=$PROD_CODE/src:$PROD_CODE/cancer_metastasis:$PROD_CODE/realdata_benchmark:$PROD_CODE
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
OUT=$1
NS=${2:-1}
PROCS=${3:-4}
SHARD=${SLURM_ARRAY_TASK_ID:-0}
export DIAG_SCRATCH=/tmp/p2alignG_${SLURM_JOB_ID:-local}_${SHARD}
mkdir -p "$DIAG_SCRATCH"
echo "job ${SLURM_JOB_ID:-local} shard $SHARD/$NS on $(hostname) $(date -Iseconds); prod $(cat $PROD_CODE/COMMIT); code $(cat $P2/code/COMMIT_p2_aligned)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
python "$P2/code/ot_depth_benchmark_20261117/phase2_eval_20261220/p2_aligned.py" run --out "$OUT" --procs "$PROCS" --fit-workers 4 --shard "$SHARD" --nshards "$NS" --device cuda
rm -rf "$DIAG_SCRATCH"
echo "end $(date -Iseconds)"

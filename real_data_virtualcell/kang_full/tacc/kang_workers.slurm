#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -A MCB26031
# One node of claim-based workers on a Kang worklist (run_kang_full.py work), as otdb_workers.slurm: every worker claims
# rows from the shared worklist, so array tasks need no row split and a resubmission continues.
#   KANG_WORKLIST  worklist TSV   KANG_PROCS  workers on this node   KANG_THREADS  BLAS / torch threads per row (default 1)
#   KANG_LOGS      log directory (made before sbatch)
# No set -e / -u / pipefail (TACC rules).
source /home1/10119/ghzheng/.bashrc
conda activate "${CONFIDENCEOT_ENV:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123}"
repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
export CONFIDENCEOT_REPO=$repo
export PYTHONPATH=$repo/src:$repo/cancer_metastasis:$repo/realdata_benchmark:$repo
t=${KANG_THREADS:-1}
export OMP_NUM_THREADS=$t OPENBLAS_NUM_THREADS=$t MKL_NUM_THREADS=$t NUMEXPR_NUM_THREADS=$t XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=$t"
export CELLOT_REPO=${CELLOT_REPO:-/scratch/10119/ghzheng/OT_project/code/cellot}
procs=${KANG_PROCS:-36}
code=$(dirname "$KANG_WORKLIST")/code/run_kang_full.py
echo "task ${SLURM_ARRAY_TASK_ID:-0} job ${SLURM_JOB_ID:-local} on $(hostname): $procs workers x $t threads; $KANG_WORKLIST; repo commit $(git -C $repo rev-parse --short HEAD); $(date -Iseconds)"
for (( w = 0; w < procs; w++ )); do
    python "$code" work --worklist "$KANG_WORKLIST" > "$KANG_LOGS/worker_${SLURM_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-0}_${w}.log" 2>&1 &
    sleep 2
done
wait
echo "task ${SLURM_ARRAY_TASK_ID:-0} finished $(date -Iseconds)"

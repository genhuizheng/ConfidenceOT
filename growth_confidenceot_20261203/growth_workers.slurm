#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -A MCB26031
# One node of the growth-aware ConfidenceOT runs (growth_worker.py; a copy of realdata_benchmark/v3_grid/tacc/
# v3_workers.slurm that starts growth_worker.py instead of worker.py, everything else the same). Submitted by
# submit_growth.sh with V3_WORKLIST, V3_PROCS, V3_FIT_WORKERS, V3_LOGS, V3_MAX_LARGE, V3_LARGE_SIZE, V3_CONFIGS, V3_VENV,
# GROWTH_MODE (abc | d) and GROWTH_GENE_SETS (the WOT gene_sets.gmx).
# No set -e / -u / pipefail (TACC rules).
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH="$V3_VENV/bin:$PATH"
echo "python $(command -v python) $(python --version 2>&1)"
repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
cd "$repo" || exit 1
export PYTHONPATH=$repo/src:$repo/cancer_metastasis:$repo/realdata_benchmark:$repo
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
procs=${V3_PROCS:-36}
scratch=/tmp/growth_${SLURM_JOB_ID:-local}
mkdir -p "$scratch"
configs=()
if [[ -n "${V3_CONFIGS:-}" ]]; then IFS=';' read -r -a configs <<< "$V3_CONFIGS"; configs=(--configs "${configs[@]}"); fi
echo "task ${SLURM_ARRAY_TASK_ID:-0} job ${SLURM_JOB_ID:-local} on $(hostname): mode $GROWTH_MODE; $procs workers x ${V3_FIT_WORKERS:-4} fit workers; worklist $V3_WORKLIST; gene sets $GROWTH_GENE_SETS; configs ${V3_CONFIGS:-all}; commit $(git rev-parse --short HEAD); $(date -Iseconds)"
for (( w = 0; w < procs; w++ )); do
    python growth_confidenceot_20261203/growth_worker.py --mode "$GROWTH_MODE" --gene-sets "$GROWTH_GENE_SETS" \
        --worklist "$V3_WORKLIST" --fit-workers "${V3_FIT_WORKERS:-4}" --scratch "$scratch" \
        --large-slots "$scratch/slots" --max-large "${V3_MAX_LARGE:-4}" --large-size "${V3_LARGE_SIZE:-2e7}" "${configs[@]}" \
        > "$V3_LOGS/worker_${SLURM_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-0}_${w}.log" 2>&1 &
    sleep 2
done
wait
rm -rf "$scratch"
echo "task ${SLURM_ARRAY_TASK_ID:-0} finished $(date -Iseconds)"

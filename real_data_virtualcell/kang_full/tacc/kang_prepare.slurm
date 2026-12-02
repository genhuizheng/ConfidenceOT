#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -J kang_prep
# Kang full benchmark: units (N = 5,000 per side, 5 replicates) and the three worklists. Submitted by submit_kang_full.sh.
# No set -e / -u / pipefail (TACC rules).
W=${KANG_ROOT:?}
source /home1/10119/ghzheng/.bashrc
conda activate "${CONFIDENCEOT_ENV:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123}"
repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
export CONFIDENCEOT_REPO=$repo
export PYTHONPATH=$repo/src:$repo/cancer_metastasis:$repo/realdata_benchmark:$repo
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
echo "prepare job ${SLURM_JOB_ID:-local} on $(hostname); repo commit $(git -C $repo rev-parse --short HEAD); $(date -Iseconds)"
python -I "$W/code/run_kang_full.py" prepare --data "$W/data" --root "$W" --n 5000 --reps 5 || exit 1
python -I "$W/code/run_kang_full.py" worklist --root "$W" --envs "$repo/ot_depth_benchmark_20261117/tacc/external_envs.json" || exit 1
echo "finished $(date -Iseconds)"

#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -J l6_build
# L6 conditions (build_l6.py build) from the paired Splatter N = 5,000 L5 folders, then the three worklists.
#   L6_ROOT  output root (made by submit_l6.sh, holds code/ = the pinned checkout and build_l6.py)
#   L6_SRC   paired Splatter root (conditions/N5000/rep*/L5_batch_perturb_imbalance)
# One thread. No set -e / -u / pipefail (TACC rules).
source /home1/10119/ghzheng/.bashrc
conda activate "${CONFIDENCEOT_ENV:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123}"
code=$L6_ROOT/code
export PYTHONPATH=$code/src:$code/cancer_metastasis:$code/realdata_benchmark:$code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
echo "l6 build job ${SLURM_JOB_ID:-local} on $(hostname); code $(cat $code/COMMIT); $(date -Iseconds)"
python -I "$L6_ROOT/build_l6.py" build --src-root "$L6_SRC" --root "$L6_ROOT" --reps 1 2 3 || exit 1
python -I "$L6_ROOT/build_l6.py" worklists --root "$L6_ROOT" --code "$code" \
    --envs "$code/ot_depth_benchmark_20261117/tacc/external_envs.json" --reps 1 2 3 || exit 1
echo "finished $(date -Iseconds)"

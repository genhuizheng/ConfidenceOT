#!/bin/bash
#SBATCH -J wfullmin
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 03:00:00
#SBATCH -A MCB26031
# Candidate frozen L0-L6 rerun: W_full embedding + swap-symmetric min MNN gate (wfull_min_rerun.py), 288 fits. Submit only after the user says yes.
# (commit 247d0a6), imported read-only. No set -e / -u / pipefail (TACC rules).
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
ROOT=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/gate_diagnosis_20261218
export PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
export PYTHONPATH=$PROD_CODE/src:$PROD_CODE/cancer_metastasis:$PROD_CODE/realdata_benchmark:$PROD_CODE
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export DIAG_SCRATCH=/tmp/gatediag_${SLURM_JOB_ID:-local}
mkdir -p "$DIAG_SCRATCH"
echo "job ${SLURM_JOB_ID:-local} on $(hostname) $(date -Iseconds); python $(command -v python); prod $(cat $PROD_CODE/COMMIT)"
python "$ROOT/code/wfull_min_rerun.py" run --out "$ROOT/out_wfull_min_v1" --procs 36 --fit-workers 4
rm -rf "$DIAG_SCRATCH"
echo "finished $(date -Iseconds)"

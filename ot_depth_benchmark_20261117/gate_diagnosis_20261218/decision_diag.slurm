#!/bin/bash
#SBATCH -J decdiag
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
# MNN correction-decision diagnostic (decision_diag.py): gate-only statistics on the frozen production coordinates + the opposite gate state for Case 2 / 3 units + partial-strength fits; production snapshot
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
python "$ROOT/code/decision_diag.py" run --out "$ROOT/out_decision_v2" --procs 36 --fit-workers 4
rm -rf "$DIAG_SCRATCH"
echo "finished $(date -Iseconds)"

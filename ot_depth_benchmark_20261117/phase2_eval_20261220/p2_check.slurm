#!/bin/bash
#SBATCH -J p2check
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 12:00:00
#SBATCH -A MCB26031
# Pre-submission check: every Phase 2 kind on the selection unit L5 rep1 population_emerged, then p2_check.py against the
# stored fits. Reads the selection data only; writes P2/check. No set -e / -u / pipefail.
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
B=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117
P2=$B/phase2_eval_20261220
C=$P2/code/ot_depth_benchmark_20261117/phase2_eval_20261220
export PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
export PYTHONPATH=$PROD_CODE/src:$PROD_CODE/cancer_metastasis:$PROD_CODE/realdata_benchmark:$PROD_CODE
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export DIAG_SCRATCH=/tmp/p2check_${SLURM_JOB_ID:-local}
mkdir -p "$DIAG_SCRATCH"
echo "job ${SLURM_JOB_ID:-local} on $(hostname) $(date -Iseconds); code $(cat $P2/code/COMMIT)"
[[ -f $P2/check/WORKLIST.tsv ]] || python "$C/p2_run.py" worklist --data /scratch/10119/ghzheng/OT_project/splatter_n5000_default_paired_20261103 \
    --l6-data $B/l6_cellnumber_20261216/data --reps 1 --units L5_batch_perturb_imbalance:1:population_emerged --out "$P2/check"
python "$C/p2_run.py" run --out "$P2/check" --procs 9 --fit-workers 4
python "$C/p2_check.py" --check "$P2/check" --bench "$B" --out "$P2/check/result"
rm -rf "$DIAG_SCRATCH"
echo "finished $(date -Iseconds)"

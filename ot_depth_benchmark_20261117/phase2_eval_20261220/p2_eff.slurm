#!/bin/bash
#SBATCH -J p2eff
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 08:00:00
#SBATCH -A MCB26031
# Unified effective-coupling evaluation (p2_eff.py, user 2026-12-21). Refits only the Phase 2 rows that have >= 1 cell
# with r < 0.5 (same data, seeds, preprocessing, hyperparameters; p2_native_eff.py / p2_run.run_classical's uot), then
# scores every fit; reads out_v1 read-only and writes OUT_EFF only. Resumable. No set -e / -u / pipefail (TACC rules).
# Usage: sbatch p2_eff.slurm [PROCS] [CASES|all]
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
P2=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220
CODE=$P2/code/ot_depth_benchmark_20261117/phase2_eval_20261220
export PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
export PYTHONPATH=$PROD_CODE/src:$PROD_CODE/cancer_metastasis:$PROD_CODE/realdata_benchmark:$PROD_CODE
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PROCS=${1:-24}
CASES=${2:-"all_shared population_lost population_emerged"}     # minimum scope; pass "all" for Case 3 as well
OUT=$P2/out_eff_v1
echo "job ${SLURM_JOB_ID:-local} on $(hostname) $(date -Iseconds); prod $(cat $PROD_CODE/COMMIT); code $(cat $P2/code/COMMIT)"
if [ ! -f "$OUT/REFIT_WORKLIST.tsv" ]; then
  if [ "$CASES" = "all" ]; then
    python "$CODE/p2_eff.py" scope --old "$P2/out_v1" --out "$OUT"
  else
    python "$CODE/p2_eff.py" scope --old "$P2/out_v1" --out "$OUT" --cases $CASES
  fi
fi
python "$CODE/p2_eff.py" run --out "$OUT" --procs "$PROCS"
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
python "$CODE/p2_eff.py" eval --old "$P2/out_v1" --refit "$OUT" --dest "$OUT/eval" --cot-full
echo "finished $(date -Iseconds)"

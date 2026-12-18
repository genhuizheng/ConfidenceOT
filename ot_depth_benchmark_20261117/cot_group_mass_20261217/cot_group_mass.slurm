#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 12:00:00
#SBATCH -A MCB26031
#SBATCH -J cotgroup
# Correct-group Mass Recovery (user 2026-12-17): group x group mass of the ConfidenceOT S1 fits (UOT and BOT backbones,
# cost C1), retained x retained block and full coupling, on every L0-L6 unit (144 rows; the S1 couplings were not stored).
# Array of nodes; each node runs PROCS single-threaded workers over the shared worklist (atomic claims; resumable).
# No set -e / -u / pipefail (TACC rules).
ROOT=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/cot_group_mass_20261217
CODE=$ROOT/code
PROCS=${PROCS:-36}
export PYTHONPATH=$CODE/src:$CODE/cancer_metastasis:$CODE/realdata_benchmark:$CODE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python
cd "$CODE" || exit 1
echo "start $(date -Iseconds) on $(hostname), commit $(cat $CODE/COMMIT), procs $PROCS"
for k in $(seq 1 $PROCS); do
    $PY "$CODE/ot_depth_benchmark_20261117/cot_group_mass_20261217/worker.py" --root "$ROOT" --slot "${SLURM_ARRAY_TASK_ID:-0}_$k" \
        >> "$ROOT/logs/worker_${SLURM_JOB_ID}_$k.log" 2>&1 &
    sleep 2
done
wait
echo "end $(date -Iseconds)"

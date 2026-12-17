#!/bin/bash
# CINEMA-OT fallback refit with the iteration cap at POT's default (100 outer x 100 inner; user 2026-12-17).
# Rows: every cinemaot_tutorial / cinemaot_default row of L1-L5 (splatter_ext), L0 and L6 that is unfinished or went
# through the fallback (select_rows.py). Code: commit 8526258 with run_external.py replaced by the capped version
# (the only change; run_external.py has not changed between 8526258 and the cap commit otherwise).
# Run on the login node: bash $ROOT/submit_cinemaot_cap.sh   (select_rows.py and run_external.py copied into $ROOT)
# No set -e / -u / pipefail (TACC rules).
ROOT=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/cinemaot_fallback_cap_20261217
D=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117
REPO=/scratch/10119/ghzheng/OT_project/code/ConfidenceOT
PIN=8526258
NEW=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123
cd $ROOT || exit 1
if [ -e $ROOT/code ]; then echo "$ROOT/code exists; not overwritten"; exit 1; fi
mkdir -p $ROOT/code $ROOT/logs
git -C $REPO archive $PIN | tar -x -C $ROOT/code || exit 1
cp $ROOT/run_external.py $ROOT/code/ot_depth_benchmark_20261117/run_external.py || exit 1
echo "$(git -C $REPO rev-parse $PIN) + run_external.py fallback cap 100 (POT default)" > $ROOT/code/COMMIT
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $NEW/bin/python -I $ROOT/select_rows.py --root $ROOT \
    $D/splatter_ext/WORKLIST_main_v2.tsv $D/l0_external_20261216/external/WORKLIST.tsv \
    $D/l6_cellnumber_20261216/external/WORKLIST.tsv || exit 1
n=$(($(wc -l < $ROOT/WORKLIST.tsv) - 1))
W=$ROOT/code/ot_depth_benchmark_20261117/tacc/otdb_workers.slurm
echo "jobs before: $(squeue -u ghzheng -h -r | wc -l)"
j=$(sbatch --parsable -J cot_cap -t 12:00:00 -o $ROOT/logs/run_%j.out \
    --export=ALL,CONFIDENCEOT_ENV=$NEW,CONFIDENCEOT_REPO=$ROOT/code,OTDB_WORKLIST=$ROOT/WORKLIST.tsv,OTDB_PROCS=$n,OTDB_THREADS=1,OTDB_LOGS=$ROOT/logs \
    $W 2>/dev/null | tail -n 1)
echo "$(date -Iseconds) $n rows, job $j" | tee -a $ROOT/SUBMITTED.txt
squeue -u ghzheng -h -r -o '%i %j %T %R'

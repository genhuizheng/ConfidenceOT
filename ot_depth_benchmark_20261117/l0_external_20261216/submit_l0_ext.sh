#!/bin/bash
# External methods + CellOT on L0_matched (12 units), the one gap in the L0-L6 chain (user 2026-12-16).
#   external  108 rows (12 units x 9 methods)   1 gg node x 36 workers, 12 h
#   cellot     12 rows (12 units x CellOT)      1 gg node x 12 workers x 8 threads, 24 h
# Code: commit 8526258 (the L1-L5 external run and L6), exported with git archive into $ROOT/code.
# Run on the login node: bash $ROOT/submit_l0_ext.sh   (build_l0_ext.py copied into $ROOT first)
# The worklist step is light pandas on 12 manifests, one thread, on the login node. No set -e / -u / pipefail.
ROOT=${L0X_ROOT:-/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/l0_external_20261216}
SRC=/scratch/10119/ghzheng/OT_project/splatter_n5000_default_paired_20261103
REPO=/scratch/10119/ghzheng/OT_project/code/ConfidenceOT
PIN=8526258
NEW=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123
cd $ROOT || exit 1
if [ -e $ROOT/code ]; then echo "$ROOT/code exists; not overwritten"; exit 1; fi
mkdir -p $ROOT/code $ROOT/external/logs $ROOT/cellot/logs
git -C $REPO archive $PIN | tar -x -C $ROOT/code || exit 1
git -C $REPO rev-parse $PIN > $ROOT/code/COMMIT
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $NEW/bin/python -I $ROOT/build_l0_ext.py --src-root $SRC --root $ROOT \
    --envs $ROOT/code/ot_depth_benchmark_20261117/tacc/external_envs.json || exit 1
W=$ROOT/code/ot_depth_benchmark_20261117/tacc/otdb_workers.slurm
echo "jobs before: $(squeue -u ghzheng -h -r | wc -l)"
e=$(sbatch --parsable -J l0_ext -t 12:00:00 -o $ROOT/external/logs/run_%j.out \
    --export=ALL,CONFIDENCEOT_ENV=$NEW,CONFIDENCEOT_REPO=$ROOT/code,OTDB_WORKLIST=$ROOT/external/WORKLIST.tsv,OTDB_PROCS=36,OTDB_THREADS=1,OTDB_LOGS=$ROOT/external/logs \
    $W 2>/dev/null | tail -n 1)
c=$(sbatch --parsable -J l0_cellot -t 24:00:00 -o $ROOT/cellot/logs/run_%j.out \
    --export=ALL,CONFIDENCEOT_ENV=$NEW,CONFIDENCEOT_REPO=$ROOT/code,OTDB_WORKLIST=$ROOT/cellot/WORKLIST.tsv,OTDB_PROCS=12,OTDB_THREADS=8,OTDB_LOGS=$ROOT/cellot/logs \
    $W 2>/dev/null | tail -n 1)
echo "$(date -Iseconds) code $PIN external $e cellot $c" | tee -a $ROOT/SUBMITTED.txt
squeue -u ghzheng -h -r -o '%i %j %T %R'

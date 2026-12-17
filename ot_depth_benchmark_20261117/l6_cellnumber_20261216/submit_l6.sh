#!/bin/bash
# L6 (L5 + unequal cell numbers) on TACC: pinned code, build, then the three worker sets after the build.
#   internal  288 rows (72 units x C1-C4, all 7 solvers per row)   2 gg nodes x 36 workers, 6 h  (L0-L5: 1,536 rows, 6 nodes, 1.9 h)
#   external  648 rows (72 units x 9 methods)                      2 gg nodes x 36 workers, 12 h (L1-L5: 540 rows > 6 h on 1 node)
#   cellot     72 rows (72 units x CellOT, 8 threads per row)      3 gg nodes x 16 workers, 24 h (L1-L5: 60 rows, 7.4 h on 2 nodes)
# Workers claim rows from the worklist, so a resubmission of the same worklist continues where a job stopped.
# The code is the commit of the L0-L5 run (8526258, job 1176013), exported with git archive into $ROOT/code, so L6 is
# fitted by exactly the code that fitted L0-L5; the shared checkout is only read.
# Run on the login node: bash $ROOT/submit_l6.sh   (build_l6.py, build_l6.slurm and this file copied into $ROOT first)
# No set -e / -u / pipefail (TACC rules).
ROOT=${L6_ROOT:-/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/l6_cellnumber_20261216}
SRC=/scratch/10119/ghzheng/OT_project/splatter_n5000_default_paired_20261103
REPO=/scratch/10119/ghzheng/OT_project/code/ConfidenceOT
PIN=8526258
NEW=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123
cd $ROOT || exit 1
if [ -e $ROOT/code ]; then echo "$ROOT/code exists; not overwritten"; exit 1; fi
mkdir -p $ROOT/code $ROOT/logs $ROOT/internal/logs $ROOT/external/logs $ROOT/cellot/logs
git -C $REPO archive $PIN | tar -x -C $ROOT/code || exit 1
git -C $REPO rev-parse $PIN > $ROOT/code/COMMIT
W=$ROOT/code/ot_depth_benchmark_20261117/tacc/otdb_workers.slurm
echo "jobs before: $(squeue -u ghzheng -h -r | wc -l)"
b=$(sbatch --parsable -o $ROOT/logs/build_%j.out --export=ALL,L6_ROOT=$ROOT,L6_SRC=$SRC,CONFIDENCEOT_ENV=$NEW $ROOT/build_l6.slurm 2>/dev/null | tail -n 1)
if [ -z "$b" ]; then echo "build job not submitted; nothing else submitted"; exit 1; fi
i=$(sbatch --parsable -d afterok:$b -a 0-1 -J l6_int -t 06:00:00 -o $ROOT/internal/logs/run_%A_%a.out \
    --export=ALL,CONFIDENCEOT_ENV=$NEW,CONFIDENCEOT_REPO=$ROOT/code,OTDB_WORKLIST=$ROOT/internal/WORKLIST.tsv,OTDB_PROCS=36,OTDB_THREADS=1,OTDB_LOGS=$ROOT/internal/logs \
    $W 2>/dev/null | tail -n 1)
e=$(sbatch --parsable -d afterok:$b -a 0-1 -J l6_ext -t 12:00:00 -o $ROOT/external/logs/run_%A_%a.out \
    --export=ALL,CONFIDENCEOT_ENV=$NEW,CONFIDENCEOT_REPO=$ROOT/code,OTDB_WORKLIST=$ROOT/external/WORKLIST.tsv,OTDB_PROCS=36,OTDB_THREADS=1,OTDB_LOGS=$ROOT/external/logs \
    $W 2>/dev/null | tail -n 1)
c=$(sbatch --parsable -d afterok:$b -a 0-2 -J l6_cellot -t 24:00:00 -o $ROOT/cellot/logs/run_%A_%a.out \
    --export=ALL,CONFIDENCEOT_ENV=$NEW,CONFIDENCEOT_REPO=$ROOT/code,OTDB_WORKLIST=$ROOT/cellot/WORKLIST.tsv,OTDB_PROCS=16,OTDB_THREADS=8,OTDB_LOGS=$ROOT/cellot/logs \
    $W 2>/dev/null | tail -n 1)
echo "$(date -Iseconds) code $PIN build $b internal $i external $e cellot $c" | tee -a $ROOT/SUBMITTED.txt
squeue -u ghzheng -h -r -o '%i %j %T %R'

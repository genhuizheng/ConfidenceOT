#!/bin/bash
# Kang full real-data benchmark on TACC: prepare (units + worklists), then three worker sets after it.
#   internal  1,100 rows (275 units x C1-C4, all 7 solvers per row)   6 gg nodes x 36 workers, 12 h
#   external  2,475 rows (275 units x 9 methods)                       1 gg node  x 36 workers, 6 h
#   cellot      275 rows (275 units x CellOT, 8 threads per row)       4 gg nodes x 16 workers, 24 h
# Run on the login node from anywhere: bash submit_kang_full.sh   (expects code/ and data/ already copied into $W)
# No set -e / -u / pipefail (TACC rules).
W=${KANG_ROOT:-/scratch/10119/ghzheng/OT_project/real_data_virtualcell/kang_full_20261201}
NEW=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123
mkdir -p $W/logs
cd $W || exit 1
echo "jobs before: $(squeue -u ghzheng -h -r | wc -l)"
p=$(sbatch --parsable -o $W/logs/prepare_%j.out --export=ALL,KANG_ROOT=$W,CONFIDENCEOT_ENV=$NEW $W/code/kang_prepare.slurm | tail -n 1)
i=$(sbatch --parsable -d afterok:$p -a 0-5 -J kang_int -t 12:00:00 -o $W/logs/internal_%A_%a.out \
    --export=ALL,CONFIDENCEOT_ENV=$NEW,KANG_WORKLIST=$W/WORKLIST_internal.tsv,KANG_PROCS=36,KANG_THREADS=1,KANG_LOGS=$W/logs \
    $W/code/kang_workers.slurm | tail -n 1)
e=$(sbatch --parsable -d afterok:$p -J kang_ext -t 06:00:00 -o $W/logs/external_%j.out \
    --export=ALL,CONFIDENCEOT_ENV=$NEW,KANG_WORKLIST=$W/WORKLIST_external.tsv,KANG_PROCS=36,KANG_THREADS=1,KANG_LOGS=$W/logs \
    $W/code/kang_workers.slurm | tail -n 1)
c=$(sbatch --parsable -d afterok:$p -a 0-3 -J kang_cellot -t 24:00:00 -o $W/logs/cellot_%A_%a.out \
    --export=ALL,CONFIDENCEOT_ENV=$NEW,KANG_WORKLIST=$W/WORKLIST_cellot.tsv,KANG_PROCS=16,KANG_THREADS=8,KANG_LOGS=$W/logs \
    $W/code/kang_workers.slurm | tail -n 1)
echo "$(date -Iseconds) prepare $p internal $i external $e cellot $c" | tee -a $W/SUBMITTED.txt
squeue -u ghzheng -h -r -o '%i %j %T %R'

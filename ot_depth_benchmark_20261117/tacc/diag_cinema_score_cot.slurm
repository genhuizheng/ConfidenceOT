#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -J otdb_diag
# User request 2026-11-30, no rerun of any benchmark row:
#  (1) score_confidenceot_ext.py: ConfidenceOT C1 (UOT and balanced backbone) on the 60 external-comparison units from
#      the saved v3-grid couplings and gates;
#  (2) diagnose_cinemaot.py on the 15 cinemaot_tutorial populations_disjoint rows (10 that never finished, 5 that did),
#      1 thread each as in the benchmark, fallback replay limited to 60 min per unit.
# Code is run from W/code (copies of the repository's run_external.py / otdb_common.py at the TACC checkout plus the two
# new scripts), so the TACC clone's working tree is not touched.
#   sbatch -o /scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/diag_20261130/job_%j.out diag_cinema_score_cot.slurm
# No set -e / -u / pipefail (TACC rules).

D=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117
W=$D/diag_20261130
C=$W/code
COT=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
OTB=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python
for v in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS; do export $v=1; done
mkdir -p "$W/cinema" "$W/confidenceot"
echo "start $(date -Iseconds) on $(hostname)"

"$COT" - "$D/splatter_ext/WORKLIST_main_v2.tsv" "$W/cinema/JOBS.txt" <<'EOF'
import sys, pandas as pd
w = pd.read_csv(sys.argv[1], sep="\t")
w = w[w.row_id.str.endswith("populations_disjoint__cinemaot_tutorial")]
open(sys.argv[2], "w").write("\n".join(w.job) + "\n")
print(len(w), "cinemaot_tutorial disjoint rows")
EOF

k=0
while IFS= read -r j; do
    [ -z "$j" ] && continue
    k=$((k + 1))
    "$OTB" -I "$C/diagnose_cinemaot.py" --job "$j" --out "$W/cinema" --budget-min 60 > "$W/cinema/diag_$k.log" 2>&1 &
done < "$W/cinema/JOBS.txt"
echo "$k diagnostics started"

"$COT" "$C/score_confidenceot_ext.py" --worklist "$D/splatter_ext/WORKLIST.tsv" --out "$W/confidenceot" --procs 24
wait
echo "finished $(date -Iseconds)"

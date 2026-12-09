#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -A MCB26031
#SBATCH -t 08:00:00
#SBATCH -J moscot_clade
# moscot baseline on the 9 L23 CRISPR lineage units (user 2026-12-08), one node:
#   1. 02_export_units.py  (otdb_otbench)  raw counts of each unit, exactly the v3 cells
#   2. 03_fit_moscot.py    (otdb_moscot)   moscot_bal and moscot_unbal per unit, 18 fits in parallel, 8 threads each
#   3. 04_score_moscot.py  (otdb_otbench)  met_cell_match, every cell retained
#   sbatch -o OUT/logs/moscot_%j.out --export=ALL,MB_OUT=OUT lineage_validation/baseline_ot_clade_20261208/moscot_baseline.slurm
# No set -e / -u / pipefail (TACC rules). Finished steps are skipped on a rerun.
module load gcc python3/3.11.8 2> /dev/null || module load python3
P=/scratch/10119/ghzheng/OT_project
repo=${CONFIDENCEOT_REPO:-$P/code/ConfidenceOT}
cd "$repo" || exit 1
export CONFIDENCEOT_REPO=$repo PYTHONPATH=$repo/src:$repo/cancer_metastasis:$repo/realdata_benchmark:$repo
PY_OT=$P/envs/otdb_otbench/bin/python
PY_MOSCOT=$P/envs/otdb_moscot/bin/python
units=$P/lineage_preprocessing_factorial_20261103/UNITS.tsv
bundles=$P/crispr_matrix_benchmark_20261108/bundles
clades=$P/v3_grid_rnacnv_20261123/inputs/a2_clades_all_cells_original.tsv.gz
D=lineage_validation/baseline_ot_clade_20261208
[ -n "$MB_OUT" ] || { echo "MB_OUT not set"; exit 1; }
mkdir -p "$MB_OUT/logs" "$MB_OUT/export" "$MB_OUT/fits"
echo "job ${SLURM_JOB_ID:-local} on $(hostname); out $MB_OUT; commit $(git rev-parse --short HEAD); $(date -Iseconds)"

OMP_NUM_THREADS=4 $PY_OT $D/02_export_units.py --units "$units" --out "$MB_OUT/export" > "$MB_OUT/logs/export.log" 2>&1
echo "export done $(date -Iseconds): $(ls "$MB_OUT"/export/*/export.json 2> /dev/null | wc -l) units"

export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 NUMBA_NUM_THREADS=8 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_force_host_platform_device_count=1"
for u in $(ls -d "$MB_OUT"/export/*/ 2> /dev/null); do
    n=$(basename "$u")
    for m in moscot_bal moscot_unbal; do
        $PY_MOSCOT $D/03_fit_moscot.py --unit "$u" --method $m --out "$MB_OUT/fits" > "$MB_OUT/logs/${n}__$m.log" 2>&1 &
    done
done
wait
echo "fits done $(date -Iseconds): $(ls "$MB_OUT"/fits/*/*/coupling.npz 2> /dev/null | wc -l) of 18; FAILED $(ls "$MB_OUT"/fits/*/*/FAILED 2> /dev/null | wc -l)"

OMP_NUM_THREADS=1 $PY_OT $D/04_score_moscot.py --fits "$MB_OUT/fits" --bundles "$bundles" --clades "$clades" --out "$MB_OUT/score" \
    > "$MB_OUT/logs/score.log" 2>&1
tail -3 "$MB_OUT/logs/score.log"
echo "finished $(date -Iseconds)"

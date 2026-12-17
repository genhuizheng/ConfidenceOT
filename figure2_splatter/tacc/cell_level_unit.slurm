#!/bin/bash
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -J fig2_cells
# Figure 2 f: the two predefined L5 rep-1 Case 2 units (source lost, target emerged), cell_level_unit.py, in parallel.
# CPU only; one BLAS thread per process, as the grid workers (so the refit check compares like with like).
# Code: the archived grid code (v3_grid_l0l6_20261217/code, commit 247d0a6; the v3 representation and fit code are
# unchanged since the 2026-11-04 grid apart from opt-in arguments). No set -e / -u / pipefail (TACC rules).
ROOT=/scratch/10119/ghzheng/OT_project/figure2_cell_level_20261217
CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
PY=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python
WL=/scratch/10119/ghzheng/OT_project/v3_grid_20261104/splatter/WORKLIST.tsv
export PYTHONPATH=$CODE/src:$CODE/cancer_metastasis:$CODE/realdata_benchmark:$CODE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd "$CODE" || exit 1
echo "start $(date -Iseconds) on $(hostname)"
for u in L5_batch_perturb_imbalance__rep1__N5000_rep1_L2_depth_dropout_population_lost \
         L5_batch_perturb_imbalance__rep1__N5000_rep1_L2_depth_dropout_population_emerged; do
    $PY "$ROOT/cell_level_unit.py" --repo "$CODE" --worklist "$WL" --unit "$u" --out "$ROOT/out" --workers 4 > "$ROOT/logs/$u.log" 2>&1 &
done
wait
echo "end $(date -Iseconds)"

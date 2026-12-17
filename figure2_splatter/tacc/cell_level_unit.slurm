#!/bin/bash
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -J fig2_cells
# Figure 2 f: six predefined Case 2 units (two L5 rep-1, four extreme L6 0.25), cell_level_unit.py, in parallel.
# CPU only; one BLAS thread per process, as the grid workers (so the refit check compares like with like).
# Code: the archived grid code (v3_grid_l0l6_20261217/code, commit 247d0a6; the v3 representation and fit code are
# unchanged since the 2026-11-04 grid apart from opt-in arguments). No set -e / -u / pipefail (TACC rules).
ROOT=/scratch/10119/ghzheng/OT_project/figure2_cell_level_20261217
CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
PY=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python
WL5=/scratch/10119/ghzheng/OT_project/v3_grid_20261104/splatter/WORKLIST.tsv
WL6=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/uot_l6/splatter/WORKLIST.tsv
export PYTHONPATH=$CODE/src:$CODE/cancer_metastasis:$CODE/realdata_benchmark:$CODE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd "$CODE" || exit 1
echo "start $(date -Iseconds) on $(hostname)"
# unit|worklist: the two L5 rep-1 Case 2 units (panel f) and the four extreme units (L6, the side keeping 0.25 of its
# cells, both directions, the median-F1 replicate of C1 ConfidenceOT-UOT; rule fixed before plotting)
for uw in L5_batch_perturb_imbalance__rep1__N5000_rep1_L2_depth_dropout_population_lost\|$WL5 \
          L5_batch_perturb_imbalance__rep1__N5000_rep1_L2_depth_dropout_population_emerged\|$WL5 \
          L6_cells0p25_source__rep1__N5000_rep1_L2_depth_dropout_population_lost\|$WL6 \
          L6_cells0p25_source__rep1__N5000_rep1_L2_depth_dropout_population_emerged\|$WL6 \
          L6_cells0p25_target__rep1__N5000_rep1_L2_depth_dropout_population_lost\|$WL6 \
          L6_cells0p25_target__rep2__N5000_rep2_L2_depth_dropout_population_emerged\|$WL6; do
    u=${uw%%|*}; wl=${uw#*|}
    $PY "$ROOT/cell_level_unit.py" --repo "$CODE" --worklist "$wl" --unit "$u" --out "$ROOT/out" --workers 4 > "$ROOT/logs/$u.log" 2>&1 &
done
wait
echo "end $(date -Iseconds)"

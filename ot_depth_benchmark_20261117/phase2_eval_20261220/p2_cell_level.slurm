#!/bin/bash
#SBATCH -J p2cell
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
# Figure 2 g cell-level data (p2_cell_level.py). Usage: sbatch p2_cell_level.slurm. No set -e / -u / pipefail.
module load gcc python3/3.11.8 2> /dev/null || module load python3
export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:$PATH
P2=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220
export PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code
export PYTHONPATH=$PROD_CODE/src:$PROD_CODE/cancer_metastasis:$PROD_CODE/realdata_benchmark:$PROD_CODE
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python "$P2/code/ot_depth_benchmark_20261117/phase2_eval_20261220/p2_cell_level.py" --worklist "$P2/out_v1/WORKLIST.tsv" \
    --out "$P2/cell_level_v2" --units L5_batch_perturb_imbalance:101:population_lost L5_batch_perturb_imbalance:101:population_emerged
echo "finished $(date -Iseconds)"

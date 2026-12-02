#!/bin/bash
#SBATCH -J appbio_fw
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 03:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_bio_20261201/logs/fw_%A_%a.out
# Figure framework export (20_framework_export.py): joint UMAP, ConfidenceOT-UOT transitions / links / rejection enrichment /
# OT-weighted programme change / DEG from the SAVED fits (no OT refit). One application per array task.
# No set -e / -u / pipefail.  sbatch --array=1-8 framework.slurm
module load gcc python3/3.11.8 2> /dev/null || module load python3
venv=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench
export PATH="$venv/bin:$PATH"
repo=/scratch/10119/ghzheng/OT_project/code/ConfidenceOT
base=/scratch/10119/ghzheng/OT_project/app_bio_20261201
export CONFIDENCEOT_REPO=$repo APP_BIO_DATA=/scratch/10119/ghzheng/OT_project APP_BIO_FM=$base/four_methods APP_BIO_OUT=$base/analysis APP_BIO_GMT=$base/reference
export CANCER_PILOT_ROOT=/scratch/10119/ghzheng/OT_project/cancer_pilots_20261201
export PYTHONPATH=$repo/src:$repo/ot_depth_benchmark_20261117:$repo/realdata_benchmark:$repo/realdata_benchmark/splatter_local:$repo/cancer_metastasis:$repo
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16 NUMBA_NUM_THREADS=16
apps=(sciplex2 zebrafish iwr1 kang larry franca_escalation franca_acute watermelon)
app=${apps[$((SLURM_ARRAY_TASK_ID-1))]}
echo "task $SLURM_ARRAY_TASK_ID app $app on $(hostname); $(date -Iseconds)"
cd $base/code/app_bio || exit 1
python 20_framework_export.py $app
echo "exit $? $(date -Iseconds)"

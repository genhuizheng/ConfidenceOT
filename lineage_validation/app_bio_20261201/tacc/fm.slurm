#!/bin/bash
#SBATCH -J appbio_fm
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_bio_20261201/logs/fm_%A_%a.out
# Four-method fits (BOT, UOT, ConfidenceOT-BOT, ConfidenceOT-UOT) on identical cells, one application unit per array task
# (10_four_methods.py; job names in fm_jobs.txt). Task k of NT runs every NT-th job, all in parallel on its node (per-user
# submit limit). Reads the production inputs and gates; writes app_bio_20261201/four_methods/.
# No set -e / -u / pipefail.  sbatch --array=1-6 fm.slurm
module load gcc python3/3.11.8 2> /dev/null || module load python3
venv=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench
export PATH="$venv/bin:$PATH"
repo=/scratch/10119/ghzheng/OT_project/code/ConfidenceOT
base=/scratch/10119/ghzheng/OT_project/app_bio_20261201
export CONFIDENCEOT_REPO=$repo APP_BIO_DATA=/scratch/10119/ghzheng/OT_project APP_BIO_FM=$base/four_methods APP_BIO_OUT=$base/analysis APP_BIO_GMT=$base/reference
export PYTHONPATH=$repo/src:$repo/ot_depth_benchmark_20261117:$repo/realdata_benchmark:$repo/realdata_benchmark/splatter_local:$repo/cancer_metastasis:$repo
export OMP_NUM_THREADS=24 OPENBLAS_NUM_THREADS=24 MKL_NUM_THREADS=24
NT=${SLURM_ARRAY_TASK_COUNT:-6}
jobs=$(awk -v k=$SLURM_ARRAY_TASK_ID -v n=$NT '(NR-1)%n==k-1' $base/code/app_bio/tacc/fm_jobs.txt)
echo "task $SLURM_ARRAY_TASK_ID of $NT on $(hostname); jobs: $jobs; repo $(cd $repo; git rev-parse --short HEAD); $(date -Iseconds)"
cd $base/code/app_bio || exit 1
for j in $jobs; do python 10_four_methods.py "$j" > $base/logs/fm_${j}.log 2>&1 & done
wait
echo "exit $(date -Iseconds)"; for j in $jobs; do tail -n 1 $base/logs/fm_${j}.log | cut -c1-200; done

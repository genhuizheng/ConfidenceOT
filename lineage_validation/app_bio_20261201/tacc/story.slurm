#!/bin/bash
#SBATCH -J appbio_story
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_bio_20261201/logs/story_%j.out
# Figure statistics from the four-method fits (11_ sciPlex2, 12_ zebrafish, 13_ IWR-1, 14_ Kang, 15_ LARRY): coverage,
# transport tables, origins, fate, relatives, DE tables, pseudobulk counts. GSEA / PyDESeq2 run locally (16_) on the
# small outputs (not installed in this venv). Reads only fits and inputs; writes app_bio_20261201/analysis/.
# No set -e / -u / pipefail.  sbatch --dependency=afterany:<fm array id> story.slurm
module load gcc python3/3.11.8 2> /dev/null || module load python3
venv=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench
export PATH="$venv/bin:$PATH"
repo=/scratch/10119/ghzheng/OT_project/code/ConfidenceOT
base=/scratch/10119/ghzheng/OT_project/app_bio_20261201
export CONFIDENCEOT_REPO=$repo APP_BIO_DATA=/scratch/10119/ghzheng/OT_project APP_BIO_FM=$base/four_methods APP_BIO_OUT=$base/analysis APP_BIO_GMT=$base/reference
export PYTHONPATH=$repo/src:$repo/ot_depth_benchmark_20261117:$repo/realdata_benchmark:$repo/realdata_benchmark/splatter_local:$repo/cancer_metastasis:$repo
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
cd $base/code/app_bio || exit 1
echo "job $SLURM_JOB_ID on $(hostname); $(date -Iseconds); fits: $(ls $base/four_methods/*/fit.json | wc -l)"
for s in 11_sciplex2_story 12_zebrafish_story 13_iwr1_story 14_kang_story 15_larry_story; do
  python $s.py > $base/logs/${s}_${SLURM_JOB_ID}.log 2>&1 &
done
wait
echo "exit $(date -Iseconds)"; tail -n 3 $base/logs/1?_*_${SLURM_JOB_ID}.log

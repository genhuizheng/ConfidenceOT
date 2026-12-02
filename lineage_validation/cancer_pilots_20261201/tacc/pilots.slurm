#!/bin/bash
#SBATCH -J cancer_pilots
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 08:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/cancer_pilots_20261201/logs/pilots_%j.out
# Cancer longitudinal pilots (Watermelon PC9 GSE150949, Kuramochi acute / adapted GSE247688, CLL ibrutinib GSE111014):
# + Fran莽a 2024 escalation series (GSE206125 Kuramochi, GSE247684 A375 / PC9; 05_ convert).
# 01_ / 05_ convert GEO deposits to AnnData, 03_ CLL light-chain call, 02_ four-method fits (12 in parallel), 04_ biology tables.
# Downloaded data are read with python -I. No set -e / -u / pipefail.  sbatch pilots.slurm
module load gcc python3/3.11.8 2> /dev/null || module load python3
venv=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench
export PATH="$venv/bin:$PATH"
repo=/scratch/10119/ghzheng/OT_project/code/ConfidenceOT
root=/scratch/10119/ghzheng/OT_project/cancer_pilots_20261201
code=$root/code
export CONFIDENCEOT_REPO=$repo CANCER_PILOT_ROOT=$root APP_BIO_CODE=/scratch/10119/ghzheng/OT_project/app_bio_20261201/code/app_bio
export APP_BIO_GMT=/scratch/10119/ghzheng/OT_project/app_bio_20261201/reference
echo "job $SLURM_JOB_ID on $(hostname); $(date -Iseconds)"
cd $code || exit 1
if [[ ! -e $root/h5ad/cll_ibrutinib.h5ad ]]; then
  OMP_NUM_THREADS=8 python -I 01_convert.py $root/raw $root/h5ad > $root/logs/convert_${SLURM_JOB_ID}.log 2>&1 &
fi
if [[ ! -e $root/h5ad/franca_pc9.h5ad ]]; then
  OMP_NUM_THREADS=8 python -I 05_franca_convert.py $root/raw $root/h5ad > $root/logs/franca_convert_${SLURM_JOB_ID}.log 2>&1 &
fi
wait
grep -v -i warn $root/logs/convert_${SLURM_JOB_ID}.log $root/logs/franca_convert_${SLURM_JOB_ID}.log | tail -n 8
if [[ ! -e $root/h5ad/cll_ibrutinib_annotated.h5ad ]]; then
  python -I 03_annotate_cll.py $root/h5ad/cll_ibrutinib.h5ad $root/h5ad/cll_ibrutinib_annotated.h5ad > $root/logs/annotate_${SLURM_JOB_ID}.log 2>&1
fi
tail -n 20 $root/logs/annotate_${SLURM_JOB_ID}.log
export OMP_NUM_THREADS=12 OPENBLAS_NUM_THREADS=12 MKL_NUM_THREADS=12
python -I -c "import importlib.util,sys; s=importlib.util.spec_from_file_location('m','02_four_methods.py'); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); print('\n'.join(m.jobs()))" > $root/jobs.txt
echo "$(wc -l < $root/jobs.txt) pairs"
xargs -P 12 -I{} sh -c 'python -I 02_four_methods.py {} > '$root'/logs/fm_{}.log 2>&1' < $root/jobs.txt
grep -h " s {" $root/logs/fm_*.log | cut -c1-220
OMP_NUM_THREADS=32 python -I 04_pilot_story.py > $root/logs/story_${SLURM_JOB_ID}.log 2>&1
tail -n 3 $root/logs/story_${SLURM_JOB_ID}.log
echo "exit $(date -Iseconds)"

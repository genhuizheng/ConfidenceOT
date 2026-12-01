#!/bin/bash
#SBATCH -J app_posthoc
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_search_20261117/logs/posthoc_%j.out
# Post-hoc analyses of the finished application rows (11_posthoc_baselines.py; no OT fit): rebuilt OT coordinates with a
# run.json cost check, kNN baselines (kang, zebrafish, splintr, LARRY in vitro) and depth-stratified rejection (all
# application data sets + LARRY in vitro). Reads only; writes $app/posthoc_20261130/. No set -e / -u / pipefail.
#   sbatch lineage_validation/app_search_20261117/tacc/posthoc.slurm

module load gcc python3/3.11.8 2> /dev/null || module load python3
venv=${V3_VENV:-/scratch/10119/ghzheng/OT_project/envs/otdb_otbench}
export PATH="$venv/bin:$PATH"
repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
app=/scratch/10119/ghzheng/OT_project/app_search_20261117
out=$app/posthoc_20261130
export PYTHONPATH=$repo/src:$repo/cancer_metastasis:$repo/realdata_benchmark:$repo
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
cd "$repo" || exit 1
if [[ -e "$out/knn_identity.tsv" ]]; then echo "$out exists; not overwritten"; exit 1; fi
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
/usr/bin/time -v python -I lineage_validation/app_search_20261117/11_posthoc_baselines.py --app "$app" \
    --larry-root /scratch/10119/ghzheng/OT_project/larry_20261112 --out "$out" --parts coords_knn depth
echo "exit $? $(date -Iseconds)"

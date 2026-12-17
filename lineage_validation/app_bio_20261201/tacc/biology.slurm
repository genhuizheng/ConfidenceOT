#!/bin/bash
#SBATCH -J zf_biology
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_bio_20261201/logs/zf_biology_%j.out
# Zebrafish biological exploration (user 2026-12-17) on the completed full-cell run (job 1241553, zf_full_20261216).
# 1 comparators (GPU): gate-free UOT and balanced OT on the production coordinates, every unit, both configurations.
# 2 analysis (CPU env): census, rejection landscape, joint dynamics, flows vs independent / UOT / BOT, programmes,
#   treatment and vehicle-matched tables, exploratory figures. Nothing is refitted in ConfidenceOT; M4-R is not rerun.
# Outputs: app_bio_20261201/zf_bio_20261217/. A finished comparator unit is skipped, so resubmitting resumes.
# No set -e / -u / pipefail (TACC rules). sbatch lineage_validation/app_bio_20261201/tacc/biology.slurm

repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
root=/scratch/10119/ghzheng/OT_project/app_search_20261117/full_20261216/zebrafish
zf=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_full_20261216
out=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_bio_20261217
cpu_py=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python
gpu_py=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
mkdir -p "$out" || exit 1
cd "$repo" || exit 1
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
nvidia-smi --query-gpu=name,memory.total --format=csv || echo "nvidia-smi failed"
module load gcc python3/3.11.8 2> /dev/null || module load python3
export CONFIDENCEOT_REPO=$repo
export PYTHONPATH=$repo/src:$repo/ot_depth_benchmark_20261117:$repo/realdata_benchmark:$repo/realdata_benchmark/splatter_local:$repo/cancer_metastasis:$repo
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
script=lineage_validation/app_bio_20261201/32_zebrafish_biology.py

echo "=== comparators $(date -Iseconds)"
"$gpu_py" $script comparators --root "$root" --zf "$zf" --out "$out" > "$out/comparators_${SLURM_JOB_ID:-local}.log" 2>&1
echo "comparators exit $?"; grep -E "UOT|BOT|done|Error|Traceback" "$out/comparators_${SLURM_JOB_ID:-local}.log" | cut -c1-250

echo "=== analysis $(date -Iseconds)"
/usr/bin/time -v "$cpu_py" -W ignore $script analysis --root "$root" --zf "$zf" --out "$out" > "$out/analysis_${SLURM_JOB_ID:-local}.log" 2>&1
echo "analysis exit $?"; grep -E "census|rejection|flows|programmes|figures|all done|NON-INTEGER|Elapsed|Maximum resident|Error|Traceback" "$out/analysis_${SLURM_JOB_ID:-local}.log" | cut -c1-250
echo "all done $(date -Iseconds)"

#!/bin/bash
#SBATCH -J zf_main_embed
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_bio_20261201/logs/zf_main_embed_%j.out
# Zebrafish main figure (user 2026-12-17): one joint UMAP of all 140,379 untreated cells (l5best representation, display
# only) + fibroblast-lineage and Myelin sub-UMAPs + production gates (job 1241553) + marker expression. Full cells.
# No set -e / -u / pipefail (TACC rules). sbatch lineage_validation/app_bio_20261201/tacc/zf_main_embed.slurm

repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
root=/scratch/10119/ghzheng/OT_project/app_search_20261117/full_20261216/zebrafish
zf=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_full_20261216
out=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_main_20261217
cpu_py=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python
mkdir -p "$out" || exit 1
cd "$repo" || exit 1
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16 NUMBA_NUM_THREADS=16
/usr/bin/time -v "$cpu_py" -W ignore lineage_validation/app_bio_20261201/35_zebrafish_main_figure.py embed \
    --root "$root" --zf "$zf" --repo "$repo" --out "$out" > "$out/embed_${SLURM_JOB_ID:-local}.log" 2>&1
echo "embed exit $?"; grep -E "joint PCA|umap|all done|Elapsed|Maximum resident|Error|Traceback|Assertion" "$out/embed_${SLURM_JOB_ID:-local}.log" | cut -c1-250
echo "all done $(date -Iseconds)"

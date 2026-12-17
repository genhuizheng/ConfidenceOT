#!/bin/bash
#SBATCH -J zf_fig_embed
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_bio_20261201/logs/zf_fig_embed_%j.out
# Zebrafish application figure (user 2026-12-17): per-cell UMAP (production l5best coordinates) + marker expression of
# every fibroblast-lineage cell in the untreated 3->7 and 7->30 dpi units. Full cells; reads job 1241553 outputs only.
# No set -e / -u / pipefail (TACC rules). sbatch lineage_validation/app_bio_20261201/tacc/zf_figure_embed.slurm

repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
root=/scratch/10119/ghzheng/OT_project/app_search_20261117/full_20261216/zebrafish
zf=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_full_20261216
out=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_figure_20261217
cpu_py=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python
mkdir -p "$out" || exit 1
cd "$repo" || exit 1
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16 NUMBA_NUM_THREADS=16
/usr/bin/time -v "$cpu_py" -W ignore lineage_validation/app_bio_20261201/34_zebrafish_application_figure.py embed \
    --root "$root" --zf "$zf" --out "$out" > "$out/embed_${SLURM_JOB_ID:-local}.log" 2>&1
echo "embed exit $?"; grep -E "embed|all done|Elapsed|Maximum resident|Error|Traceback|Assertion" "$out/embed_${SLURM_JOB_ID:-local}.log" | cut -c1-250
echo "all done $(date -Iseconds)"

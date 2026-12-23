#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 12:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/app_tables_%j.out
# UMAP-centred application tables (user 2026-12-23): 10_application_tables.py <dataset> <stage> for every stage given,
# in order; every cell of the dataset's fitted pairs; reads the rerun outputs only (no OT fit). Examples:
#   sbatch -J zf_cells  lineage_validation/app_full_20261220/tacc/app_tables.slurm zebrafish cells
#   sbatch -J zf_deg    lineage_validation/app_full_20261220/tacc/app_tables.slurm zebrafish deg gsea
#   sbatch -J zf_links  lineage_validation/app_full_20261220/tacc/app_tables.slurm zebrafish links
#   sbatch -J ltl_all   lineage_validation/app_full_20261220/tacc/app_tables.slurm ltl331 cells deg gsea links
#   sbatch -J fper_all  lineage_validation/app_full_20261220/tacc/app_tables.slurm franca_per cells deg gsea links
# No set -e / -u / pipefail (TACC rules).

O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
repo=${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}
py=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
ds=$1; shift
out=$R/analysis/$ds
mkdir -p "$out" "$R/logs" || exit 1
cd "$repo" || exit 1
export PYTHONPATH=$repo/src
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16 NUMBA_NUM_THREADS=16
extra=""
[ "$ds" = "zebrafish" ] && extra="--orth $R/reference/zfin_human_orthos.txt"
[ "$ds" = "ltl331" ] && extra="--programs $R/reference/Sar2026_TableS2_markers.tsv"
case "$ds" in franca_per|franca_res) extra="--programs $R/reference/franca2024_programs.tsv";; esac
echo "job ${SLURM_JOB_ID:-local} $ds on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
fail=0
for st in "$@"; do
    echo "=== $st start $(date -Iseconds)"
    /usr/bin/time -v "$py" -W ignore lineage_validation/app_full_20261220/10_application_tables.py "$ds" "$st" \
        --manifest "$R/inputs/$ds/manifest.csv" --ot "$R/ot/$ds" --gmt "$R/reference/h.all.v2025.1.Hs.symbols.gmt" $extra \
        --out "$out" --threads 16 > "$out/${st}_${SLURM_JOB_ID:-local}.log" 2>&1
    rc=$?; echo "=== $st exit $rc"; [ $rc -eq 0 ] || fail=1
    grep -E "Elapsed|Maximum resident|Error|Traceback|Assertion" "$out/${st}_${SLURM_JOB_ID:-local}.log" | cut -c1-250
    tail -n 3 "$out/${st}_${SLURM_JOB_ID:-local}.log" | cut -c1-300
done
echo "all done $(date -Iseconds)"
exit $fail

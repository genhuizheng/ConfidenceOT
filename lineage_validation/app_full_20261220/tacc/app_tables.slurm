#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 08:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/zf_untreated_%j.out
# Untreated zebrafish Figure 3 tables (user 2026-12-23): 10_zebrafish_untreated.py stages, every untreated cell, reads
# the rerun outputs only (no OT fit). Stages run in the order given:
#   sbatch -J zf_cells lineage_validation/app_full_20261220/tacc/zf_untreated.slurm cells
#   sbatch -J zf_deg   lineage_validation/app_full_20261220/tacc/zf_untreated.slurm deg gsea
#   sbatch -J zf_links lineage_validation/app_full_20261220/tacc/zf_untreated.slurm links
# No set -e / -u / pipefail (TACC rules).

O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
repo=${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}
py=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
out=$R/analysis/zebrafish_untreated
mkdir -p "$out" "$R/logs" || exit 1
cd "$repo" || exit 1
export PYTHONPATH=$repo/src
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16 NUMBA_NUM_THREADS=16
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
fail=0
for st in "$@"; do
    echo "=== $st start $(date -Iseconds)"
    /usr/bin/time -v "$py" -W ignore lineage_validation/app_full_20261220/10_zebrafish_untreated.py "$st" \
        --manifest "$R/inputs/zebrafish/manifest.csv" --ot "$R/ot/zebrafish" \
        --gmt "$R/reference/h.all.v2025.1.Hs.symbols.gmt" --orth "$R/reference/zfin_human_orthos.txt" \
        --out "$out" --threads 16 > "$out/${st}_${SLURM_JOB_ID:-local}.log" 2>&1
    rc=$?; echo "=== $st exit $rc"; [ $rc -eq 0 ] || fail=1
    grep -E "Elapsed|Maximum resident|Error|Traceback|Assertion" "$out/${st}_${SLURM_JOB_ID:-local}.log" | cut -c1-250
    tail -n 3 "$out/${st}_${SLURM_JOB_ID:-local}.log" | cut -c1-300
done
echo "all done $(date -Iseconds)"
exit $fail

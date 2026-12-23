#!/bin/bash
#SBATCH -J franca_prep
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/franca_prep_%j.out
# Franca et al. 2024 HGSOC PDX (GSE247690): the two deposited count matrices -> one h5ad per GEO sample (with the
# download audit), then the 11 OT unit sides and the manifest, then the shared input audit for this dataset.
# Every authors' QC-passed cell is kept; the authors' G1 restriction is carried as a label, not applied.
#   sbatch lineage_validation/app_full_20261220/tacc/franca_pdx_prep.slurm
# No set -e / -u / pipefail (TACC rules).

O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
D=$O/data/franca2024_pdx
repo=${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}
py=$O/envs/otdb_otbench/bin/python
gpu_py=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python   # has openpyxl, for the xlsx reference step
cd "$repo" || exit 1
mkdir -p "$R/logs" "$D/h5ad" "$D/audit" || exit 1
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
fail=0
echo "=== convert $(date -Iseconds)"
/usr/bin/time -v "$py" -I lineage_validation/app_full_20261220/04_franca_pdx_convert.py \
    --raw "$D/raw" --out "$D" > "$D/logs/convert_${SLURM_JOB_ID:-local}.log" 2>&1
rc=$?; echo "convert exit $rc"; [ $rc -eq 0 ] || fail=1
grep -E "Elapsed|Maximum resident|Error|Traceback" "$D/logs/convert_${SLURM_JOB_ID:-local}.log" | cut -c1-250
tail -n 25 "$D/logs/convert_${SLURM_JOB_ID:-local}.log" | cut -c1-250
if [ $fail -eq 0 ]; then
    echo "=== prepare $(date -Iseconds)"
    /usr/bin/time -v "$py" -I lineage_validation/app_full_20261220/01_prepare.py franca_pdx \
        --h5ad-root "$D/h5ad" --out "$R/inputs" > "$R/logs/prep_franca_pdx_${SLURM_JOB_ID:-local}.log" 2>&1
    rc=$?; echo "prepare exit $rc"; [ $rc -eq 0 ] || fail=1
    grep -E "Elapsed|Maximum resident|Error|Traceback" "$R/logs/prep_franca_pdx_${SLURM_JOB_ID:-local}.log" | cut -c1-250
    tail -n 15 "$R/logs/prep_franca_pdx_${SLURM_JOB_ID:-local}.log" | cut -c1-250
fi
echo "=== authors' reference sets $(date -Iseconds)"
mkdir -p "$R/reference"
"$gpu_py" -I lineage_validation/app_full_20261220/05_franca_pdx_reference.py \
    --xlsx "$D/paper/41586_2024_7690_MOESM3_ESM.xlsx" --out "$R/reference" \
    > "$D/logs/reference_${SLURM_JOB_ID:-local}.log" 2>&1
rc=$?; echo "reference exit $rc"; [ $rc -eq 0 ] || fail=1
cut -c1-120 "$D/logs/reference_${SLURM_JOB_ID:-local}.log" | tail -n 30
if [ $fail -eq 0 ]; then
    echo "=== audit $(date -Iseconds)"
    "$py" -I lineage_validation/app_full_20261220/03_audit_inputs.py --inputs "$R/inputs" --out "$R/audit" \
        > "$R/logs/audit_franca_${SLURM_JOB_ID:-local}.log" 2>&1
    echo "audit exit $?"; tail -n 5 "$R/logs/audit_franca_${SLURM_JOB_ID:-local}.log" | cut -c1-250
    echo "manifest: $(($(wc -l < "$R/inputs/franca_pdx/manifest.csv") - 1)) units"
fi
echo "all done $(date -Iseconds) fail=$fail"
exit $fail

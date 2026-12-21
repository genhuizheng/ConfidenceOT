#!/bin/bash
#SBATCH -J appfull_prep
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 08:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/prepare_%j.out
# Full-cell inputs for every application (user 2026-12-20; rules 20261220: Kang keeps unannotated singlets, SPLINTR
# every GEX cell, CLL every PBMC): 06_prepare_tacc.py --cap 0 for the app-search datasets,
# 01_prepare.py for LARRY in vitro and the cancer applications; zebrafish (job 1240893, already every cell) and LTL331
# (raw counts, every cell) reuse their manifests. Time and peak memory per dataset in logs/prep_<dataset>_<jobid>.log.
# No set -e / -u / pipefail (TACC rules).   sbatch lineage_validation/app_full_20261220/tacc/prepare.slurm

O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
repo=${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}
py=$O/envs/otdb_otbench/bin/python
cd "$repo" || exit 1
mkdir -p "$R/inputs" "$R/logs" || exit 1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
fail=0
for ds in sciplex2 kang schiebinger celegans pancreas splintr larry_invivo; do
    echo "=== $ds start $(date -Iseconds)"
    /usr/bin/time -v "$py" -I lineage_validation/app_search_20261117/06_prepare_tacc.py --dataset "$ds" --cap 0 --rules 20261220 \
        --data "$O/app_search_20261117/data" --out "$R/inputs" > "$R/logs/prep_${ds}_${SLURM_JOB_ID:-local}.log" 2>&1
    rc=$?; echo "=== $ds exit $rc"; [ $rc -eq 0 ] || fail=1
    grep -E "Elapsed|Maximum resident" "$R/logs/prep_${ds}_${SLURM_JOB_ID:-local}.log"
done
echo "=== cancer start $(date -Iseconds)"
/usr/bin/time -v "$py" -I lineage_validation/app_full_20261220/01_prepare.py cancer --h5ad-root "$O/cancer_pilots_20261201/h5ad" \
    --out "$R/inputs" > "$R/logs/prep_cancer_${SLURM_JOB_ID:-local}.log" 2>&1
rc=$?; echo "=== cancer exit $rc"; [ $rc -eq 0 ] || fail=1
echo "=== larry_invitro start $(date -Iseconds)"
/usr/bin/time -v "$py" -I lineage_validation/app_full_20261220/01_prepare.py larry_invitro --counts "$R/upload/counts_recovered.h5ad" \
    --out "$R/inputs" > "$R/logs/prep_larry_invitro_${SLURM_JOB_ID:-local}.log" 2>&1
rc=$?; echo "=== larry_invitro exit $rc"; [ $rc -eq 0 ] || fail=1
mkdir -p "$R/inputs/zebrafish" "$R/inputs/ltl331"
cp "$O/app_search_20261117/full_20261216/zebrafish/manifest.csv" "$R/inputs/zebrafish/manifest.csv" || fail=1
cp "$O/ltl331_confidenceot/inputs/manifest_raw.csv" "$R/inputs/ltl331/manifest.csv" || fail=1
echo "=== audit $(date -Iseconds)"
"$py" -I lineage_validation/app_full_20261220/03_audit_inputs.py --inputs "$R/inputs" --out "$R/audit" > "$R/logs/audit_${SLURM_JOB_ID:-local}.log" 2>&1
echo "audit exit $?"; cat "$R/logs/audit_${SLURM_JOB_ID:-local}.log" | cut -c1-250
for m in "$R"/inputs/*/manifest.csv; do echo "$m $(($(wc -l < "$m") - 1)) units"; done
echo "all done $(date -Iseconds) fail=$fail"
exit $fail

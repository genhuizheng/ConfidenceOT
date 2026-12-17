#!/bin/bash
#SBATCH -J zf_full_ot
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_bio_20261201/logs/zf_full_ot_%j.out
# Full-cell zebrafish ConfidenceOT-UOT production run (user 2026-12-16). Step 0: provenance against production sciPlex2 rows.
# Then 31_zebrafish_full_ot.py on the 8 treatment units
# (app_search_20261117/full_20261216/zebrafish, every author cell, written by job 1240893), two configurations
# (l5best primary, logcpm sensitivity). Coordinates in the production environment (otdb_otbench, CPU torch), then
# calibration, dense + blockwise fits, per-cell outputs and reductions on the GPU, then the QC summary. A finished
# (configuration, unit) is skipped, so resubmitting resumes.
# Outputs: app_bio_20261201/zf_full_20261216/<config>/<unit>/ and zf_full_20261216/summary/
# No set -e / -u / pipefail (TACC rules). sbatch lineage_validation/app_bio_20261201/tacc/full_ot.slurm

repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
root=/scratch/10119/ghzheng/OT_project/app_search_20261117/full_20261216/zebrafish
out=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_full_20261216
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
[[ -e "$root/manifest.csv" ]] || { echo "no $root/manifest.csv; stop"; exit 1; }
script=lineage_validation/app_bio_20261201/31_zebrafish_full_ot.py

echo "=== 0 provenance $(date -Iseconds)"
# This script against the production v3 rows on three sciPlex2 Nutlin units (100 / 50 / 5 uM), both configurations,
# production manifest index and seeds; locally (2026-12-16) l5best gave 0 gate differences on all three.
prod=/scratch/10119/ghzheng/OT_project/app_search_20261117/sciplex2
pv=$out/provenance; mkdir -p "$pv"
units="sciPlex2_Nutlin_0_to_100uM sciPlex2_Nutlin_0_to_50uM sciPlex2_Nutlin_0_to_5uM"
"$cpu_py" $script coords --root "$prod" --out "$pv" --only $units > "$pv/coords.log" 2>&1
"$gpu_py" $script fit --root "$prod" --out "$pv" --only $units > "$pv/fit.log" 2>&1
"$cpu_py" $script provenance --root "$prod" --out "$pv" --only $units --prod-rows "$prod/ot_20261123/rows" > "$pv/provenance.log" 2>&1
echo "provenance exit $?"; cat "$pv/provenance.log" | cut -c1-300

echo "=== coords $(date -Iseconds)"
/usr/bin/time -v "$cpu_py" $script coords --root "$root" --out "$out" > "$out/coords_${SLURM_JOB_ID:-local}.log" 2>&1
echo "coords exit $?"; grep -E "^(l5best|logcpm)|Elapsed|Maximum resident|Error" "$out/coords_${SLURM_JOB_ID:-local}.log"

echo "=== fit $(date -Iseconds)"
"$gpu_py" -c "import torch; print(torch.__version__, torch.version.cuda, torch.cuda.is_available())"
"$gpu_py" $script fit --root "$root" --out "$out" > "$out/fit_${SLURM_JOB_ID:-local}.log" 2>&1
echo "fit exit $?"; grep -E "^(l5best|logcpm|done)|Error|Traceback" "$out/fit_${SLURM_JOB_ID:-local}.log" | cut -c1-300

echo "=== summary $(date -Iseconds)"
"$cpu_py" $script summary --root "$root" --out "$out" > "$out/summary_${SLURM_JOB_ID:-local}.log" 2>&1
echo "summary exit $?"; tail -n 5 "$out/summary_${SLURM_JOB_ID:-local}.log"
echo "all done $(date -Iseconds)"

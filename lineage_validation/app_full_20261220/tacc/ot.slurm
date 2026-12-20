#!/bin/bash
#SBATCH -J appfull_ot
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 24:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/ot_%x_%j.out
# One application, every unit, every cell (user 2026-12-20): 02_ot.py coords (CPU env) -> fit (GPU, dense + blockwise)
# -> summary. Finished units are skipped, so resubmitting resumes.
#   sbatch -J ot_<dataset> lineage_validation/app_full_20261220/tacc/ot.slurm <dataset>
# No set -e / -u / pipefail (TACC rules).
ds=$1
O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
repo=${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}
cpu_py=$O/envs/otdb_otbench/bin/python
gpu_py=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
man=$R/inputs/$ds/manifest.csv
out=$R/ot/$ds
[ -n "$ds" ] && [ -e "$man" ] || { echo "no manifest for '$ds'"; exit 1; }
mkdir -p "$out" || exit 1
cd "$repo" || exit 1
echo "job ${SLURM_JOB_ID:-local} $ds on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
nvidia-smi --query-gpu=name,memory.total --format=csv || echo "nvidia-smi failed"
module load gcc python3/3.11.8 2> /dev/null || module load python3
export CONFIDENCEOT_REPO=$repo
export PYTHONPATH=$repo/src:$repo/ot_depth_benchmark_20261117:$repo/realdata_benchmark:$repo/realdata_benchmark/splatter_local:$repo/cancer_metastasis:$repo
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
s=lineage_validation/app_full_20261220/02_ot.py
echo "=== coords $(date -Iseconds)"
/usr/bin/time -v "$cpu_py" $s coords --manifest "$man" --out "$out" > "$out/coords_${SLURM_JOB_ID:-local}.log" 2>&1
echo "coords exit $?"; grep -vE "Warning|warn" "$out/coords_${SLURM_JOB_ID:-local}.log" | grep -E "gate|Elapsed|Maximum resident|Error|Traceback" | cut -c1-250
echo "=== fit $(date -Iseconds)"
"$gpu_py" $s fit --manifest "$man" --out "$out" > "$out/fit_${SLURM_JOB_ID:-local}.log" 2>&1
echo "fit exit $?"; grep -E "gates from|done|Error|Traceback" "$out/fit_${SLURM_JOB_ID:-local}.log" | cut -c1-250
echo "=== summary $(date -Iseconds)"
"$cpu_py" $s summary --manifest "$man" --out "$out" > "$out/summary_${SLURM_JOB_ID:-local}.log" 2>&1
echo "summary exit $?"; cut -c1-250 "$out/summary_${SLURM_JOB_ID:-local}.log"
echo "all done $(date -Iseconds)"

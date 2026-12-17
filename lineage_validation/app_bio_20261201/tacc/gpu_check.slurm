#!/bin/bash
#SBATCH -J zf_gpu_check
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_bio_20261201/logs/zf_gpu_check_%j.out
# GPU check before the full-cell zebrafish run (user 2026-12-16). A check only; nothing downstream reads it.
#   1  full-cell inputs: 06_prepare_tacc.py --dataset zebrafish --cap 0 --zebrafish-units treatment (8 units: the time
#      steps of untreated, morphine, morphine + IWR-1; every author cell) -> app_search_20261117/full_20261216/zebrafish
#      (skipped if its manifest exists; never overwritten)
#   2  coordinates in the production environment (otdb_otbench, CPU torch): 30_zebrafish_gpu_check.py --stage coords
#   3  the CUDA environment: the first of the candidates whose torch sees the GPU
#   4  30_zebrafish_gpu_check.py --stage fit: A dense on the GPU from the smallest unit up, B blockwise against dense
#      (criterion A), C blockwise on the units dense could not run
# Outputs: app_bio_20261201/zf_gpu_check_20261216/ (CHECK_SUMMARY.json, units/*.json, coords/*.npz)
# No set -e / -u / pipefail (TACC rules). Submit from anywhere: sbatch lineage_validation/app_bio_20261201/tacc/gpu_check.slurm

repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
app=/scratch/10119/ghzheng/OT_project/app_search_20261117
full=$app/full_20261216
out=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_gpu_check_20261216
mkdir -p "$out" || exit 1
cd "$repo" || exit 1
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
nvidia-smi || echo "nvidia-smi failed"

module load gcc python3/3.11.8 2> /dev/null || module load python3
cpu_py=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python
export CONFIDENCEOT_REPO=$repo
export PYTHONPATH=$repo/src:$repo/ot_depth_benchmark_20261117:$repo/realdata_benchmark:$repo/realdata_benchmark/splatter_local:$repo/cancer_metastasis:$repo
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16

echo "=== 1 prepare $(date -Iseconds)"
if [[ -e "$full/zebrafish/manifest.csv" ]]; then
    echo "$full/zebrafish/manifest.csv exists; not overwritten"
else
    /usr/bin/time -v "$cpu_py" -I lineage_validation/app_search_20261117/06_prepare_tacc.py --dataset zebrafish --data "$app/data" \
        --out "$full" --cap 0 --zebrafish-units treatment > "$out/prepare.log" 2>&1
    echo "prepare exit $?"; grep -E "Elapsed|Maximum resident|Error" "$out/prepare.log"
fi
[[ -e "$full/zebrafish/manifest.csv" ]] || { echo "no manifest; stop"; exit 1; }
cat "$full/zebrafish/prep/units.tsv"

echo "=== 2 coordinates $(date -Iseconds)"
/usr/bin/time -v "$cpu_py" lineage_validation/app_bio_20261201/30_zebrafish_gpu_check.py --stage coords --root "$full/zebrafish" \
    --out "$out" > "$out/coords.log" 2>&1
echo "coords exit $?"; grep -vE "^\s" "$out/coords.log" | tail -n 12; grep -E "Elapsed|Maximum resident" "$out/coords.log"

echo "=== 3 CUDA environment $(date -Iseconds)"
gpu_py=""
for cand in /scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python /scratch/10119/ghzheng/OT_project/envs/otdb_cfm/bin/python; do
    if "$cand" -c "import torch, sys; print(torch.__version__, torch.version.cuda, torch.cuda.is_available()); sys.exit(0 if torch.cuda.is_available() else 1)"; then
        gpu_py=$cand; break
    fi
    echo "no CUDA from $cand"
done
[[ -n "$gpu_py" ]] || { echo "no environment sees the GPU; stop"; exit 1; }
echo "using $gpu_py"
"$gpu_py" -c "import confidenceot, numpy, scipy, pandas; print(confidenceot.__file__, numpy.__version__, scipy.__version__, pandas.__version__)"

echo "=== 4 fits $(date -Iseconds)"
"$gpu_py" lineage_validation/app_bio_20261201/30_zebrafish_gpu_check.py --stage fit --root "$full/zebrafish" --out "$out" \
    --dense-until 3000 --stop-at 5400 > "$out/fit.log" 2>&1
echo "fit exit $?"
grep -E "dense|criterion A|blockwise|step|ERROR|Error" "$out/fit.log" | cut -c1-400
echo "all done $(date -Iseconds)"

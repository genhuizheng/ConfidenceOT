#!/bin/bash
#SBATCH -J zf_two_stories
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_bio_20261201/logs/zf_two_stories_%j.out
# Zebrafish two stories + LINNAEUS checks (user 2026-12-17), full cells, on the completed run (job 1241553).
# 1 gpu (CUDA env): rebuild the production ConfidenceOT-UOT coupling from potentials.npz (checked against flows.tsv),
#   gate-free UOT / BOT, UOT / BOT refitted on the retained cells, randomisation nulls, kNN composition.
# 2 analysis (CPU env): decomposition, nulls, per-heart, incoming, retained vs rejected genes / programmes,
#   Myelin identity, LINNAEUS coverage / clade tests / ancestry similarity, figures.
# Outputs: app_bio_20261201/zf_two_stories_20261217/. A finished gpu unit is skipped, so resubmitting resumes.
# No set -e / -u / pipefail (TACC rules). sbatch lineage_validation/app_bio_20261201/tacc/two_stories.slurm

repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
root=/scratch/10119/ghzheng/OT_project/app_search_20261117/full_20261216/zebrafish
zf=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_full_20261216
prev=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_bio_20261217
meta=/scratch/10119/ghzheng/OT_project/app_search_20261117/data/zebrafish_heart_moslin_figshare
out=/scratch/10119/ghzheng/OT_project/app_bio_20261201/zf_two_stories_20261217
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
script=lineage_validation/app_bio_20261201/33_zebrafish_two_stories.py
args="--root $root --zf $zf --prev $prev --meta $meta --out $out"

echo "=== gpu $(date -Iseconds)"
"$gpu_py" $script gpu $args > "$out/gpu_${SLURM_JOB_ID:-local}.log" 2>&1
echo "gpu exit $?"; grep -E "CoT|UOT|BOT|done|Error|Traceback|Assertion" "$out/gpu_${SLURM_JOB_ID:-local}.log" | cut -c1-300

echo "=== analysis $(date -Iseconds)"
/usr/bin/time -v "$cpu_py" -W ignore $script analysis $args > "$out/analysis_${SLURM_JOB_ID:-local}.log" 2>&1
echo "analysis exit $?"; grep -E "decomposition|^de |identity|lineage|all done|Elapsed|Maximum resident|Error|Traceback" "$out/analysis_${SLURM_JOB_ID:-local}.log" | cut -c1-250
echo "all done $(date -Iseconds)"

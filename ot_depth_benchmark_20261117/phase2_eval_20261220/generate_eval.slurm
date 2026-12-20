#!/bin/bash
#SBATCH -J p2gen
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 06:00:00
#SBATCH -A MCB26031
# Phase 2 evaluation data (PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md, Step 2): one eval replicate per array task.
# Same generator, parameters and builders as the selection data (splatter_n5000_default_paired_20261103:
# 20_generate_n5000.R --param-set splatter_default --pairing paired; 21_build_conditions_n5000.py; L6 by
# l6_cellnumber_20261216/build_l6.py), new seeds only:
#   replicate label 100 + r (r = SLURM_ARRAY_TASK_ID = 1..3), so pair ids read N5000_rep10r_... and never collide
#   generation seed 20261219 + 1000 r + 137 k (k: L0 0, L1 1, L2-L5 2; L3-L5 take L2's seed, as the selection data)
#   conditions builder seed (20_build_conditions.py) 20260925 + 7919 x label + 104729 x level index (label 101-103)
#   L6 subsampling seed (build_l6.py) 20261216 + 1000 x label + case index + 10 x side index (label 101-103)
# No native identity check (there is no native generation for these seeds). No set -e / -u / pipefail.
repo=/scratch/10119/ghzheng/OT_project/code/ConfidenceOT
P2=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220
ROOT=$P2/data
r=${SLURM_ARRAY_TASK_ID:-1}
label=$(( 100 + r ))
cd "$repo" || exit 1
rscript=$repo/benchmark/tacc/rscript.sh
mkdir -p "$ROOT/logs"
echo "eval replicate $r (label $label), repo commit $(git rev-parse --short HEAD), $(date -Iseconds)"
one_level() {
    local level=$1 idx seed gen cond
    case $level in
        L0_matched) idx=0 ;;
        L1_depth) idx=1 ;;
        *) idx=2 ;;
    esac
    seed=$(( 20261219 + 1000 * r + 137 * idx ))
    gen=$ROOT/generated/N5000/rep$label/$level
    cond=$ROOT/conditions/N5000/rep$label/$level
    if [[ ! -f "$gen/GENERATION_DONE" ]]; then
        echo "== generate $level seed $seed"
        $rscript realdata_benchmark/splatter_n5000/20_generate_n5000.R --out "$gen" --n 5000 --replicate "$label" --level "$level" --seed "$seed" --param-set splatter_default --pairing paired \
            || { echo "generation FAILED: $level"; return 1; }
    fi
    source /home1/10119/ghzheng/.bashrc
    conda activate /scratch/10119/ghzheng/conda_envs/worldmodel_withconfidenceot
    export PYTHONPATH=$repo/src:$repo/cancer_metastasis:$repo/realdata_benchmark:$repo
    if [[ ! -f "$cond/manifest.csv" ]]; then
        python realdata_benchmark/splatter_n5000/21_build_conditions_n5000.py --generated "$gen" --out "$cond" --n-cells 5000 --replicate "$label" --level "$level" \
            || { echo "conditions FAILED: $level"; return 1; }
    fi
    echo "== $level done seed $seed $(date -Iseconds)"
}
status=0
levels=(L0_matched L1_depth L2_depth_dropout L3_batch L4_batch_perturb L5_batch_perturb_imbalance)
pids=()
for level in "${levels[@]}"; do
    ( one_level "$level" ) > "$ROOT/logs/generate_rep${label}_${level}.log" 2>&1 &
    pids+=("$!")
done
for i in "${!pids[@]}"; do
    wait "${pids[$i]}" || { echo "level ${levels[$i]} FAILED"; status=1; }
done
cat "$ROOT"/logs/generate_rep${label}_*.log
[[ $status == 0 ]] || exit 1
source /home1/10119/ghzheng/.bashrc
conda activate /scratch/10119/ghzheng/conda_envs/confidenceot_20261123
export PYTHONPATH=$repo/src:$repo/cancer_metastasis:$repo/realdata_benchmark:$repo
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -I "$P2/code/ot_depth_benchmark_20261117/l6_cellnumber_20261216/build_l6.py" build --src-root "$ROOT" --root "$P2" --reps "$label" || exit 1
echo "eval replicate $r finished $(date -Iseconds)"

#!/bin/bash
#SBATCH -J appfull_prov
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/provenance_%j.out
# 02_ot.py against config-selection rows (cs_run.py, job 1251983) of the selected configuration, benchmark seeds
# (20260925), coordinates computed single-threaded as the benchmark was (cs_run.slurm OMP_NUM_THREADS=1). Branches:
# gate open (L0 equal sizes, L5 emerged, L6 0.25-source shared) and gate closed (L5 disjoint, 4 anchors; L6 0.25-source
# rep2 emerged, 277 anchors). The fewer-than-5-anchors fallback occurs in none of the 144 benchmark fits of this
# configuration, so it has no benchmark row. Reported, not a gate: numbers in provenance/*/PROVENANCE.json.
#   sbatch lineage_validation/app_full_20261220/tacc/provenance.slurm
O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
repo=${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}
cpu_py=$O/envs/otdb_otbench/bin/python
gpu_py=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
W=$O/ot_depth_benchmark_20261117/config_selection_20261219/out_full/WORKLIST.tsv
cd "$repo" || exit 1
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
module load gcc python3/3.11.8 2> /dev/null || module load python3
export CONFIDENCEOT_REPO=$repo
export PYTHONPATH=$repo/src:$repo/ot_depth_benchmark_20261117:$repo/realdata_benchmark:$repo/realdata_benchmark/splatter_local:$repo/cancer_metastasis:$repo
s=lineage_validation/app_full_20261220/02_ot.py
for key in "L0_matched	1	all_shared" "L5_batch_perturb_imbalance	1	population_emerged" "L6_cells0p25_source	1	all_shared" \
           "L5_batch_perturb_imbalance	1	populations_disjoint" "L6_cells0p25_source	2	population_emerged"; do
    lev=$(echo "$key" | cut -f1); rep=$(echo "$key" | cut -f2); bc=$(echo "$key" | cut -f3)
    row=$(awk -F'\t' -v l="$lev" -v r="$rep" -v b="$bc" '$1==l && $2==r && $4==b && $8=="ranknm512-expected|none|scale|cos|pca50"' "$W" | head -1)
    [ -n "$row" ] || { echo "no worklist row for $key"; continue; }
    pid=$(echo "$row" | cut -f3); man=$(echo "$row" | cut -f6); brow=$(echo "$row" | cut -f10)
    pv=$R/provenance/${lev}__rep${rep}__${bc}; mkdir -p "$pv"
    echo "=== $lev rep$rep $bc $pid $(date -Iseconds)"
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
        "$cpu_py" $s coords --manifest "$man" --out "$pv" --only "$pid" --pca-seed-base 20260925 --fit-seed 20260925 > "$pv/coords.log" 2>&1
    OMP_NUM_THREADS=16 "$gpu_py" $s fit --manifest "$man" --out "$pv" --only "$pid" --pca-seed-base 20260925 --fit-seed 20260925 --labels none > "$pv/fit.log" 2>&1
    "$cpu_py" $s provenance --out "$pv" --only "$pid" --bench-row "$brow" > "$pv/provenance.log" 2>&1
    grep -vE "Warn|warn" "$pv/coords.log" | tail -n 2 | cut -c1-300; grep -E "gates from|Error|Traceback" "$pv/fit.log" | cut -c1-300
    cut -c1-1500 "$pv/provenance.log"
done
echo "all done $(date -Iseconds)"

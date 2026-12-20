#!/bin/bash
#SBATCH -J appfull_prov
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/provenance_%j.out
# 02_ot.py against config-selection rows (cs_run.py, job 1251983) of the selected configuration on three Splatter units,
# with the benchmark's seeds (20260925): weighted coordinates (sha) and gate decision must be identical, M4-E per-cell
# gates may differ only at the decision boundary (CPU NumPy there, CUDA float64 here). Exit 1 otherwise, so the
# application jobs (afterok) do not start.   sbatch lineage_validation/app_full_20261220/tacc/provenance.slurm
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
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
s=lineage_validation/app_full_20261220/02_ot.py
fail=0
for key in "L5_batch_perturb_imbalance	1	population_emerged" "L6_cells0p25_source	1	all_shared" "L6_cells0p25_source	1	population_lost"; do
    lev=$(echo "$key" | cut -f1); rep=$(echo "$key" | cut -f2); bc=$(echo "$key" | cut -f3)
    row=$(awk -F'\t' -v l="$lev" -v r="$rep" -v b="$bc" '$1==l && $2==r && $4==b && $8=="ranknm512-expected|none|scale|cos|pca50"' "$W" | head -1)
    [ -n "$row" ] || { echo "no worklist row for $key"; fail=1; continue; }
    pid=$(echo "$row" | cut -f3); man=$(echo "$row" | cut -f6); brow=$(echo "$row" | cut -f10)
    pv=$R/provenance/${lev}__rep${rep}__${bc}; mkdir -p "$pv"
    echo "=== $lev rep$rep $bc $pid"
    "$cpu_py" $s coords --manifest "$man" --out "$pv" --only "$pid" --pca-seed-base 20260925 --fit-seed 20260925 > "$pv/coords.log" 2>&1
    "$gpu_py" $s fit --manifest "$man" --out "$pv" --only "$pid" --pca-seed-base 20260925 --fit-seed 20260925 --labels none > "$pv/fit.log" 2>&1
    "$cpu_py" $s provenance --out "$pv" --only "$pid" --bench-row "$brow" > "$pv/provenance.log" 2>&1
    tail -n 3 "$pv/coords.log" "$pv/fit.log" | cut -c1-300; cat "$pv/provenance.log" | cut -c1-900
    "$cpu_py" -c "
import json,sys
r=json.load(open('$pv/PROVENANCE.json'))['$pid']
ok=r['coordinates_identical'] and r['gate_decision_identical'] and r['gate_differences']<=0.005*r['cells']
print('PROVENANCE', 'PASS' if ok else 'FAIL', r['gate_differences'], 'of', r['cells']); sys.exit(0 if ok else 1)" || fail=1
done
echo "all done $(date -Iseconds) fail=$fail"
exit $fail

#!/bin/bash
#SBATCH -J franca_all
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/franca_all_%j.out
# Franca et al. 2024 HGSOC PDX (GSE247690), the whole chain in one slot because the gg queue is a day deep:
#   convert -> authors' reference sets -> unit inputs -> OT coords / fit / summary -> the figure tables ->
#   the biology answer tables -> the shared input audit.
# Every stage is resumable: convert, prepare and each 10_application_tables.py stage are skipped when their outputs
# exist, and 02_ot.py skips a finished unit. Resubmitting continues where the previous slot stopped.
#   sbatch lineage_validation/app_full_20261220/tacc/franca_pdx_all.slurm
# No set -e / -u / pipefail (TACC rules).

O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
D=$O/data/franca2024_pdx
repo=${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}
cpu_py=$O/envs/otdb_otbench/bin/python
gpu_py=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
man=$R/inputs/franca_pdx/manifest.csv
otd=$R/ot/franca_pdx
cd "$repo" || exit 1
mkdir -p "$R/logs" "$R/reference" "$D/h5ad" "$D/audit" "$D/logs" "$otd" || exit 1
J=${SLURM_JOB_ID:-local}
echo "job $J on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
nvidia-smi --query-gpu=name,memory.total --format=csv || echo "nvidia-smi failed"
module load gcc python3/3.11.8 2> /dev/null || module load python3
export CONFIDENCEOT_REPO=$repo
export PYTHONPATH=$repo/src:$repo/ot_depth_benchmark_20261117:$repo/realdata_benchmark:$repo/realdata_benchmark/splatter_local:$repo/cancer_metastasis:$repo
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16 NUMBA_NUM_THREADS=16
s=lineage_validation/app_full_20261220
fail=0

run() {   # run <label> <logfile> <command...>
    lab=$1; log=$2; shift 2
    echo "=== $lab start $(date -Iseconds)"
    /usr/bin/time -v "$@" > "$log" 2>&1
    rc=$?
    echo "=== $lab exit $rc"
    grep -E "Elapsed \(wall|Maximum resident|Error|Traceback|AssertionError|SystemExit" "$log" | cut -c1-220
    tail -n 12 "$log" | cut -c1-220
    [ $rc -eq 0 ] || fail=1
    return $rc
}

if [ -e "$D/h5ad/resistance_R32.h5ad" ]; then
    echo "=== convert already done, skipping"
else
    run convert "$D/logs/convert_$J.log" "$cpu_py" -I $s/04_franca_pdx_convert.py --raw "$D/raw" --out "$D"
fi
[ $fail -eq 0 ] && run reference "$D/logs/reference_$J.log" "$gpu_py" -I $s/05_franca_pdx_reference.py \
    --xlsx "$D/paper/41586_2024_7690_MOESM3_ESM.xlsx" --out "$R/reference"
if [ $fail -eq 0 ] && [ ! -e "$man" ]; then
    run prepare "$R/logs/prep_franca_pdx_$J.log" "$cpu_py" -I $s/01_prepare.py franca_pdx \
        --h5ad-root "$D/h5ad" --out "$R/inputs"
fi

if [ $fail -eq 0 ]; then
    run coords "$otd/coords_$J.log" "$cpu_py" $s/02_ot.py coords --manifest "$man" --out "$otd"
fi
if [ $fail -eq 0 ]; then
    run fit "$otd/fit_$J.log" "$gpu_py" $s/02_ot.py fit --manifest "$man" --out "$otd"
    grep -E "gates from" "$otd/fit_$J.log" | cut -c1-220
fi
if [ $fail -eq 0 ]; then
    run summary "$otd/summary_$J.log" "$cpu_py" $s/02_ot.py summary --manifest "$man" --out "$otd"
    cut -c1-240 "$otd/summary_$J.log"
fi

if [ $fail -eq 0 ]; then
    for ds in franca_per franca_res; do
        out=$R/analysis/$ds
        mkdir -p "$out"
        for st in cells deg gsea links; do
            case $st in
                cells) done_file=$out/cells.tsv.gz;;
                deg)   done_file=$out/deg_index.tsv;;
                gsea)  done_file=$out/gsea_index.tsv;;
                links) done_file=$out/links_rebuild_check.tsv;;
            esac
            if [ -e "$done_file" ]; then echo "=== $ds/$st already done, skipping"; continue; fi
            run "$ds/$st" "$out/${st}_$J.log" "$gpu_py" -W ignore $s/10_application_tables.py "$ds" "$st" \
                --manifest "$man" --ot "$otd" --gmt "$R/reference/h.all.v2025.1.Hs.symbols.gmt" \
                --programs "$R/reference/franca2024_programs.tsv" --out "$out" --threads 16
            [ $fail -eq 0 ] || break
        done
        [ $fail -eq 0 ] || break
    done
fi

if [ $fail -eq 0 ]; then
    run biology "$R/analysis/biology_$J.log" "$gpu_py" -I $s/12_franca_pdx_biology.py \
        --analysis "$R/analysis" --ot "$otd" --out "$R/analysis/franca_biology"
fi
if [ $fail -eq 0 ]; then
    run audit "$R/logs/audit_franca_$J.log" "$cpu_py" -I $s/03_audit_inputs.py --inputs "$R/inputs" --out "$R/audit"
fi
echo "all done $(date -Iseconds) fail=$fail"
exit $fail

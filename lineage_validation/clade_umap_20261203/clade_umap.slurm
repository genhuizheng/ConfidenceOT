#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -A MCB26031
#SBATCH -t 04:00:00
#SBATCH -J clade_umap
# Joint clade UMAP per mouse (01_clade_umap.py), RNA only: 11 KP-Tracer + 4 Quinn mice, one process per mouse on one node.
#   sbatch -o LOGDIR/clade_umap_%j.out --export=ALL,CU_OUT=OUT[,CU_ARGS=--cnv] lineage_validation/clade_umap_20261203/clade_umap.slurm
# No set -e / -u / pipefail (TACC rules).
module load gcc python3/3.11.8 2> /dev/null || module load python3
P=/scratch/10119/ghzheng/OT_project
export PATH="${CU_VENV:-$P/envs/otdb_otbench}/bin:$PATH"
repo=${CONFIDENCEOT_REPO:-$P/code/ConfidenceOT}
cd "$repo" || exit 1
export PYTHONPATH=$repo/src:$repo/cancer_metastasis:$repo/realdata_benchmark:$repo
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMBA_NUM_THREADS=4
units=$P/lineage_preprocessing_factorial_20261103/UNITS.tsv
bundles=$P/crispr_matrix_benchmark_20261108/bundles
clades=$P/v3_grid_rnacnv_20261123/inputs/a2_clades_all_cells_original.tsv.gz
mkdir -p "$CU_OUT/logs"
echo "job ${SLURM_JOB_ID:-local} on $(hostname); out $CU_OUT; commit $(git rev-parse --short HEAD); $(date -Iseconds)"
for m in $(awk -F'	' 'NR > 1 {print $3 "_" $4}' "$units" | sort -u); do
    python lineage_validation/clade_umap_20261203/01_clade_umap.py --units "$units" --bundles "$bundles"         --clades "$clades" --out "$CU_OUT" --mice "$m" ${CU_ARGS} > "$CU_OUT/logs/$m.log" 2>&1 &
done
wait
echo "finished $(date -Iseconds)"; ls "$CU_OUT"/*/*/umap.tsv.gz | wc -l

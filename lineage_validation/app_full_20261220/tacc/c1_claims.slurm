#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/c1_claims_%j.out
# C1-era application claims recomputed on the rerun with the readouts' own code (13_c1_claims_check.py; user 2026-12-28).
#   sbatch -J c1_claims lineage_validation/app_full_20261220/tacc/c1_claims.slurm
# No set -e / -u / pipefail (TACC rules).
O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
repo=${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}
py=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
cd "$repo" || exit 1
export PYTHONPATH=$repo/src OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
echo "job ${SLURM_JOB_ID:-local} on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
/usr/bin/time -v "$py" -W ignore lineage_validation/app_full_20261220/13_c1_claims_check.py --root "$R" \
    --gmt "$R/reference/h.all.v2025.1.Hs.symbols.gmt" \
    --gmx "$O/app_search_20261117/data/schiebinger_wot_tutorial/data/gene_sets.gmx" --out "$R/analysis/c1_claims"
echo "exit $? $(date -Iseconds)"

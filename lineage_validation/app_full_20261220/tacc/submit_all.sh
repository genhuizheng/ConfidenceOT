#!/bin/bash
# Submit the full-cell application rerun (user 2026-12-20): provenance and input preparation first, then one gh job per
# application after both succeed (zebrafish and LTL331 inputs exist already, so they wait for provenance only).
#   bash lineage_validation/app_full_20261220/tacc/submit_all.sh
O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
cd "${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}" || exit 1
mkdir -p "$R/logs"
t=lineage_validation/app_full_20261220/tacc
prov=$(sbatch --parsable $t/provenance.slurm) || exit 1
prep=$(sbatch --parsable $t/prepare.slurm) || exit 1
echo "provenance $prov  prepare $prep" | tee -a "$R/SUBMITTED.txt"
for ds in zebrafish ltl331; do
    j=$(sbatch --parsable -J "ot_$ds" --dependency=afterok:$prov $t/ot.slurm $ds); echo "$ds $j" | tee -a "$R/SUBMITTED.txt"
done
for ds in sciplex2 kang schiebinger celegans pancreas splintr larry_invivo larry_invitro watermelon kuramochi_acute_adapted \
          franca_kuramochi franca_a375 franca_pc9 cll; do
    j=$(sbatch --parsable -J "ot_$ds" --dependency=afterok:$prov:$prep $t/ot.slurm $ds); echo "$ds $j" | tee -a "$R/SUBMITTED.txt"
done

#!/bin/bash
# Submit the full-cell application rerun (user 2026-12-20). Provenance is a report, not a gate (user: lift the bar):
# the application jobs wait for it to finish (afterany), and for the input preparation to succeed (afterok).
# application after both succeed (zebrafish and LTL331 inputs exist already, so they wait for provenance only).
#   bash lineage_validation/app_full_20261220/tacc/submit_all.sh
O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
cd "${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}" || exit 1
mkdir -p "$R/logs"
t=lineage_validation/app_full_20261220/tacc
# TACC sbatch prints a banner even with --parsable: keep the numeric line only
sb() { sbatch --parsable "$@" 2> /dev/null | grep -E "^[0-9]+$"; }
prov=$(sb $t/provenance.slurm) || exit 1
prep=$(sb $t/prepare.slurm) || exit 1
echo "provenance $prov  prepare $prep" | tee -a "$R/SUBMITTED.txt"
for ds in zebrafish ltl331; do
    j=$(sb -J "ot_$ds" --dependency=afterany:$prov $t/ot.slurm $ds); echo "$ds $j" | tee -a "$R/SUBMITTED.txt"
done
for ds in sciplex2 kang schiebinger celegans pancreas splintr larry_invivo larry_invitro watermelon kuramochi_acute_adapted \
          franca_kuramochi franca_a375 franca_pc9 cll; do
    j=$(sb -J "ot_$ds" --dependency=afterany:$prov,afterok:$prep $t/ot.slurm $ds); echo "$ds $j" | tee -a "$R/SUBMITTED.txt"
done

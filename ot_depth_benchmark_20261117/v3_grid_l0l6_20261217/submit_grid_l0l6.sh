#!/bin/bash
# Frozen-calibration-v3 preprocessing grid (296 configurations) on the Splatter N = 5,000 levels the 2026-11 grids did
# not cover: L0 and the six L6 arms (user 2026-12-17: "grid要跑"). Both ConfidenceOT backbones, as for L1-L5:
#   uot  as v3_grid_20261104/splatter      (V3_BACKBONE=uot)
#   bot  as v3_grid_bot_20261118/splatter  (V3_BACKBONE=balanced)
# plus one environment check (check_uot): 16 rows of the 2026-11-04 UOT grid (rep 1, L1 and L5, keys
# ranknm256-midrank|none and logcpm|none, 128 configurations) refitted with this code and venv; compare_check.py compares
# them with the original rows.
#
#   bash submit_grid_l0l6.sh [--dry-run] all | check | uot_l0 | uot_l6 | bot_l0 | bot_l6
#   bash submit_grid_l0l6.sh status
#
# Code: $ROOT/code, the git archive of one commit (COMMIT file), so the shared checkout is only read.
# Environment: the otdb_otbench venv (V3_VENV), as the L6 internal fits and the RNA + CNV v3 runs (the conda
# interpreter was removed by the scratch purge; the venv gave the conda gates on 49 KP units x 2 configurations).
# Each part: submit_v3.sh splatter chain with V3_NO_PILOT = worklist -> run (N gg nodes x 24 h, resumable) -> collect;
# no pilot (L1-L5 timing is known). 19 gg nodes in all (user 2026-12-17: about 20 nodes), within the 20-running cap.
# Outputs: $ROOT/<part>/splatter (WORKLIST, rows/, RESULTS_grid_v3tacc.tsv), the same layout as the L1-L5 grids,
# couplings saved (coupling_m4e.npz / coupling_m4r.npz) as there.
# No set -e / -u / pipefail (TACC rules).

ROOT=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217
code=$ROOT/code
venv=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench
src_l05=/scratch/10119/ghzheng/OT_project/splatter_n5000_default_paired_20261103
src_l6=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/l6_cellnumber_20261216/data
L6LV="L6_cells0p75_source L6_cells0p5_source L6_cells0p25_source L6_cells0p75_target L6_cells0p5_target L6_cells0p25_target"
dry=""
[[ "$1" == "--dry-run" ]] && { dry="--dry-run"; shift; }
what=$1
[[ -f "$code/COMMIT" ]] || { echo "no $code/COMMIT: extract the code archive first" >&2; exit 1; }

part() {  # $1 part name, $2 backbone, $3 splatter root, $4 build_worklist extra args, $5 nodes
    echo "== $1: backbone $2, nodes $5, worklist args: $4" >&2
    CONFIDENCEOT_REPO=$code V3_VENV=$venv V3_ROOT=$ROOT/$1 V3_SPLATTER_ROOT=$3 V3_BACKBONE=$2 V3_WL_EXTRA="$4" V3_NO_PILOT=1 \
        bash "$code/realdata_benchmark/v3_grid/tacc/submit_v3.sh" $dry --nodes "$5" --hours 24 splatter chain
}

case $what in
    check)  part check_uot uot "$src_l05" "--levels L1_depth L5_batch_perturb_imbalance --replicates 1 --keys 'ranknm256-midrank|none' 'logcpm|none'" 1 ;;
    uot_l0) part uot_l0 uot "$src_l05" "--levels L0_matched" 2 ;;
    uot_l6) part uot_l6 uot "$src_l6" "--levels $L6LV" 7 ;;
    bot_l0) part bot_l0 balanced "$src_l05" "--levels L0_matched" 2 ;;
    bot_l6) part bot_l6 balanced "$src_l6" "--levels $L6LV" 7 ;;
    all)
        for p in check uot_l0 uot_l6 bot_l0 bot_l6; do bash "$0" $dry "$p" || exit 1; done ;;
    status)
        for p in check_uot uot_l0 uot_l6 bot_l0 bot_l6; do
            [[ -d "$ROOT/$p/splatter" ]] || continue
            echo -n "$p  "; CONFIDENCEOT_REPO=$code V3_ROOT=$ROOT/$p bash "$code/realdata_benchmark/v3_grid/tacc/submit_v3.sh" splatter status | tail -n 1
        done ;;
    *) echo "usage: bash submit_grid_l0l6.sh [--dry-run] all|check|uot_l0|uot_l6|bot_l0|bot_l6|status" >&2; exit 2 ;;
esac

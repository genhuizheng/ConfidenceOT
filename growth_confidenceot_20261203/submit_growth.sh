#!/bin/bash
# Growth-aware ConfidenceOT on the CRISPR lineage units (user 2026-12-03): KP-Tracer + Quinn, the lineage factorial's
# UNITS.tsv (113 units), keys l5best 'ranknm256-midrank|none' (config scale|cos|pca50) and logcpm_pca 'logcpm|none'
# (config noscale|sqeuc|pca30), the same two configurations as the RNA + CNV runs (226 rows per mode). WOT gene lists
# (Cell.cycle, Apoptosis), WOT default birth / death curves, dt = 1. See growth_worker.py and DESIGN.md.
#
#   bash growth_confidenceot_20261203/submit_growth.sh [--dry-run] abc|d genesets|worklist|run|status
#
# MODE      abc  root $base/baseline (production fit, unchanged) + $base/A, $base/B, $base/C (written by the same fits)
#           d    root $base/D (scores regressed out of the coordinates, growth in the marginal, recalibrated)
# genesets  check $GROWTH_GENE_SETS has 'Cell.cycle' and 'Apoptosis' (read only)
# worklist  build_worklist.py --dataset kp (new root only)
# run       N gg nodes on WORKLIST.tsv (cap 40 jobs)
# status    rows done / failed / open (read only)
# The user submits. No set -e / -u / pipefail (TACC rules).

dry_run=0; mode=""; stage=""
while (( $# )); do
    case "$1" in
        --dry-run) dry_run=1; shift ;;
        abc|d) mode=$1; shift ;;
        genesets|worklist|run|status) stage=$1; shift ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done
[[ -n "$mode" && -n "$stage" ]] || { echo "usage: bash $0 [--dry-run] abc|d genesets|worklist|run|status" >&2; exit 2; }
repo=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
venv=${V3_VENV:-/scratch/10119/ghzheng/OT_project/envs/otdb_otbench}
base=${GROWTH_BASE:-/scratch/10119/ghzheng/OT_project/growth_confidenceot_20261203}
sets=${GROWTH_GENE_SETS:-$base/reference/wot_gene_sets.gmx}
units=${V3_KP_UNITS:-/scratch/10119/ghzheng/OT_project/lineage_preprocessing_factorial_20261103/UNITS.tsv}
root=$base/baseline; [[ $mode == d ]] && root=$base/D
nodes=${GROWTH_NODES:-2}; hours=${GROWTH_HOURS:-24}; procs=${GROWTH_PROCS:-36}; fitw=${GROWTH_FIT_WORKERS:-4}
configs="ranknm256-midrank|none|scale|cos|pca50;logcpm|none|noscale|sqeuc|pca30"
export PYTHONPATH=$repo/src:$repo/cancer_metastasis:$repo/realdata_benchmark:$repo
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

run() { if (( dry_run )); then echo "DRY RUN  $*" >&2; else "$@"; fi; }
[[ -x "$venv/bin/python" ]] || { echo "missing $venv/bin/python" >&2; exit 1; }

case $stage in
genesets)
    [[ -f "$sets" ]] || { echo "missing $sets (the WOT tutorial's data/gene_sets.gmx)" >&2; exit 1; }
    cd "$repo" || exit 1
    timeout 120 "$venv/bin/python" -c "
import sys; sys.path.insert(0, 'growth_confidenceot_20261203')
from pathlib import Path
import growth_worker as gw
s = gw.read_gene_sets(Path('$sets'))
for k in ('Cell.cycle', 'Apoptosis'):
    print(k, len(s[k]) if k in s else 'MISSING', s.get(k, [])[:8])
print('all sets:', sorted(s))
"
    ;;
worklist)
    [[ -f "$units" ]] || { echo "missing $units" >&2; exit 1; }
    [[ -e "$root/WORKLIST.tsv" ]] && { echo "$root/WORKLIST.tsv exists; left as it is" >&2; exit 0; }
    cd "$repo" || exit 1
    run timeout 600 "$venv/bin/python" realdata_benchmark/v3_grid/build_worklist.py --dataset kp --root "$root" --kp-units "$units" \
        --keys 'ranknm256-midrank|none' 'logcpm|none'
    ;;
run)
    for f in "$root/WORKLIST.tsv" "$sets"; do [[ -e "$f" ]] || { echo "missing $f" >&2; exit 1; }; done
    queued=$(squeue -u "$USER" -h -r 2> /dev/null | wc -l)
    (( dry_run || queued + nodes <= 40 )) || { echo "$queued queued; $nodes more would pass the cap of 40" >&2; exit 3; }
    run mkdir -p "$root/logs/workers" || exit 1
    run sbatch --parsable --array=0-$((nodes - 1)) -t "$hours:00:00" -J "growth_$mode" -o "$root/logs/run_%A_%a.out" \
        --export=ALL,CONFIDENCEOT_REPO="$repo",V3_VENV="$venv",V3_WORKLIST="$root/WORKLIST.tsv",V3_PROCS="$procs",V3_FIT_WORKERS="$fitw",V3_LOGS="$root/logs/workers",V3_MAX_LARGE=4,V3_LARGE_SIZE=2e7,V3_CONFIGS="$configs",GROWTH_MODE="$mode",GROWTH_GENE_SETS="$sets" \
        "$repo/growth_confidenceot_20261203/growth_workers.slurm"
    ;;
status)
    n=$(tail -n +2 "$root/WORKLIST.tsv" | wc -l)
    ok=$(ls "$root"/rows/*/*/SUCCESS 2> /dev/null | wc -l); bad=$(ls "$root"/rows/*/*/FAILED 2> /dev/null | wc -l)
    echo "$mode rows $n: SUCCESS $ok, FAILED $bad, open $((n - ok - bad))"
    if [[ $mode == abc ]]; then
        for a in A B C; do echo "  $a configurations DONE: $(ls "$base/$a"/rows/*/*/*/DONE 2> /dev/null | wc -l)"; done
    fi
    for f in $(ls "$root"/rows/*/*/FAILED 2> /dev/null | head -5); do echo "-- $f"; cat "$f"; echo; done
    ;;
esac

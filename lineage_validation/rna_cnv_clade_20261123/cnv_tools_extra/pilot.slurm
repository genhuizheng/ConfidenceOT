#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 10:00:00
#SBATCH -A MCB26031
#SBATCH -J cnvx_pilot
# Pilot of the additional CNV-tool candidates on KP-Tracer 3724, KP-Tracer 3457 and Quinn 10k (user 2026-12-01). The
# three tools run side by side, each over the three units in turn, every unit under /usr/bin/time -v (wall time, peak
# memory). Then qc_pilot.py: coverage, finite / non-constant values, barcode alignment, and the 02_run_pair.py
# cnv_coordinates loader on every output. No full 15-unit run.
#   sbatch -o $BASE/logs/cnvx_pilot_%j.out pilot.slurm        (CNVX_TOOLS / CNVX_UNITS to narrow)
# No set -e / -u / pipefail (TACC rules).

REPO=${CONFIDENCEOT_REPO:-/scratch/10119/ghzheng/OT_project/code/ConfidenceOT}
HERE=${CNVX_HERE:-$REPO/lineage_validation/rna_cnv_clade_20261123/cnv_tools_extra}
BASE=${RNACNV_BASE:-/scratch/10119/ghzheng/OT_project/v3_grid_rnacnv_20261123}
ENVS=/work/10119/ghzheng/vista/envs
VENV=${V3_VENV:-/scratch/10119/ghzheng/OT_project/envs/otdb_otbench}
OUT=$BASE/cnv_exports_extra
LOGS=$BASE/logs/cnv_tools_extra
TOOLS=${CNVX_TOOLS:-"infercna genomicinstability cnvkit pycopykat pyinfercnv"}
UNITS=${CNVX_UNITS:-"KPTracer/3724 KPTracer/3457 Quinn2021/10k"}
HG38=$(find "$ENVS/cnvx_cnvkit" -name "ensembl-gene-info.hg38.tsv" 2> /dev/null | head -1)
MM10=$ENVS/cnvx_cnvkit/share/ensembl-gene-info.mm.grcm39.tsv
mkdir -p "$OUT" "$LOGS"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "pilot $(date -Iseconds) on $(hostname); tools $TOOLS; units $UNITS"

one() {  # tool unit
    local t=$1 u=$2 ds=${2%/*} sp=mouse
    [[ $ds == Quinn2021 ]] && sp=human
    local o=$OUT/$t/$u log=$LOGS/${t}_${ds}_${2#*/} noref=0
    [[ $t == *_noref ]] && { noref=1; t=${t%_noref}; }   # second try on KP (user 2026-12-01): no reference given
    mkdir -p "$(dirname "$o")"
    case $t in
        infercna) cmd=("$ENVS/cnvx_infercna/bin/Rscript" "$HERE/run_extra_tool.R" infercna "$BASE/cnv_inputs/$u" "$o" "$sp") ;;
        genomicinstability) cmd=("$ENVS/cnvx_genomicinstability/bin/Rscript" "$HERE/run_extra_tool.R" genomicinstability "$BASE/cnv_inputs/$u" "$o" "$sp") ;;
        cnvkit) res=$MM10; [[ $sp == human ]] && res=$HG38
                cmd=(env PATH="$ENVS/cnvx_cnvkit/bin:$PATH" "$ENVS/cnvx_cnvkit/bin/python" "$HERE/run_cnvkit.py" "$BASE/cnv_inputs/$u" "$o" "$sp" "$res") ;;
        pycopykat|pyinfercnv) cmd=("$ENVS/cnvx_pyports/bin/python" "$HERE/run_pyports.py" "$t" "$BASE/cnv_inputs/$u" "$o" "$sp" 16) ;;
    esac
    CNVX_NOREF=$noref /usr/bin/time -v -o "$log.time" "${cmd[@]}" > "$log.log" 2>&1 && echo "DONE $t $u" || echo "FAILED $t $u"
}
for t in $TOOLS; do
    ( for u in $UNITS; do one "$t" "$u"; done ) &
done
wait
module load gcc python3/3.11.8 2> /dev/null
export PATH=$VENV/bin:$PATH PYTHONPATH=$REPO/src:$REPO/cancer_metastasis:$REPO
python "$HERE/qc_pilot.py" --out "$OUT" --logs "$LOGS" --repo "$REPO" --tools $TOOLS --units $UNITS
echo "done $(date -Iseconds)"

#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 12:00:00
#SBATCH -A MCB26031
#SBATCH -o /scratch/10119/ghzheng/OT_project/app_full_20261220/logs/app_tables_%j.out
# UMAP-centred application tables (user 2026-12-23): 10_application_tables.py <dataset> <stage> for every stage given,
# in order; every cell of the dataset's fitted pairs; reads the rerun outputs only (no OT fit). Examples:
#   sbatch -J zf_cells  lineage_validation/app_full_20261220/tacc/app_tables.slurm zebrafish cells
#   sbatch -J zf_deg    lineage_validation/app_full_20261220/tacc/app_tables.slurm zebrafish deg gsea
#   sbatch -J zf_links  lineage_validation/app_full_20261220/tacc/app_tables.slurm zebrafish links
#   sbatch -J ltl_all   lineage_validation/app_full_20261220/tacc/app_tables.slurm ltl331 cells deg gsea links
#   sbatch -J fper_all  lineage_validation/app_full_20261220/tacc/app_tables.slurm franca_per cells deg gsea links
#   sbatch -J kang_all  lineage_validation/app_full_20261220/tacc/app_tables.slurm kang cells deg gsea links
#   sbatch -J larry_all lineage_validation/app_full_20261220/tacc/app_tables.slurm larry_in cells clones deg gsea links
#   sbatch -J sci_all   lineage_validation/app_full_20261220/tacc/app_tables.slurm sciplex2 cells deg gsea links
#   sbatch -J sch_all   lineage_validation/app_full_20261220/tacc/app_tables.slurm schiebinger cells deg gsea links
#   sbatch -J cel_cd   lineage_validation/app_full_20261220/tacc/app_tables.slurm celegans cells deg links
#   GMT_OVERRIDE=$R/reference/worm/celegans_gsea_sets.gmt sbatch --export=ALL,GMT_OVERRIDE -J cel_gsea \
#       lineage_validation/app_full_20261220/tacc/app_tables.slurm celegans gsea
#   sbatch -J fpc9_all  lineage_validation/app_full_20261220/tacc/app_tables.slurm franca_pc9 cells deg gsea links
# No set -e / -u / pipefail (TACC rules).

O=/scratch/10119/ghzheng/OT_project
R=$O/app_full_20261220
repo=${CONFIDENCEOT_REPO:-$O/code/ConfidenceOT}
py=/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python
ds=$1; shift
# dataset key -> rerun folder name (the two differ only where the key is shorter)
cfg_ot() { case "$1" in larry_in) echo larry_invitro;; franca_per|franca_res) echo franca_pdx;; *) echo "$1";; esac; }
# LABELS / OUT_SUFFIX: run the same stages over a different grouping, into a directory of its own, so
# the tables already fitted are never overwritten. LTL331 eight-state GSEA (user 2026-12-29):
#   LABELS=state OUT_SUFFIX=_state sbatch --export=ALL,LABELS,OUT_SUFFIX -J ltl_state \
#       lineage_validation/app_full_20261220/tacc/app_tables.slurm ltl331 deg gsea
out=$R/analysis/$ds$OUT_SUFFIX
mkdir -p "$out" "$R/logs" || exit 1
cd "$repo" || exit 1
export PYTHONPATH=$repo/src
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16 NUMBA_NUM_THREADS=16
extra=""
[ "$ds" = "zebrafish" ] && extra="--orth $R/reference/zfin_human_orthos.txt"
[ "$ds" = "ltl331" ] && extra="--programs $R/reference/Sar2026_TableS2_markers.tsv"
case "$ds" in franca_per|franca_res|franca_pc9) extra="--programs $R/reference/franca2024_programs.tsv";; esac
gmt=$R/reference/h.all.v2025.1.Hs.symbols.gmt
# mouse data: MSigDB mouse hallmark (MH); Schiebinger also scores the WOT tutorial gene_sets.gmx signatures
case "$ds" in larry_in|schiebinger|pancreas) gmt=$R/reference/mh.all.2025.1.Mm.symbols.gmt;; esac
# C. elegans: worm-native sets built by 29_worm_gene_sets.py (CELL_AUDIT 7.16). The default is the small
# WormCat Category 1 collection, because stage_cells adds one score column per set; the gsea stage is given
# the large GO BP + WormCat collection through GMT_OVERRIDE at submission time.
case "$ds" in celegans) gmt=$R/reference/worm/celegans_score_sets.gmt;; esac
[ -n "$GMT_OVERRIDE" ] && gmt="$GMT_OVERRIDE"
[ -n "$LABELS" ] && extra="$extra --labels $LABELS"
[ "$ds" = "schiebinger" ] && extra="--programs $O/app_search_20261117/data/schiebinger_wot_tutorial/data/gene_sets.gmx"
[ -f "$gmt" ] || { echo "missing $gmt"; exit 1; }
echo "out=$out labels=${LABELS:-dataset default}"
echo "job ${SLURM_JOB_ID:-local} $ds on $(hostname); commit $(git rev-parse --short HEAD); $(date -Iseconds)"
fail=0
for st in "$@"; do
    echo "=== $st start $(date -Iseconds)"
    /usr/bin/time -v "$py" -W ignore lineage_validation/app_full_20261220/10_application_tables.py "$ds" "$st" \
        --manifest "$R/inputs/$(cfg_ot $ds)/manifest.csv" --ot "$R/ot/$(cfg_ot $ds)" --gmt "$gmt" $extra \
        --out "$out" --threads 16 > "$out/${st}_${SLURM_JOB_ID:-local}.log" 2>&1
    rc=$?; echo "=== $st exit $rc"; [ $rc -eq 0 ] || fail=1
    grep -E "Elapsed|Maximum resident|Error|Traceback|Assertion" "$out/${st}_${SLURM_JOB_ID:-local}.log" | cut -c1-250
    tail -n 3 "$out/${st}_${SLURM_JOB_ID:-local}.log" | cut -c1-300
done
echo "all done $(date -Iseconds)"
exit $fail

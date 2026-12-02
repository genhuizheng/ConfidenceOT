#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 03:00:00
#SBATCH -A MCB26031
#SBATCH -J cnvx_env
# Environments of the three additional CNV-tool candidates (user 2026-12-01: three more expression-only tools beyond
# infercnvpy / inferCNV / CopyKAT / SCEVAN / CONICSmat). One environment per tool under /work, so nothing touches
# cnvtools_r (the five tools' outputs are kept as they are) and XClone (numpy < 2) cannot clash with CNVkit
# (numpy >= 2.3.5):
#   cnvx_infercna  R 4.3 + jlaffy/infercna (+ its Remotes jlaffy/scalop), commits recorded
#   cnvx_xclone    Python 3.11 + pip xclone (PyPI 0.4.0)
#   cnvx_cnvkit    Python 3.11 + pip cnvkit (PyPI 0.9.14)
# Writes $ROOT/cnvx_BUILD_REPORT.txt (versions and an import check per tool). One straightforward attempt each; a tool
# that does not install is reported, not debugged (user 2026-12-01). No set -e / -u / pipefail (TACC rules).
#   mkdir -p /work/10119/ghzheng/vista/envs/logs
#   sbatch -o /work/10119/ghzheng/vista/envs/logs/cnvx_env_%j.out lineage_validation/rna_cnv_clade_20261123/cnv_tools_extra/build_envs.slurm

ROOT=/work/10119/ghzheng/vista/envs
CONDA=${CONDA_EXE_PATH:-/work/10119/ghzheng/vista/miniconda3/bin/conda}
REPORT=$ROOT/cnvx_BUILD_REPORT.txt
echo "build $(date -Iseconds) on $(hostname) $(uname -m)" | tee "$REPORT"

# infercna
E=$ROOT/cnvx_infercna
if [[ ! -x "$E/bin/R" ]]; then
    "$CONDA" create -y -p "$E" -c conda-forge --override-channels "r-base=4.3" r-remotes r-dplyr r-stringr r-catools \
        r-tibble r-matrix r-testthat r-magrittr r-nor1mix r-ggpubr r-reshape2 r-mixtools r-ggplot2 r-hrbrthemes r-scales \
        r-jsonlite r-data.table git compilers make || echo "infercna: conda create failed" >> "$REPORT"
fi
mkdir -p "$E.src"
for repo in jlaffy/scalop jlaffy/infercna; do
    d=$E.src/${repo#*/}
    [[ -d "$d/.git" ]] || git clone -q "https://github.com/$repo.git" "$d" || echo "$repo: clone failed" >> "$REPORT"
    echo "$repo $(git -C "$d" rev-parse --short HEAD 2> /dev/null)" >> "$REPORT"
    "$E/bin/Rscript" -e "remotes::install_deps('$d', dependencies = c('Depends','Imports','LinkingTo'), upgrade = 'never', repos = 'https://cloud.r-project.org')" >> "$E.src/install.log" 2>&1
    "$E/bin/R" CMD INSTALL --no-build-vignettes "$d" >> "$E.src/install.log" 2>&1 || echo "$repo: R CMD INSTALL failed (see $E.src/install.log)" >> "$REPORT"
done
"$E/bin/Rscript" -e "ok <- requireNamespace('infercna', quietly = TRUE); cat('infercna', ok, if (ok) as.character(packageVersion('infercna')) else '', '\n')" >> "$REPORT" 2>&1

# XClone and CNVkit
for t in xclone cnvkit; do
    E=$ROOT/cnvx_$t
    [[ -x "$E/bin/python" ]] || "$CONDA" create -y -p "$E" -c conda-forge --override-channels python=3.11 pip \
        || echo "$t: conda create failed" >> "$REPORT"
    pkg=$t; [[ $t == xclone ]] && pkg="xclone==0.4.0"; [[ $t == cnvkit ]] && pkg="cnvkit==0.9.14"
    "$E/bin/pip" install -q "$pkg" > "$E.pip.log" 2>&1 || echo "$t: pip install failed (see $E.pip.log)" >> "$REPORT"
    OMP_NUM_THREADS=1 "$E/bin/python" -c "import importlib.metadata as m, $t; print('$t', True, m.version('$t'), 'numpy', m.version('numpy'))" >> "$REPORT" 2>&1 \
        || echo "$t: import failed" >> "$REPORT"
done
cat "$REPORT"
echo "done $(date -Iseconds)"

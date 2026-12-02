#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 01:30:00
#SBATCH -A MCB26031
#SBATCH -J cnvx_env4
# infercna, second (last) install attempt (user 2026-12-01: one straightforward correction): the first attempt
# (build_envs.slurm) compiled the CRAN dependencies with the environment's compilers off PATH (make: Error 127).
# Same environment and commits, PATH set. No set -e / -u / pipefail (TACC rules).
ROOT=/work/10119/ghzheng/vista/envs
E=$ROOT/cnvx_infercna
REPORT=$ROOT/cnvx_BUILD_REPORT4.txt
export PATH=$E/bin:$PATH
echo "build4 $(date -Iseconds) on $(hostname) $(uname -m); cc $(command -v cc)" | tee "$REPORT"
for repo in jlaffy/scalop jlaffy/infercna; do
    d=$E.src/${repo#*/}
    echo "$repo $(git -C "$d" rev-parse --short HEAD 2> /dev/null)" >> "$REPORT"
    "$E/bin/Rscript" -e "remotes::install_deps('$d', dependencies = c('Depends','Imports','LinkingTo'), upgrade = 'never', repos = 'https://cloud.r-project.org', Ncpus = 16)" >> "$E.src/install4.log" 2>&1
    "$E/bin/R" CMD INSTALL --no-build-vignettes "$d" >> "$E.src/install4.log" 2>&1 || echo "$repo: R CMD INSTALL failed (see $E.src/install4.log)" >> "$REPORT"
done
"$E/bin/Rscript" -e "ok <- requireNamespace('infercna', quietly = TRUE); cat('infercna', ok, if (ok) as.character(packageVersion('infercna')) else '', '\n')" >> "$REPORT" 2>&1
grep -n "ERROR" "$E.src/install4.log" | head -20 >> "$REPORT"
cat "$REPORT"

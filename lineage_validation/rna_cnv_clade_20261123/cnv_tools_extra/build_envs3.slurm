#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 01:00:00
#SBATCH -A MCB26031
#SBATCH -J cnvx_env3
# Third build step (user 2026-12-01: run the Python re-implementations too, there are so few tools): one environment
# cnvx_pyports (Python 3.11) with
#   pycopykat 0.2.0   PyPI, omicverse/py-CopyKAT (R copykat 1.2.5 port)
#   pyinfercnv 0.2.1  PyPI, omicverse/py-inferCNV (R inferCNV 1.26.0 port)
#   pyscevan          omicverse/py-SCEVAN at ddfcf9f (not on PyPI; known-normal, single-clone path only)
# One straightforward attempt each. No set -e / -u / pipefail (TACC rules).

ROOT=/work/10119/ghzheng/vista/envs
CONDA=${CONDA_EXE_PATH:-/work/10119/ghzheng/vista/miniconda3/bin/conda}
REPORT=$ROOT/cnvx_BUILD_REPORT3.txt
E=$ROOT/cnvx_pyports
echo "build3 $(date -Iseconds) on $(hostname) $(uname -m)" | tee "$REPORT"
[[ -x "$E/bin/python" ]] || "$CONDA" create -y -p "$E" -c conda-forge --override-channels python=3.11 pip git \
    || echo "pyports: conda create failed" >> "$REPORT"
"$E/bin/pip" install -q "pycopykat==0.2.0" > "$E.pycopykat.log" 2>&1 || echo "pycopykat: pip failed" >> "$REPORT"
"$E/bin/pip" install -q "pyinfercnv==0.2.1" > "$E.pyinfercnv.log" 2>&1 || echo "pyinfercnv: pip failed" >> "$REPORT"
"$E/bin/pip" install -q "git+https://github.com/omicverse/py-SCEVAN.git@ddfcf9f" > "$E.pyscevan.log" 2>&1 || echo "pyscevan: pip failed" >> "$REPORT"
for p in pycopykat pyinfercnv pyscevan; do
    OMP_NUM_THREADS=1 "$E/bin/python" -c "import importlib.metadata as m, $p; print('$p', True, m.version('$p'), 'numpy', m.version('numpy'))" >> "$REPORT" 2>&1 \
        || echo "$p: import failed" >> "$REPORT"
done
cat "$REPORT"
echo "done $(date -Iseconds)"

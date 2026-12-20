# Run from WSL: progress of a cs_run.py output folder (DONE / ERROR / FAILED counts) and the queue.
# Usage: bash tacc_progress.sh OUT_NAME   (out_pilot or out_full)
SSH="ssh -S /home/ncsub/.cm-vista -o BatchMode=yes ghzheng@vista.tacc.utexas.edu"
CS=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/config_selection_20261219
$SSH "squeue -u ghzheng -h; for m in DONE ERROR FAILED; do echo \$m \$(find $CS/$1/rows -name \$m | wc -l); done; f=\$(find $CS/$1/rows -name ERROR | head -1); [ -n \"\$f\" ] && tail -3 \$f"

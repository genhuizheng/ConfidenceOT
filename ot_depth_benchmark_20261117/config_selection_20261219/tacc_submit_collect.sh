# Run from WSL: collect + selection after the full array (job id as argument), afterany.
SSH="ssh -S /home/ncsub/.cm-vista -o BatchMode=yes ghzheng@vista.tacc.utexas.edu"
CS=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/config_selection_20261219
$SSH "cd $CS/code && echo run $1 > $CS/out_full/SUBMITTED.txt && sbatch --dependency=afterany:$1 cs_collect.slurm $CS/out_full 2> /dev/null | grep Submitted >> $CS/out_full/SUBMITTED.txt; cat $CS/out_full/SUBMITTED.txt; squeue -u ghzheng -h | head -30"

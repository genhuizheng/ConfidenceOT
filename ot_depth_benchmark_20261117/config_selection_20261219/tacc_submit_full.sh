# Run from WSL after the pilot passes: full worklist (296 configurations x 144 units = 42,624 fits), 20-node array,
# then collect + selection (afterany).
SSH="ssh -S /home/ncsub/.cm-vista -o BatchMode=yes ghzheng@vista.tacc.utexas.edu"
CS=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/config_selection_20261219
LOC=/mnt/d/Xia_lab/CellOT/ot_depth_benchmark_20261117/config_selection_20261219
scp -q -o ControlPath=/home/ncsub/.cm-vista $LOC/cs_collect.slurm ghzheng@vista.tacc.utexas.edu:$CS/code/cs_collect.slurm
$SSH "cd $CS/code && sed -i 's/\r$//' cs_collect.slurm && module load python3 2> /dev/null; export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:\$PATH PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; export PYTHONPATH=\$PROD_CODE/src:\$PROD_CODE/cancer_metastasis:\$PROD_CODE/realdata_benchmark:\$PROD_CODE; python cs_run.py worklist --out $CS/out_full && J=\$(sbatch --parsable -t 10:00:00 --array=0-19 cs_run.slurm $CS/out_full 20) && echo run \$J && sbatch --parsable --dependency=afterany:\$J cs_collect.slurm $CS/out_full && echo \$J > $CS/out_full/SUBMITTED.txt"

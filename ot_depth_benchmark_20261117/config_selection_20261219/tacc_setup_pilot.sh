# Run from WSL: uploads the Step 1 code to TACC, builds the pilot worklist (296 configurations x 2 units) and submits it.
# The code is the gate-diagnosis code of job 1249708 (ROOT/code) plus the four config_selection files.
SSH="ssh -S /home/ncsub/.cm-vista -o BatchMode=yes ghzheng@vista.tacc.utexas.edu"
CS=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/config_selection_20261219
GD=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/gate_diagnosis_20261218
LOC=/mnt/d/Xia_lab/CellOT/ot_depth_benchmark_20261117/config_selection_20261219
$SSH "mkdir -p $CS/code && cp -n $GD/code/*.py $CS/code/ && ls $CS/code | wc -l"
for f in cs_run.py cs_collect.py select_config.py compare_pilot.py cs_run.slurm; do
  scp -q -o ControlPath=/home/ncsub/.cm-vista $LOC/$f ghzheng@vista.tacc.utexas.edu:$CS/code/$f
done
$SSH "cd $CS/code && sed -i 's/\r$//' cs_run.py cs_collect.py select_config.py compare_pilot.py cs_run.slurm && module load python3 2> /dev/null; export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:\$PATH PROD_CODE=/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/code OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; export PYTHONPATH=\$PROD_CODE/src:\$PROD_CODE/cancer_metastasis:\$PROD_CODE/realdata_benchmark:\$PROD_CODE; python cs_run.py worklist --out $CS/out_pilot --pilot && sbatch cs_run.slurm $CS/out_pilot 1"

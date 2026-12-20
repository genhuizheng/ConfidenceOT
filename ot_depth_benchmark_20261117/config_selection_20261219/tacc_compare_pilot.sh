# Run from WSL after pilot job 1251789: pilot status and C1 / base against job 1249708 (login node, light).
SSH="ssh -S /home/ncsub/.cm-vista -o BatchMode=yes ghzheng@vista.tacc.utexas.edu"
CS=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/config_selection_20261219
GD=/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/gate_diagnosis_20261218
$SSH "squeue -u ghzheng -h; tail -3 $CS/code/slurm-1251789.out 2> /dev/null; export PATH=/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin:\$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; cd $CS/code && python compare_pilot.py --pilot $CS/out_pilot --ref $GD/out_wfull_min_v1/rows --out $CS/out_pilot/check"
mkdir -p /mnt/d/Xia_lab/CellOT/results/ot_depth_benchmark_20261117/config_selection_20261219/pilot_tacc
scp -q -o ControlPath=/home/ncsub/.cm-vista "ghzheng@vista.tacc.utexas.edu:$CS/out_pilot/check/*" /mnt/d/Xia_lab/CellOT/results/ot_depth_benchmark_20261117/config_selection_20261219/pilot_tacc/

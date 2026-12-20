# Run from WSL: wait until a TACC job id has left the queue (checks every 5 minutes), then print its last log lines.
# Usage: bash tacc_wait_job.sh JOBID LOGPATH
SSH="ssh -S /home/ncsub/.cm-vista -o BatchMode=yes ghzheng@vista.tacc.utexas.edu"
while [ -n "$($SSH "squeue -h -j $1 2> /dev/null")" ]; do sleep 300; done
echo "job $1 left the queue at $(date -Iseconds)"
$SSH "tail -5 $2"

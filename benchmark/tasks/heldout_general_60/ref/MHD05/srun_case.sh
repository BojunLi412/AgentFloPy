#!/bin/bash
# usage: srun_case.sh <dir> <script> <case> [cpus] [hours]
# Runs one case on a cpu-small compute node (embers QOS); model workspaces live in node-local /tmp
# and are deleted afterwards; only small JSON results are written back to <dir>.
d=$1; s=$2; c=$3; n=${4:-2}; t=${5:-3}
cd $d
/usr/bin/env -u SLURM_JOB_ID -u SLURM_JOBID srun -A SLURM_ACCOUNT -q embers -p cpu-small -c $n --mem=8G -t $t:00:00 --chdir $d \
  /bin/bash -c "export HD_WSROOT=/tmp/hd_runs_\$SLURM_JOB_ID PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1; /opt/agentflopy/envs/flopy/bin/python $s $c; rc=\$?; rm -rf \$HD_WSROOT; exit \$rc" > $d/log_$c.txt 2>&1

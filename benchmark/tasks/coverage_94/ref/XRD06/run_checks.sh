#!/bin/bash
# reference, trap runs and verification of XRD06 (use a compute node: about 20 minutes on 8 cores)
PY=/opt/agentflopy/envs/flopy/bin/python
export PYTHONNOUSERSITE=1
cd "$(dirname "$0")"
( time $PY model.py ) > model.log 2>&1
$PY traps/run_traps.py 8 > traps/run_traps.log 2>&1
$PY verify.py 8 > verify.log 2>&1

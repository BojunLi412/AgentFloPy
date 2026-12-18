#!/bin/bash
# trap runs of this task (8 cores)
export PYTHONNOUSERSITE=1
PY=/opt/agentflopy/envs/flopy/bin/python
cd "$(dirname "$0")"
$PY traps/run_traps.py 8 > traps/run_traps.log 2>&1

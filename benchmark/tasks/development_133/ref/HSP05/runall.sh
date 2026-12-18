#!/bin/bash
P=/opt/agentflopy/envs/flopy/bin/python
export PYTHONNOUSERSITE=1
cd "$(dirname "$0")"
$P model.py > model.log 2>&1 && $P verify.py > verify.log 2>&1 && $P traps/run_traps.py > traps/traps.log 2>&1
echo done $?

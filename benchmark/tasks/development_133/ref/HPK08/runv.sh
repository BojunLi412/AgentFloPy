#!/bin/bash
export PYTHONNOUSERSITE=1
P=/opt/agentflopy/envs/flopy/bin/python
cd "$(dirname "$0")"
$P verify.py > verify.log 2>&1
$P traps/run_traps.py > traps.log 2>&1

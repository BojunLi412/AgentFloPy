#!/bin/bash
# compute node: verification and trap runs of HSI02
PY=/opt/agentflopy/envs/flopy/bin/python
export PYTHONNOUSERSITE=1
$PY traps/run_traps.py > traps/run_traps.log 2>&1
$PY verify.py > verify.log 2>&1

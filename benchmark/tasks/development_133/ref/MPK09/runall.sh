#!/bin/bash
export PYTHONNOUSERSITE=1
PY=/opt/agentflopy/envs/flopy/bin/python
cd /opt/agentflopy/Agent-FloPy-bench/tasks/development_133/ref/MPK09
$PY model.py && ($PY verify.py > verify.log 2>&1 &  $PY traps/run_traps.py > traps/trap.log 2>&1; wait)

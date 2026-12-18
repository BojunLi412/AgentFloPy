#!/bin/bash
export PYTHONNOUSERSITE=1
P=/opt/agentflopy/envs/flopy/bin/python
cd /opt/agentflopy/Agent-FloPy-bench/tasks/development_133/ref/MPK01
$P model.py && ($P verify.py > verify.log 2>&1 & $P traps/run_traps.py > traps/traps.log 2>&1; wait)

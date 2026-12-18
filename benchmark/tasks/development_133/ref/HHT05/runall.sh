#!/bin/bash
P=/opt/agentflopy/envs/flopy/bin/python
export PYTHONNOUSERSITE=1
cd "$(dirname "$0")"
$P model.py && $P verify.py && $P traps/run_traps.py

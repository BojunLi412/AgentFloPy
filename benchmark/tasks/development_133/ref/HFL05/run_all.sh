#!/bin/bash
# run reference calibration, verification and trap calibrations (compute node)
export PYTHONNOUSERSITE=1
P=/opt/agentflopy/envs/flopy/bin/python
cd "$(dirname "$0")"
$P model.py && $P verify.py && $P traps/run_traps.py

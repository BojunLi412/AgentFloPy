#!/usr/bin/env bash
# Install the MODFLOW 6 develop (nightly) build used ONLY for the CHF and OLF skills.
# The release build in .bin/mf6 (6.8.1) stays the default for everything else; it refuses
# CHF6/OLF6 models ("still under development").
#
# Verified with: mf6 6.9.0.dev0+67116fb (MODFLOW-ORG/modflow6-nightly-build, fetched 2026-10-01).
# Nightly builds change daily: record `mf6 --version` with any CHF/OLF result.
#
# Usage: scripts/get_mf6_develop.sh [DEST]   (default: /opt/agentflopy/envs/mf6-develop)
set -euo pipefail
DEST="${1:-/opt/agentflopy/envs/mf6-develop}"
PY="${PY:-/opt/agentflopy/envs/flopy/bin/python}"
mkdir -p "$DEST"
PYTHONNOUSERSITE=1 "$PY" -m flopy.utils.get_modflow --repo modflow6-nightly-build \
    --subset mf6,libmf6.so,zbud6 "$DEST"
"$DEST/mf6" --version | grep -m1 mf6

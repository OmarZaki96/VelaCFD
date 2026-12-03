#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Decomposed cases for the multi-GPU check (.github/workflows/gpu-multi.yml).
# Empty until decomposed runs are enabled (processor patches coupled into the
# equations); then: pitzDaily refined, decomposed in 2.
#   prepare.sh <out-dir>
set -eo pipefail
OUT=${1:?usage: prepare.sh <out-dir>}
mkdir -p "$OUT"
echo "no decomposed cases yet (decomposed runs are not enabled)"

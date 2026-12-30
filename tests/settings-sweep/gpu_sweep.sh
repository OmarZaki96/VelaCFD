#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Settings sweep for GPU builds: one setting at a time (schemes, limiters,
# linear solvers and smoothers, turbulence models, wall functions, boundary
# conditions, particles, moving meshes, mistakes users make) on small
# OpenFOAM v2412 cases, 3 steps each, compared with stored results so that a
# GPU pod needs no OpenFOAM. The stored results are the CPU build's with the
# GPU's smoother order (VELA_NATURAL_DIC=0, VELA_GAMG_DIC=0,
# VELA_GAMG_LOCAL_ORDER=0), and each was checked against OpenFOAM v2412 when
# the data was made (rows.tsv: cpu_vs_of, of_noise), so a difference here is
# the GPU's and not the smoother order's. Rows come from the CPU settings
# sweep (tutorial-coverage/settings-sweep, gpu_prep.py).
#
# GPU_SWEEP_SHARD=i/n runs every n-th row from row i (default all).
#
# Usage: tests/settings-sweep/gpu_sweep.sh <build-dir> [work-dir]

set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: gpu_sweep.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
rm -rf "$WORK/data" "$WORK/runs"
mkdir -p "$WORK/data" "$WORK/runs"
# Python unpacks it: GPU pod images may have no xz.
python3 -c 'import sys, tarfile; tarfile.open(sys.argv[1]).extractall(sys.argv[2])' "$HERE/data/gpuSweep.tar.xz" "$WORK/data"
python3 "$HERE/gpu_sweep.py" "$BUILD/vela" "$WORK/data/gpuSweep" "$WORK/runs" "${GPU_SWEEP_SHARD:-1/1}"

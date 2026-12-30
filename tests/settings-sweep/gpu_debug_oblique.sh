#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Debug run (GPU bisection of the rhoCentralFoam inletOutlet outlet row):
# the debug rows of gpu_sweep.sh under several launch modes, printing what
# the inletOutlet condition sees (VELA_DEBUG_MIXED=1).
# Usage: tests/settings-sweep/gpu_debug_oblique.sh <build-dir> [work-dir]
set -o pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$1; WORK=${2:-$(mktemp -d)}
export GPU_SWEEP_DATA=gpuSweepDebug GPU_SWEEP_DETAIL=1 VELA_DEBUG_MIXED=1
export GPU_SWEEP_LOG_GREP='VELA_DEBUG_MIXED|=====|ERROR|Invalid|Uninitialized|race|Program hit'
export GPU_SWEEP_ONLY='obliqueShock'
run() { echo "######## $1"; shift; env "$@" bash "$HERE/gpu_sweep.sh" "$BUILD" "$WORK/$RANDOM" 2>&1 | tail -n 200; }
run default
run blocking CUDA_LAUNCH_BLOCKING=1
CS=$(command -v compute-sanitizer || ls /usr/local/cuda*/bin/compute-sanitizer 2>/dev/null | head -1)
if [ -n "$CS" ]; then
  export GPU_SWEEP_ROW_TIMEOUT=200 GPU_SWEEP_DETAIL=0 GPU_SWEEP_ONLY='obliqueShock__U_outlet_inletOutlet'
  run memcheck GPU_SWEEP_LAUNCHER="$CS --tool memcheck --print-limit 20"
  run initcheck GPU_SWEEP_LAUNCHER="$CS --tool initcheck --print-limit 20"
  run synccheck GPU_SWEEP_LAUNCHER="$CS --tool synccheck --print-limit 20"
else
  echo "no compute-sanitizer"
fi
# Exit 1 so that the GPU workflow prints the whole log.
exit 1

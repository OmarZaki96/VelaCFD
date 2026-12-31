#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Wrong settings and unphysical starts at which OpenFOAM stops: VelaCFD must
# stop too, with an error that names the cause, not finish with wrong
# results. mistakes.py changes a small hydrogen flame (24 x 10 cells, four
# steps, ISAT; a v2412 and an OpenFOAM 13 case) in 18 ways: NaN, zero or
# missing values in the initial fields, temperature ranges, reactions, fall-off and
# table settings. What each release does with them was recorded by running
# v2412, v2606, OpenFOAM 13 and OpenFOAM 14 (with their floating point trap,
# which is on by default) on the same changes; an unbalanced reaction stops
# OpenFOAM 13 and 14 only, and must still run in the v2412 case.
#
# It also compares an OpenFOAM 13 start with zero epsilon in one cell with
# OpenFOAM 13's stored fields (data/mistakes.tar.xz, of13-epsilon-ref) at 1e-9.
#
# Must-fail controls: the unchanged cases must run.
#
# Usage: tests/combustion/mistakes_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: mistakes_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)/mistakes
rm -rf "${WORK:?}"
mkdir -p "$WORK/data"
tar -xJf "$HERE/data/mistakes.tar.xz" -C "$WORK/data"
unset FOAM_SIGFPE
python3 -B "$HERE/mistakes.py" "$BUILD/vela" "$WORK/data" "$WORK"

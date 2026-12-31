#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Fires that already burn: VelaCFD starts from fields OpenFOAM reached after
# seconds of simulated time and must take the same next steps. The other fire
# gates start from the tutorials' initial fields, where little burns yet.
# Stored values of OpenFOAM v1912, v2412, v2606 and 13, cells and patches
# (data/burning_states.tar.xz):
#
#   wallFire    flameSpreadWaterSuppressionPanel at 4 s, a burning wall under
#               a water film: the pyrolysis region's fuel gas entering the
#               flame (v2412 and v2606; v1912 releases none), the water's
#               evaporation into the gas at the wall, the coupled wall
#               temperature after a restart, and v2606's first step without
#               the wall gradient of the solid's enthalpy.
#   poolFire    a small pool fire at 1 s: the heat release on the patches,
#               and for OpenFOAM 13 the emitted flux qem and the absorption a.
#               It also runs with local time steps (values in
#               data/pool_fire_local_time_steps.txt), which the flow, the
#               species' consumption and minDeltaT limit in turn.
#   coalDust13  simplifiedSiwek at 0.2 s: burning coal dust, and the clouds'
#               mass totals after a restart.
#
# The v2412 wall fire also runs on 2 processors, one of them without a face of
# the burning wall, with both velocity conditions of the wall
# (filmPyrolysisVelocityCoupled against the serial run).
#
# Must-fail control: v2412's wall fire against v1912's values.
#
# Usage: tests/combustion/burning_states_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: burning_states_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)/burning_states
rm -rf "${WORK:?}"
mkdir -p "$WORK/data"
tar -xJf "$HERE/data/burning_states.tar.xz" -C "$WORK/data"
python3 -B "$HERE/burning_states.py" "$BUILD/vela" "$WORK/data" "$WORK"

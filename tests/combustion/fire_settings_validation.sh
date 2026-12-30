#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Settings a user changes in a fire case, on smallPoolFire2D with 16 x 16
# cells and a few steps, against stored cell values of OpenFOAM v1912, v2412
# and 13 (data/fire_settings.tar.xz: for each version a base case, and for
# each variant the files it changes and a `reference` file).
#
# They cover heated floors: externalWallHeatFluxTemperature,
# externalTemperature and lumpedMassWallTemperature.
#
# Must-fail control: another heat transfer coefficient must change the fields.
#
# Usage: tests/combustion/fire_settings_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: fire_settings_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)/fire_settings
rm -rf "${WORK:?}"
mkdir -p "$WORK/data"
tar -xJf "$HERE/data/fire_settings.tar.xz" -C "$WORK/data"
python3 -B "$HERE/fire_settings.py" "$BUILD/vela" "$WORK/data" "$WORK"

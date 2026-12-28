#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela snappyHexMesh` on an OpenFOAM v2606 case: the "lap" case of
# snappy_hex_mesh2412_validation.sh (layer shrinker displacementLaplacian
# with quadratic inverseDistance) with a v2606 banner and a ball region key
# that matches no region, against v2606's log and mesh (see that script,
# SNAPPY_V2606).
#
# Usage: tests/utilities/snappy_hex_mesh2606_validation.sh <build-dir> [work-dir]
SNAPPY_V2606=1 exec bash "$(dirname "${BASH_SOURCE[0]}")/snappy_hex_mesh2412_validation.sh" "$@"

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela snappyHexMesh` on OpenFOAM v2212 and v2406 cases: the cases of
# snappy_hex_mesh2412_validation.sh that each release runs, with that
# release's banner, against its own log and files (stored gzipped in
# tests/utilities/data/snappyHexMeshEsi/<release>; see that script,
# SNAPPY_ESI). Each rule starts at the release that brought it: the layer
# outer-iteration heading (v2312), face splitting and its log (v2206, both
# halves on the face's patch before v2412), the feature-snap face-centre
# offsets (v2106), the symmetryPlane normal (v2412), the curvature hit order
# (v2212), the blockLevel gap wave (v2106/v2206; markFakeGapRefinement from
# v2406), the inverseDistance boundary distances (v2306), warning lines.
# Must-fail controls: the main case (v2212) and "sym" (v2406) with a v2412
# banner must FAIL against those references.
#
# Usage: tests/utilities/snappy_hex_mesh_esi_validation.sh <build-dir> [work-dir]
set -eo pipefail
W=${2:-$(mktemp -d)}
mkdir -p "$W/2212" "$W/2406"
SNAPPY_ESI=2212 bash "$(dirname "${BASH_SOURCE[0]}")/snappy_hex_mesh2412_validation.sh" "$1" "$W/2212"
SNAPPY_ESI=2406 bash "$(dirname "${BASH_SOURCE[0]}")/snappy_hex_mesh2412_validation.sh" "$1" "$W/2406"
echo "snappyHexMeshEsi validation PASSED"

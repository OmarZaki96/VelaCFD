#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# extrudeMesh, extrudeToRegionMesh and PDRblockMesh on cases from the ESI
# releases between v1912 and v2412 (v2212 and v2406), against what those
# releases wrote (stored in tests/utilities/data/extrudeMeshEsi, meshTidyEsi
# and PDRblockMeshEsi):
#   extrudeMesh          extrude_mesh2412_validation.sh's surface steps
#                        (constructFrom surface: VTK reader, polyline
#                        model; v2412's rules from v2206)
#   extrudeToRegionMesh  mesh_tidy2412_validation.sh's extrude step (mapped
#                        walls with a uniform offset from v2012, v2412's
#                        file layout seen in v2212 and v2406)
#   PDRblockMesh         pdr_block_mesh2412_validation.sh's cases (outer
#                        regions and v2412's log from v2012)
# Each runs with its own must-fail control (a moved vertex).
#
# Usage: tests/utilities/mesher_esi_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "mesher_esi_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: mesher_esi_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)

fail=0
for v in 2212 2406; do
    EXTRUDE_ESI=$v bash "$HERE/extrude_mesh2412_validation.sh" "$BUILD" "$WORK/extrude$v" || fail=1
    MESH_TIDY_ESI=$v bash "$HERE/mesh_tidy2412_validation.sh" "$BUILD" "$WORK/region$v" || fail=1
    PDR_ESI=$v bash "$HERE/pdr_block_mesh2412_validation.sh" "$BUILD" "$WORK/pdr$v" || fail=1
done
if [ $fail = 0 ]; then echo "mesherEsi validation PASSED"; else echo "mesherEsi validation FAILED"; exit 1; fi

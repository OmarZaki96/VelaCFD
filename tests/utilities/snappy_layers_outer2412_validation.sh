#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela snappyHexMesh` adding layers in v2412's outer iterations
# (addLayersControls nOuterIter) against the log and mesh v2412's
# snappyHexMesh wrote, stored gzipped in
# tests/utilities/data/snappyLayersOuter2412 (CI has no v2412).
# Synthetic case: an 8 x 5 mm two-dimensional box (blockMesh 16 x 10 x 1,
# meshed by `vela blockMesh`) with two internal faceZones made by `vela
# topoSet` (A at x = 2.5 mm, B at x = 6 mm, each with its slave side);
# snappyHexMesh without castellation or snap adds four layers (first layer
# and total thickness: an expansion ratio) on the -y and +y walls and on
# both sides of A in nOuterIter 3 passes: two layers, two more, then a pass
# with nothing left to add. It covers the per-pass slice thickness, the
# layers carried from pass to pass (target and mesh layers in the tables),
# the faceZone points mapped between passes and merged at the end, and the
# zone flips of the side faces the -y/+y layers add on zone B (v2412 takes
# them from the mesh edge's direction).
#
# The log from "Create time" on (timings masked) and every polyMesh file
# (from the FoamFile line) must be identical.
# Must-fail control: nOuterIter 1 must FAIL against the same reference.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/snappy_layers_outer2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "snappy_layers_outer2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: snappy_layers_outer2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/snappyLayersOuter2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'

header() {  # object
    printf '%s\nFoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object %s;\n}\n' \
        "$BANNER" "$1"
}

make_case() {  # dir, nOuterIter
    local d=$1
    mkdir -p "$d/system" "$d/constant"
    { header controlDict
      printf '%s\n' 'application snappyHexMesh;' 'startFrom startTime;' 'startTime 0;' 'stopAt endTime;' \
          'endTime 1;' 'deltaT 1;' 'writeControl timeStep;' 'writeInterval 1;' 'writeFormat ascii;' \
          'writePrecision 10;' 'writeCompression off;' 'timeFormat general;' 'timePrecision 6;'
    } > "$d/system/controlDict"
    { header blockMeshDict
      printf '%s\n' 'convertToMeters 1e-3;' \
          'vertices ((0 0 0) (8 0 0) (8 5 0) (0 5 0) (0 0 0.5) (8 0 0.5) (8 5 0.5) (0 5 0.5));' \
          'blocks (hex (0 1 2 3 4 5 6 7) (16 10 1) simpleGrading (1 1 1));' \
          'boundary ( maxY { type wall; faces ((3 7 6 2)); } minY { type wall; faces ((1 5 4 0)); }' \
          '  minX { type patch; faces ((0 4 7 3)); } maxX { type patch; faces ((2 6 5 1)); }' \
          '  frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); } );'
    } > "$d/system/blockMeshDict"
    { header topoSetDict
      printf '%s\n' 'actions (' \
          ' { name leftA; type cellSet; action new; source boxToCell; box (-1 -1 -1) (2.5e-3 1 1); }' \
          ' { name A; type faceSet; action new; source boxToFace; box (2.499e-3 -1 -1) (2.501e-3 1 1); }' \
          ' { name A; type faceZoneSet; action new; source setsToFaceZone; faceSet A; cellSet leftA; }' \
          ' { name leftB; type cellSet; action new; source boxToCell; box (-1 -1 -1) (6e-3 1 1); }' \
          ' { name B; type faceSet; action new; source boxToFace; box (5.999e-3 -1 -1) (6.001e-3 1 1); }' \
          ' { name B; type faceZoneSet; action new; source setsToFaceZone; faceSet B; cellSet leftB; }' \
          ');'
    } > "$d/system/topoSetDict"
    { header fvSchemes
      printf '%s\n' 'ddtSchemes { default Euler; }' 'gradSchemes { default Gauss linear; }' \
          'divSchemes { default none; }' 'laplacianSchemes { default Gauss linear corrected; }' \
          'interpolationSchemes { default linear; }' 'snGradSchemes { default corrected; }'
    } > "$d/system/fvSchemes"
    header fvSolution > "$d/system/fvSolution"
    { header snappyHexMeshDict
      printf '%s\n' 'castellatedMesh false;' 'snap false;' 'addLayers true;' 'geometry {}' \
          'castellatedMeshControls { maxLocalCells 100000; maxGlobalCells 2000000; minRefinementCells 0;' \
          '    maxLoadUnbalance 0.1; nCellsBetweenLevels 1; features (); refinementSurfaces {}' \
          '    resolveFeatureAngle 30; refinementRegions {}; locationInMesh (4.1e-3 2.3e-3 0.2e-3);' \
          '    allowFreeStandingZoneFaces true; }' \
          'snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 30; nRelaxIter 5; }' \
          'addLayersControls { relativeSizes false; thickness 0.9e-3; firstLayerThickness 0.1e-3;' \
          '    minThickness 1e-7; layers { maxY { nSurfaceLayers 4; } minY { nSurfaceLayers 4; }' \
          '    A { nSurfaceLayers 4; } A_slave { nSurfaceLayers 4; } }' \
          '    nGrow 0; featureAngle 130; maxFaceThicknessRatio 0.5; nSmoothSurfaceNormals 1;' \
          '    nSmoothThickness 10; minMedialAxisAngle 90; maxThicknessToMedialRatio 0.3; nSmoothNormals 3;' \
          "    slipFeatureAngle 30; nRelaxIter 5; nBufferCellsNoExtrude 0; nLayerIter 50; nOuterIter $2; }" \
          'meshQualityControls { maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80;' \
          '    minVol 1e-13; minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001;' \
          '    minFaceWeight 0.05; minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; }' \
          'mergeTolerance 1e-6;'
    } > "$d/system/snappyHexMeshDict"
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
}

logpart() {  # log -> from "Create time", timings masked
    sed -n '/^Create time/,$p' "$1" |
        sed -E 's/ in = [0-9.e+-]+ s(\.?)$/ in = T s\1/; s/^(ExecutionTime|ClockTime|TotalTime) = .*/\1 = T/'
}
outputs() {  # case dir -> the mesh files
    (cd "$1" && find constant/polyMesh -type f ! -name blockMeshDict | sort)
}
body() { sed -n '/^FoamFile/,$p' "$1"; }
run() {  # command, case dir
    (cd "$2" && $1 -overwrite > log.snappyHexMesh 2>&1)
}

rm -rf "$WORK/outer" "$WORK/control"
make_case "$WORK/outer" 3
make_case "$WORK/control" 1

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v snappyHexMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "$REF" && mkdir -p "$REF"
    d="$WORK/outer"
    run snappyHexMesh "$d" || { echo "OpenFOAM failed"; tail -5 "$d/log.snappyHexMesh"; exit 1; }
    logpart "$d/log.snappyHexMesh" | gzip -9n > "$REF/log.gz"
    outputs "$d" > "$REF/files"
    while read -r f; do
        mkdir -p "$REF/$(dirname "$f")"
        body "$d/$f" | gzip -9n > "$REF/$f.gz"
    done < "$REF/files"
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir
    local r=0 f
    cmp -s <(gunzip -c "$REF/log.gz") <(logpart "$1/log.snappyHexMesh") ||
        { echo "  log differs:"; diff <(gunzip -c "$REF/log.gz") <(logpart "$1/log.snappyHexMesh") | head -6; r=1; }
    cmp -s "$REF/files" <(outputs "$1") || { echo "  written files differ"; r=1; }
    while read -r f; do
        cmp -s <(gunzip -c "$REF/$f.gz") <(body "$1/$f") || { echo "  $f differs"; r=1; }
    done < "$REF/files"
    return $r
}

fail=0
if run "$BUILD/vela snappyHexMesh" "$WORK/outer" && compare "$WORK/outer"; then
    echo "PASS outer"
else
    echo "FAIL outer"; tail -3 "$WORK/outer/log.snappyHexMesh"; fail=1
fi
if run "$BUILD/vela snappyHexMesh" "$WORK/control" && compare "$WORK/control" > /dev/null; then
    echo "FAIL control (nOuterIter 1) matched"; fail=1
else
    echo "control (nOuterIter 1) FAILED as expected"
fi
[ $fail = 0 ] && echo "snappyLayersOuter2412 validation PASSED" || { echo "snappyLayersOuter2412 validation FAILED"; exit 1; }

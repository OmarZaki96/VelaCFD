#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela postProcess -func tetDecomposition` (v2412's cellDecomposer function
# object, decomposeType faceCentre, every cell) on a case without time
# directories against the log and the files v2412's postProcess wrote,
# stored in tests/utilities/data/cellDecomposer2412 (CI has no v2412). The
# mesh (VelaCFD's blockMesh, one corner point moved so that the faces are
# not planar, a corner cut out by topoSet + subsetMesh) is decomposed into
# tets: the region mesh constant/tetMesh/polyMesh and the dummy
# system/tetMesh/fv* files. The log must match from "Create time" on and the
# files byte for byte below their banner.
# Must-fail control: the corner point moved further must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/cell_decomposer2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "cell_decomposer2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: cell_decomposer2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REFS="$HERE/data/cellDecomposer2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
OUTS="constant/tetMesh/polyMesh/boundary constant/tetMesh/polyMesh/faces constant/tetMesh/polyMesh/neighbour
constant/tetMesh/polyMesh/owner constant/tetMesh/polyMesh/points system/tetMesh/fvSchemes system/tetMesh/fvSolution"

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'

header() {  # class location object
    printf '%s\n' "$BANNER" 'FoamFile' '{' '    version     2.0;' '    format      ascii;' "    class       $1;" \
        "    location    \"$2\";" "    object      $3;" '}'
}

make_case() {  # dir, z of the moved corner point
    local d=$1
    rm -rf "$d"
    mkdir -p "$d/system" "$d/constant"
    { header dictionary system controlDict
      printf '%s\n' 'application checkMesh;' 'startFrom latestTime;' 'startTime 0;' 'stopAt endTime;' \
          'endTime 10;' 'deltaT 1;' 'writeControl timeStep;' 'writeInterval 1;' 'writeFormat ascii;' \
          'writePrecision 16;' 'writeCompression off;' 'timeFormat general;' 'timePrecision 6;'
    } > "$d/system/controlDict"
    { header dictionary system blockMeshDict
      printf '%s\n' 'scale 1;' 'vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0)' \
          "    (0 0 1) (1.1 0 1) (1 1 $2) (0 1 1) );" \
          'blocks ( hex (0 1 2 3 4 5 6 7) (4 3 3) simpleGrading (1 2 0.5) );' 'edges ();' \
          'boundary ( walls { type wall; faces ( (0 4 7 3) (1 2 6 5) (0 1 5 4) ); }' \
          '    top { type patch; faces ( (4 5 6 7) (3 7 6 2) ); }' \
          '    bottom { type patch; faces ( (0 3 2 1) ); }' '    exposedFaces { type patch; faces (); } );'
    } > "$d/system/blockMeshDict"
    { header dictionary system topoSetDict
      printf '%s\n' 'actions (' '    { name c0; type cellSet; action new; source boxToCell;' \
          '      box (-100 -100 -100) (0.5 0.5 0.5); }' '    { name c0; type cellSet; action invert; }' ');'
    } > "$d/system/topoSetDict"
    { header dictionary system tetDecomposition
      printf '%s\n' 'tetDecomposition' '{' '    type cellDecomposer;' '    libs (fieldFunctionObjects);' \
          '    fields ();' '    mapRegion tetMesh;' '    decomposeType faceCentre;' '    selectionMode all;' '}'
    } > "$d/system/tetDecomposition"
    { header dictionary system fvSchemes
      printf '%s\n' 'ddtSchemes { default Euler; }' 'gradSchemes { default Gauss linear; }' \
          'divSchemes { default none; }' 'laplacianSchemes { default Gauss linear corrected; }' \
          'interpolationSchemes { default linear; }' 'snGradSchemes { default corrected; }'
    } > "$d/system/fvSchemes"
    { header dictionary system fvSolution; echo; } > "$d/system/fvSolution"
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1 &&
        "$BUILD/vela" subsetMesh c0 -patch exposedFaces -overwrite > log.subsetMesh 2>&1)
}

run() {  # command dir z
    local d=$2 f
    make_case "$d" "$3"
    rm -rf "$d.out"
    (cd "$d" && $1 -func tetDecomposition > log.run 2>&1) || true
    mkdir -p "$d.out/constant/tetMesh/polyMesh" "$d.out/system/tetMesh"
    sed -n '/^Create time/,$p' "$d/log.run" > "$d.out/log"
    for f in $OUTS; do
        [ -f "$d/$f" ] && sed -n '/^FoamFile/,$p' "$d/$f" | gzip -9n > "$d.out/$f.gz"
    done
    return 0
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v postProcess > /dev/null || { echo "MAKE_REFERENCE=1 needs OpenFOAM v2412 sourced"; exit 1; }
    run postProcess "$WORK/of" 1.2
    rm -rf "$REFS"
    cp -r "$WORK/of.out" "$REFS"
    echo "reference written to $REFS"
    exit 0
fi

same() {  # reference dir, output dir
    local r=0 f
    cmp -s "$1/log" "$2/log" || { echo "  log differs:"; diff "$1/log" "$2/log" | head -8; r=1; }
    for f in $OUTS; do
        [ -f "$2/$f.gz" ] || { echo "  $f missing"; r=1; continue; }
        cmp -s <(gunzip -c "$1/$f.gz") <(gunzip -c "$2/$f.gz") || { echo "  $f differs"; r=1; }
    done
    return $r
}

fail=0
run "$BUILD/vela postProcess" "$WORK/vela" 1.2
if same "$REFS" "$WORK/vela.out"; then
    echo "cellDecomposer2412: ok"
else
    echo "cellDecomposer2412: FAIL"
    fail=1
fi

run "$BUILD/vela postProcess" "$WORK/control" 1.25
if same "$REFS" "$WORK/control.out" > /dev/null; then
    echo "cellDecomposer2412 control: matched although the corner point moved (FAIL)"
    fail=1
else
    echo "cellDecomposer2412 control: differs as it must"
fi
[ $fail = 0 ] && echo "cellDecomposer2412 validation PASSED" || echo "cellDecomposer2412 validation FAILED"
exit $fail

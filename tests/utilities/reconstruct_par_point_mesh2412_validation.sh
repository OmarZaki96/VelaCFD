#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela reconstructPar` on an OpenFOAM v2412 case whose point mesh has extra
# point patches (meshPoint patches in constant/polyMesh/pointMesh/boundary,
# as v2412's pointAttraction / edgeSlipDisplacement motion writes them),
# against the log and the reconstructed 0.25/ that v2412's reconstructPar
# wrote, stored in tests/utilities/data/reconstructPointMesh2412 (CI has no
# v2412). The case: a 4x4x4 block in two processors (simple decomposition),
# a pointDisplacement field with patch fields on the two meshPoint patches
# (generic ones, written as v2412's primitive entries), and
# DebugSwitches pointBoundaryMesh 1 (each point mesh reported as built).
# decomposePar decomposes the extra point patches (each processor's
# pointMesh/boundary and boundaryProcAddressing, the patch fields of the
# point fields); the processors' 0/ is then copied to 0.25/ (processor1's
# first value changed) and reconstructed with -time 0.25.
#
# The decomposePar and reconstructPar logs from "Create time" on (the case
# path and the decomposition time masked), each processor's point mesh files
# and 0.25/ fields, and the reconstructed 0.25/ (from the FoamFile line) must
# be identical.
# Also: a point mesh with only its poly patches (one of them overset)
# must decompose with no processor pointMesh/boundary, as v2412/v2606 do.
# Must-fail control: one meshPoint patch field's velocity changed on
# processor0 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/reconstruct_par_point_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "reconstruct_par_point_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reconstruct_par_point_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/reconstructPointMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'

header() {  # class, location, object
    printf '%s\nFoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n' "$BANNER" "$1"
    [ -n "$2" ] && printf '    location    "%s";\n' "$2"
    printf '    object      %s;\n}\n\n' "$3"
}

make_case() {  # dir
    local d=$1
    mkdir -p "$d/system" "$d/0"
    { header dictionary system controlDict
      printf '%s\n' 'application moveDynamicMesh;' 'startFrom startTime;' 'startTime 0;' 'stopAt endTime;' \
          'endTime 1;' 'deltaT 0.25;' 'writeControl timeStep;' 'writeInterval 1;' 'writeFormat ascii;' \
          'writePrecision 6;' 'timeFormat general;' 'timePrecision 6;' \
          'DebugSwitches' '{' '    pointBoundaryMesh 1;' '}'; } > "$d/system/controlDict"
    { header dictionary system blockMeshDict
      printf '%s\n' 'vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));' \
          'blocks (hex (0 1 2 3 4 5 6 7) (4 4 4) simpleGrading (1 1 1));' \
          'boundary (' 'walls { type wall; faces ((0 3 2 1) (4 5 6 7) (0 4 7 3) (2 6 5 1) (0 1 5 4) (3 7 6 2)); }' ');'; } \
        > "$d/system/blockMeshDict"
    { header dictionary system decomposeParDict
      printf '%s\n' 'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); }'; } > "$d/system/decomposeParDict"
    { header dictionary system fvSchemes
      printf '%s\n' 'ddtSchemes { default Euler; }' 'gradSchemes { default Gauss linear; }' \
          'divSchemes { default none; }' 'laplacianSchemes { default Gauss linear corrected; }' \
          'interpolationSchemes { default linear; }' 'snGradSchemes { default corrected; }'; } > "$d/system/fvSchemes"
    header dictionary system fvSolution > "$d/system/fvSolution"
    # Extra point patches (put in place after blockMesh): the block's x = 0 edge points (along z) and two corners.
    { header pointBoundaryMesh constant/polyMesh/pointMesh boundary
      printf '%s\n' '3' '(' '    walls' '    {' '        type            wall;' '        inGroups        1(wall);' '    }' \
          '    edgeLine' '    {' '        type            meshPoint;' '        meshPoints      List<label> 5(0 25 50 75 100);' \
          '        constraints     List<pointConstraint> 5{(2 (0 0 1))};' '    }' \
          '    corners' '    {' '        type            meshPoint;' '        meshPoints      List<label> 2(0 124);' \
          '        constraints     List<pointConstraint> 2{(3 (0 0 0))};' '    }' ')'; } \
        > "$d/pointMeshBoundary"
    { header pointVectorField 0 pointDisplacement
      printf '%s\n' 'dimensions [0 1 0 0 0 0 0];' 'internalField uniform (0 0 0);' 'boundaryField' '{' \
          '    walls' '    {' '        type            fixedValue;' '        value           uniform (0 0 0);' '    }' \
          '    edgeLine' '    {' '        type            edgeSlipDisplacement;' '        file            "box.eMesh";' \
          '        velocity        (0.1 0.1 0.1);' '    }' \
          '    corners' '    {' '        type            pointAttraction;' '        file            "box.eMesh";' \
          '        velocity        (0.1 0.2 0.3);' '    }' '}'; } > "$d/0/pointDisplacement"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    DECOMPOSE=(decomposePar)
    RECONSTRUCT=(reconstructPar)
else
    DECOMPOSE=("$BUILD/vela" decomposePar)
    RECONSTRUCT=("$BUILD/vela" reconstructPar)
fi

# Each processor's 0/ as 0.25/, processor1's first internal value changed.
later() {  # case dir, control (1: processor0's edgeLine velocity changed)
    local p
    for p in "$1"/processor[0-9]*; do
        cp -r "$p/0" "$p/0.25"
        python3 - "$p/0.25/pointDisplacement" "${p##*processor}" "$2" << 'EOF'
import re, sys
path, n, control = sys.argv[1], int(sys.argv[2]), sys.argv[3] == "1"
text = open(path).read()
if n == 1:
    m = re.search(r"internalField\s+nonuniform List<vector>\s*\n(\d+)\n\(\n(\([^\n]+\))\n", text)
    if m:
        text = text[:m.start(2)] + "(0.5 0.25 0.125)" + text[m.end(2):]
    else:
        text = re.sub(r"internalField\s+uniform \(0 0 0\);",
                      "internalField   uniform (0.5 0.25 0.125);", text, count=1)
if n == 0 and control:
    text = text.replace("( 0.1 0.1 0.1 )", "( 0.1 0.1 0.15 )", 1)
open(path, "w").write(text)
EOF
    done
}

run() {  # case dir, control
    if [ "${MAKE_REFERENCE:-}" = 1 ]; then
        (cd "$1" && blockMesh > log.blockMesh 2>&1) || return 1
    else
        (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || return 1
    fi
    mkdir -p "$1/constant/polyMesh/pointMesh"
    cp "$1/pointMeshBoundary" "$1/constant/polyMesh/pointMesh/boundary"
    (cd "$1" && "${DECOMPOSE[@]}" > log.decomposePar 2>&1) || return 1
    later "$1" "$2"
    (cd "$1" && "${RECONSTRUCT[@]}" -time 0.25 > log.reconstructPar 2>&1)
}

logpart() {  # case dir, utility
    sed -n '/^Create time/,$p' "$1/log.$2" |
        sed -e "s|$1|CASE|g" -e '/^ExecutionTime/d' -e 's/^Finished decomposition in .* s$/Finished decomposition in T s/' |
        sed -e '/^$/N;/^\n$/D'
}
body() { sed -n '/^FoamFile/,$p' "$1"; }

rm -rf "$WORK/case" "$WORK/control"
make_case "$WORK/case"
make_case "$WORK/control"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v reconstructPar > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/case" 0 || { echo "OpenFOAM failed"; tail -5 "$WORK/case"/log.*; exit 1; }
    rm -rf "$REF" && mkdir -p "$REF"
    for p in 0 1; do
        mkdir -p "$REF/processor$p"
        cp "$WORK/case/processor$p/constant/polyMesh/pointMesh/boundary" \
            "$WORK/case/processor$p/constant/polyMesh/pointMesh/boundaryProcAddressing" \
            "$WORK/case/processor$p/0.25/pointDisplacement" "$REF/processor$p/"
    done
    logpart "$WORK/case" decomposePar > "$REF/log.decomposePar"
    logpart "$WORK/case" reconstructPar > "$REF/log.reconstructPar"
    body "$WORK/case/0.25/pointDisplacement" > "$REF/pointDisplacement"
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir -> 0 when the log and 0.25/ match the reference
    local r=0
    local u p f
    for u in decomposePar reconstructPar; do
        cmp -s "$REF/log.$u" <(logpart "$1" $u) ||
            { echo "  $u log differs:"; diff "$REF/log.$u" <(logpart "$1" $u) | head -10; r=1; }
    done
    for p in 0 1; do
        for f in constant/polyMesh/pointMesh/boundary constant/polyMesh/pointMesh/boundaryProcAddressing \
            0.25/pointDisplacement; do
            cmp -s <(body "$REF/processor$p/${f##*/}") <(body "$1/processor$p/$f") ||
                { echo "  processor$p/$f differs:"; diff <(body "$REF/processor$p/${f##*/}") <(body "$1/processor$p/$f") | head -6; r=1; }
        done
    done
    cmp -s "$REF/pointDisplacement" <(body "$1/0.25/pointDisplacement") ||
        { echo "  0.25/pointDisplacement differs:";
          diff "$REF/pointDisplacement" <(body "$1/0.25/pointDisplacement") | head -10; r=1; }
    [ "$(ls "$1/0.25")" = pointDisplacement ] || { echo "  0.25/ holds $(ls "$1/0.25" | tr '\n' ' ')"; r=1; }
    return $r
}

fail=0
if run "$WORK/case" 0 && compare "$WORK/case"; then
    echo "PASS reconstructPar with v2412 meshPoint point patches"
else
    echo "FAIL reconstructPar with v2412 meshPoint point patches"; tail -3 "$WORK/case/log.reconstructPar"; fail=1
fi
if run "$WORK/control" 1 && compare "$WORK/control" > /dev/null; then
    echo "FAIL control (processor0's patch field changed) matched"; fail=1
else
    echo "control (processor0's patch field changed) FAILED as expected"
fi
# A point mesh with no meshPoint patches (an overset-style generic patch
# beside the walls): v2412/v2606 decomposePar write no processor
# pointMesh/boundary, and VelaCFD refused the generic patch.
rm -rf "$WORK/plain"
make_case "$WORK/plain"
sed -i 's|(0 1 5 4) (3 7 6 2)); }|(0 1 5 4)); } ov { type overset; faces ((3 7 6 2)); }|' "$WORK/plain/system/blockMeshDict"
{ header pointBoundaryMesh constant/polyMesh/pointMesh boundary
  printf '%s\n' '2' '(' '    walls' '    {' '        type            wall;' '        inGroups        1(wall);' '    }' \
      '    ov' '    {' '        type            genericPatch;' '    }' ')'; } > "$WORK/plain/pointMeshBoundary"
rm -f "$WORK/plain/0/pointDisplacement"
if (cd "$WORK/plain" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    mkdir -p constant/polyMesh/pointMesh && cp pointMeshBoundary constant/polyMesh/pointMesh/boundary &&
    "$BUILD/vela" decomposePar > log.decomposePar 2>&1) &&
    [ -d "$WORK/plain/processor1/constant/polyMesh" ] && ! [ -e "$WORK/plain/processor0/constant/polyMesh/pointMesh" ] &&
    ! [ -e "$WORK/plain/processor1/constant/polyMesh/pointMesh" ]; then
    echo "PASS decomposePar with a point mesh without meshPoint patches writes no processor point mesh"
else
    echo "FAIL decomposePar with a point mesh without meshPoint patches"; tail -3 "$WORK/plain/log.decomposePar"; fail=1
fi
[ $fail = 0 ] && echo "reconstructPointMesh2412 validation PASSED" || { echo "reconstructPointMesh2412 validation FAILED"; exit 1; }

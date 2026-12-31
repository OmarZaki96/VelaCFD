#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's surfaceMeshExtract -featureAngle (meshPoint point patches
# of the extracted surface's feature edges and points added to
# polyMesh/pointMesh/boundary, the DebugSwitches pointBoundaryMesh report)
# against the files and logs v2412 wrote for the same synthetic case
# (stored gzipped in tests/utilities/data/surfaceMeshExtract2412; CI has no
# v2412): two skewed, graded blocks side by side meshed by `vela
# blockMesh`, the patch "walls" around both (feature edges within it),
# "inlet", "outlet" and "mid" (a block face):
#   all      -featureAngle 45, every patch, DebugSwitches pointBoundaryMesh 1
#   walls    -featureAngle 100 -patches '(walls)', STL output
#   none     -featureAngle 180 without time directories (constant)
#   zone     -featureAngle 60, the patch inlet and a faceZone (from
#            `vela topoSet`) with -extractZonePoints
#   vtp      every patch but mid as a VTK PolyData surface (.vtp,
#            binary, the zones as "region" cell data), times from
#            -constant -time none (constant/ alone)
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: block B's first
# vertex moved by 0.01 must FAIL. MAKE_REFERENCE=1 with v2412 sourced
# rewrites the reference.
#
# Usage: tests/utilities/surface_mesh_extract2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "surface_mesh_extract2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: surface_mesh_extract2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/surfaceMeshExtract2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

EXTRACT=("$BUILD/vela" surfaceMeshExtract)
[ "${MAKE_REFERENCE:-}" = 1 ] && EXTRACT=(surfaceMeshExtract)

STEPS="all walls none zone vtp"

argsOf() {  # step -> surfaceMeshExtract options
    case $1 in
        all) echo "-featureAngle 45 constant/triSurface/all.obj" ;;
        walls) echo "-featureAngle 100 -patches (walls) constant/triSurface/walls.stl" ;;
        none) echo "-featureAngle 180 constant/triSurface/none.obj" ;;
        zone) echo "-featureAngle 60 -patches (inlet) -faceZones (fz) -extractZonePoints constant/triSurface/zone.obj" ;;
        vtp) echo "-excludePatches (mid) -constant -time none constant/triSurface/walls.vtp" ;;
    esac
}

prepare() {  # generated cases dir, copy, step, x of block B's first vertex
    local c=$2
    rm -rf "$c" && mkdir -p "$c/system" "$c/0" "$c/constant/triSurface"
    cp "$1/cyclic/system/controlDict" "$1/cyclic/system/fvSolution" "$1/cyclic/system/fvSchemes" "$c/system/"
    # (v2412 reads system/fvSchemes in full.)
    cat >> "$c/system/fvSchemes" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    [ "$3" = all ] && sed -i 's/GAMGAgglomeration   1;/pointBoundaryMesh   1;/' "$c/system/controlDict"
    cat > "$c/system/blockMeshDict" << EOF
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1.1 0) (0 1 0) (0 0 0.4) (1 0 0.4) (1 1.1 0.5) (0 1 0.4)
 ($4 0 0) (2 -0.2 0) (2 1.3 0.1) (1 1.1 0) (1 0 0.4) (2 -0.2 0.4) (2 1.3 0.6) (1 1.1 0.5));
blocks (hex (0 1 2 3 4 5 6 7) (3 4 2) simpleGrading (1.5 1 1)
        hex (8 9 10 11 12 13 14 15) (4 4 2) simpleGrading (1 0.7 1));
boundary (
 walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7) (8 9 13 12) (11 15 14 10) (8 11 10 9) (12 13 14 15)); }
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((9 10 14 13)); }
 mid { type patch; faces ((1 2 6 5) (8 12 15 11)); }
);
EOF
    cat > "$c/system/topoSetDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name fs; type faceSet; action new; source boxToFace; box (0.15 -1 -1) (0.3 2 2); }
    { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet fs; }
);
EOF
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    [ "$3" = zone ] && (cd "$c" && "$BUILD/vela" topoSet > log.topoSet 2>&1 && rm -rf constant/polyMesh/sets)
    rm -f "$c"/log.*
    [ "$3" = none ] && rm -rf "$c/0"
    return 0
}

logBody() {  # log -> the log from "Create time" on, the case path masked
    sed -n '/^Create time/,$p' "$1" | sed "s|$2|CASE|g"
}

run() {  # generated cases dir, out dir, x of block B's first vertex
    local g=$1 o=$2 s c
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c" "$s" "$3"
        # shellcheck disable=SC2046
        (cd "$c" && "${EXTRACT[@]}" $(argsOf "$s") > log.surfaceMeshExtract 2>&1) || return 1
        # (the OBJ header holds the time it was written)
        sed -i '1s/^\(# Wavefront OBJ file written\) .*/\1 DATE/' "$c"/constant/triSurface/*.obj 2>/dev/null || true
        sed -i '2s/^<!-- surface written .* -->$/<!-- surface written DATE -->/' "$c"/constant/triSurface/*.vtp 2>/dev/null || true
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.surfaceMeshExtract" "$c" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v surfaceMeshExtract > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out" 1
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for s in $STEPS; do
        gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"
        gzip -9n -c "$WORK/out/$s.log" > "$REF/$s.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s x
    for s in $STEPS; do
        for x in "$s" "$s.log"; do
            if [ -f "$1/$x" ] && cmp -s <(gunzip -c "$REF/$x.gz") "$1/$x"; then
                echo "  $x identical"
            else
                echo "  $x differs from v2412's"; r=1
            fi
        done
    done
    return $r
}

fail=0
run "$WORK/cases" "$WORK/out" 1 || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.surfaceMeshExtract; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (block B's first vertex moved by 0.01)"
run "$WORK/cases" "$WORK/out-control" 1.01 > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== surfaceMeshExtract2412 validation: PASS"; else echo "== surfaceMeshExtract2412 validation: FAIL"; exit 1; fi

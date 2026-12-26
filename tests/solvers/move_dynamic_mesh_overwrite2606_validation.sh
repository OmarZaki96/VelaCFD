#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# A rotating faceZone moved once with `moveDynamicMesh -overwrite`, as
# OpenFOAM v2606 does it, against the files v2606 wrote for the same
# synthetic case (stored in tests/utilities/data/moveDynamicMeshOverwrite2606;
# CI has no v2606). writeFormat binary. The steps:
#  - blockMesh (a box, one wall patch), topoSet (a cylinderToFace faceSet
#    and its faceZoneSet movingZone);
#  - surfaceMeshExtract -featureAngle 45 -faceZones '(movingZone)'
#    -extractZonePoints: the zone's points and its feature edges become
#    meshPoint patches of a BINARY pointMesh/boundary;
#  - foamDictionary system/controlDict -entry stopAt -set writeNow (the
#    rewritten controlDict must still name the release, so the next tool
#    writes v2606 headers);
#  - moveDynamicMesh -overwrite: displacementPointSmoothing
#    (geometricElementTransform) with solidBodyMotionDisplacement
#    (rotatingMotion) on the zone's points and slip on its edges; one step,
#    the moved points written to constant/polyMesh with empty zone files.
# pointMesh/boundary must be identical except for the padding bytes of
# each binary pointConstraint (OpenFOAM leaves them uninitialised); the
# points, cellZones and pointZones identical from their FoamFile line on.
# Must-fail control: omega 0.12 (not 0.1) must FAIL.
# MAKE_REFERENCE=1 with v2606 sourced rewrites the reference.
#
# Usage: tests/solvers/move_dynamic_mesh_overwrite2606_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "move_dynamic_mesh_overwrite2606_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: move_dynamic_mesh_overwrite2606_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/../utilities/data/moveDynamicMeshOverwrite2606"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
M=("$BUILD/vela" -solver moveDynamicMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && V=() && M=(moveDynamicMesh)

banner() {  # object
    cat << EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2606                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile { version 2.0; format ascii; class dictionary; object $1; }
EOF
}

makeCase() {  # dir, omega
    local c=$1
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant/triSurface" "$c/0"
    { banner controlDict; cat << 'EOF'
application moveDynamicMesh; startFrom startTime; startTime 0; stopAt endTime; endTime 5; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat binary; writePrecision 10; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { banner blockMeshDict; cat << 'EOF'
vertices ( (-1 -1 -1) (1 -1 -1) (1 1 -1) (-1 1 -1) (-1 -1 1) (1 -1 1) (1 1 1) (-1 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (10 9 8) simpleGrading (1 1.2 1) );
boundary ( walls { type wall; faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2) (0 3 2 1) (4 5 6 7) ); } );
EOF
    } > "$c/system/blockMeshDict"
    { banner topoSetDict; cat << 'EOF'
actions
(
    { name movingZoneFaces; type faceSet; action new; source cylinderToFace; point1 (0 -0.15 0); point2 (0 0.15 0); radius 0.55; }
    { name movingZone; type faceZoneSet; action new; source setToFaceZone; faceSet movingZoneFaces; }
);
EOF
    } > "$c/system/topoSetDict"
    { banner fvSchemes; cat << 'EOF'
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { banner fvSolution; echo "PIMPLE { }"; } > "$c/system/fvSolution"
    { banner dynamicMeshDict; cat << 'EOF'
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs ( fvMotionSolvers );
motionSolver displacementPointSmoothing;
displacementPointSmoothingCoeffs { pointSmoother geometricElementTransform; transformationParameter 0.667; nPointSmootherIter 10; }
EOF
    } > "$c/constant/dynamicMeshDict"
    { banner pointDisplacement | sed 's/class dictionary/class pointVectorField/'; cat << EOF
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    walls { type fixedValue; value uniform (0 0 0); }
    movingZone
    {
        type solidBodyMotionDisplacement;
        solidBodyMotionFunction rotatingMotion;
        rotatingMotionCoeffs { origin (0 0 0); axis (0 1 0); omega $2; }
    }
    movingZoneEdges { type slip; }
}
EOF
    } > "$c/0/pointDisplacement"
}

runCase() {  # dir -> logs (OpenFOAM's tools when V is empty)
    (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1 && "${V[@]}" topoSet > log.topoSet 2>&1 &&
        "${V[@]}" surfaceMeshExtract -featureAngle 45 -patches '(ZZZZZZ)' -faceZones '(movingZone)' \
            -extractZonePoints constant/triSurface/dummy.obj > log.surfaceMeshExtract 2>&1 &&
        "${V[@]}" foamDictionary system/controlDict -entry stopAt -set writeNow > log.foamDictionary 2>&1 &&
        "${M[@]}" -overwrite > log.moveDynamicMesh 2>&1)
}

body() { sed -n '/^FoamFile/,$p'; }
FILES="points cellZones pointZones"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v moveDynamicMesh >/dev/null || { echo "OpenFOAM v2606 is not sourced"; exit 1; }
    makeCase "$WORK/case" 0.1
    runCase "$WORK/case" || { echo "OpenFOAM failed"; tail -n 5 "$WORK"/case/log.*; exit 1; }
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for f in $FILES pointMesh/boundary; do
        mkdir -p "$REF/$(dirname "$f")"
        body < "$WORK/case/constant/polyMesh/$f" > "$REF/$f"
    done
    echo "reference written to $REF"
    exit 0
fi

# pointMesh/boundary with each binary List<pointConstraint> entry's padding
# (bytes 4..7 of its 32: label=32, scalar=64) zeroed.
pointBoundary() {
    python3 - "$1" << 'PY'
import re, sys
b = bytearray(open(sys.argv[1], "rb").read())
b = b[b.index(b"FoamFile"):]
for m in re.finditer(rb"List<pointConstraint> \n(\d+)\n\(", bytes(b)):
    n, s = int(m.group(1)), m.end()
    for k in range(n):
        b[s + 32 * k + 4:s + 32 * k + 8] = b"\0\0\0\0"
sys.stdout.buffer.write(bytes(b))
PY
}

compare() {  # case dir -> 0 when every file matches
    local r=0 f m=$1/constant/polyMesh
    for f in $FILES; do
        [ -f "$m/$f" ] && cmp -s "$REF/$f" <(body < "$m/$f") || { echo "  $f differs"; r=1; }
    done
    cmp -s <(pointBoundary "$REF/pointMesh/boundary") <(pointBoundary "$m/pointMesh/boundary") ||
        { echo "  pointMesh/boundary differs"; r=1; }
    grep -q "^  Version:  2606$" "$1/system/controlDict" || { echo "  controlDict lost its release"; r=1; }
    [ ! -d "$1/1/polyMesh" ] || { echo "  1/polyMesh written"; r=1; }
    return $r
}

fail=0
makeCase "$WORK/case" 0.1
if runCase "$WORK/case" && compare "$WORK/case"; then
    echo "PASS case"
else
    echo "FAIL case"; tail -n 5 "$WORK"/case/log.*; fail=1
fi
makeCase "$WORK/control" 0.12
if runCase "$WORK/control" && compare "$WORK/control" > /dev/null; then
    echo "control unexpectedly PASSED"; fail=1
else
    echo "control FAILED as expected"
fi

if [ $fail = 0 ]; then
    echo "moveDynamicMeshOverwrite2606 validation PASSED"
else
    echo "moveDynamicMeshOverwrite2606 validation FAILED"; exit 1
fi

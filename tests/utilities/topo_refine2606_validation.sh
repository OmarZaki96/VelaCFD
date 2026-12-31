#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela topoSet` and `vela refineMesh` on an OpenFOAM v2606 case against
# the output v2606 wrote for it, stored in tests/utilities/data/topoRefine2606
# (CI has no v2606). The case: a graded 2-D square (walls on three sides in
# a group, a lid wall, empty front and back) and
#  - topoSet with v2606's patchDistanceToCell (one patch, a list, a
#    regular expression, a group, a [minDistance, distance] band and a
#    subtract), cylinderToCell (v2606 takes the axis distance from a cross
#    product), cylinderAnnulusToCell (outerRadius / innerRadius),
#    searchableSurfaceToCell on a closed STL surface the test writes
#    (triSurfaceMesh and closedTriSurfaceMesh) and cell,
#    face and point zone sets whose labels pass twice their number (the set
#    files list them in the zone set's hash-table order; v2606's zones file
#    layout);
#  - refineMesh with "coordinateSystem user": a cylindrical system's tan1
#    (radial at each cell centre), then a second topoSet and refineMesh at
#    time 1 (startFrom latestTime: the mesh and the cell set are read from
#    the time directory) with a rotated cartesian system's tan2.
# The zones files, every set and the meshes at times 1 and 2 must be
# identical from their FoamFile line on, the logs from "Reading" /
# "Refining" on.
# Must-fail control: a patchDistanceToCell distance of 0.13 (not 0.12) and
# an annulus inner radius of 0.2 (not 0.15) and a surface apex at x 0.75
# (not 0.55) must FAIL.
# MAKE_REFERENCE=1 with v2606 sourced rewrites the reference.
#
# Usage: tests/utilities/topo_refine2606_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "topo_refine2606_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: topo_refine2606_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/topoRefine2606"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

makeCase() {  # dir, distance, inner radius, surface apex x
    local c=$1
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant/triSurface"
    # A closed tetrahedron (outward normals) around part of the square.
    python3 - "$c/constant/triSurface/blob.stl" "$4" << 'PY'
import sys
a = float(sys.argv[2])
v = [(0.15, 0.1, -1.0), (0.9, 0.3, -1.0), (0.3, 0.85, -1.0), (a, 0.45, 1.5)]
t = [(0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3)]
with open(sys.argv[1], "w") as f:
    f.write("solid blob\n")
    for i, j, k in t:
        f.write("  facet normal 0 0 0\n    outer loop\n")
        for n in (i, j, k):
            f.write("      vertex %.6g %.6g %.6g\n" % v[n])
        f.write("    endloop\n  endfacet\n")
    f.write("endsolid blob\n")
PY
    cat > "$c/system/controlDict" << 'EOF'
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2606                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application refineMesh; startFrom latestTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 8; writeCompression off;
timeFormat general; timePrecision 6;
EOF
    cat > "$c/system/blockMeshDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (16 14 1) simpleGrading (1.3 0.8 1) );
edges ();
boundary
(
    lid { type wall; faces ( (3 7 6 2) ); }
    leftWall { type wall; inGroups (sides); faces ( (0 4 7 3) ); }
    rightWall { type wall; inGroups (sides); faces ( (2 6 5 1) ); }
    floor { type wall; faces ( (1 5 4 0) ); }
    frontAndBack { type empty; faces ( (0 3 2 1) (4 5 6 7) ); }
);
EOF
    cat > "$c/system/topoSetDict" << EOF
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name d1; type cellSet; action new; source patchDistanceToCell; patch lid; distance $2; }
    { name d2; type cellSet; action new; source patchDistanceToCell; patches (lid floor); distance 0.2; }
    { name d3; type cellSet; action new; source patchDistanceToCell; patch "(left|right).*"; minDistance 0.1; distance 0.3; }
    { name d3; type cellSet; action subtract; source patchDistanceToCell; patch sides; distance 0.15; }
    { name d4; type cellSet; action new; source patchDistanceToCell; patches (sides lid); minDistance 0.05; distance 0.25; }
    { name c1; type cellSet; action new; source cylinderToCell; point1 (0.1 0.2 -1); point2 (0.7 0.9 1); radius 0.3; }
    { name c2; type cellSet; action new; source cylinderToCell; p1 (0.5 0.5 -1); p2 (0.5 0.5 1); radius 0.4; innerRadius 0.2; }
    { name c3; type cellSet; action new; source cylinderAnnulusToCell; p1 (0.4 0.6 -1); p2 (0.4 0.6 1); innerRadius $3; outerRadius 0.45; }
    { name z1; type cellZoneSet; action new; source setToCellZone; set c3; }
    { name f1; type faceSet; action new; source cellToFace; set d1; option all; }
    { name fz1; type faceZoneSet; action new; source setToFaceZone; faceSet f1; }
    { name p1; type pointSet; action new; source cellToPoint; set c1; option all; }
    { name pz1; type pointZoneSet; action new; source setToPointZone; set p1; }
    { name r1; type cellSet; action new; source cylinderAnnulusToCell; p1 (0.5 0.5 -1); p2 (0.5 0.5 1); innerRadius $3; outerRadius 0.4; }
    { name s1; type cellSet; action new; source searchableSurfaceToCell; surfaceType triSurfaceMesh; surfaceName blob.stl; }
    { name s2; type cellSet; action new; source searchableSurfaceToCell; surfaceType closedTriSurfaceMesh; surfaceName blob.stl; }
);
EOF
    cat > "$c/system/topoSetDict_level2" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name r1; type cellSet; action new; source patchDistanceToCell; patch floor; distance 0.25; }
);
EOF
    cat > "$c/system/refineMeshDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }
set r1;
coordinateSystem user;
userCoeffs { type cylindrical; origin (0.5 0.5 0); e1 (1 0 0); e3 (0 0 1); }
directions ( tan1 );
useHexTopology true;
geometricCut false;
writeMesh false;
EOF
    cat > "$c/system/refineMeshDict_level2" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }
set r1;
coordinateSystem user;
userCoeffs { type cartesian; origin (0 0 0); e1 (1 0.4 0); e3 (0 0 1); }
directions ( tan2 );
useHexTopology true;
geometricCut false;
writeMesh false;
EOF
}

runCase() {  # dir -> logs (OpenFOAM's tools when V is empty)
    (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1 && "${V[@]}" topoSet > log.topoSet 2>&1 &&
        "${V[@]}" refineMesh > log.refineMesh 2>&1 &&
        "${V[@]}" topoSet -dict system/topoSetDict_level2 > log.topoSet2 2>&1 &&
        "${V[@]}" refineMesh -dict system/refineMeshDict_level2 > log.refineMesh2 2>&1)
}

body() { sed -n '/^FoamFile/,$p' | grep -v '^    note '; }
logOf() {  # from the first "Reading"/"Refining" line, End and paths dropped
    sed -n '/^Reading \|^Refining /,$p' | grep -v '^End$' | sed -e '/^$/d' -e 's|"/[^"]*/\([0-9]*/polyMesh/cellMap\)"|"\1"|'
}
FILES="constant/polyMesh/cellZones constant/polyMesh/faceZones constant/polyMesh/pointZones"
for s in d1 d2 d3 d4 c1 c2 c3 z1 f1 fz1 p1 pz1 r1 s1 s2; do FILES="$FILES constant/polyMesh/sets/$s"; done
for t in 1 2; do
    for f in points faces owner neighbour boundary cellMap sets/refinedCells; do FILES="$FILES $t/polyMesh/$f"; done
done
FILES="$FILES 1/polyMesh/sets/r1"
LOGS="topoSet refineMesh topoSet2 refineMesh2"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v topoSet >/dev/null || { echo "OpenFOAM v2606 is not sourced"; exit 1; }
    makeCase "$WORK/case" 0.12 0.15 0.55
    runCase "$WORK/case" || { echo "OpenFOAM failed"; tail -n 5 "$WORK"/case/log.*; exit 1; }
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for f in $FILES; do mkdir -p "$REF/$(dirname "$f")"; body < "$WORK/case/$f" > "$REF/$f"; done
    for l in $LOGS; do logOf < "$WORK/case/log.$l" > "$REF/log.$l"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir -> 0 when every file and log matches
    local r=0 f l
    for f in $FILES; do
        [ -f "$1/$f" ] && cmp -s "$REF/$f" <(body < "$1/$f") || { echo "  $f differs"; r=1; }
    done
    for l in $LOGS; do
        cmp -s "$REF/log.$l" <(logOf < "$1/log.$l") || { echo "  log.$l differs"; r=1; }
    done
    return $r
}

fail=0
makeCase "$WORK/case" 0.12 0.15 0.55
if runCase "$WORK/case" && compare "$WORK/case"; then
    echo "PASS case"
else
    echo "FAIL case"; tail -n 5 "$WORK"/case/log.*; fail=1
fi
makeCase "$WORK/control" 0.13 0.2 0.75
if runCase "$WORK/control" && compare "$WORK/control" > /dev/null; then
    echo "control unexpectedly PASSED"; fail=1
else
    echo "control FAILED as expected"
fi

if [ $fail = 0 ]; then echo "topoRefine2606 validation PASSED"; else echo "topoRefine2606 validation FAILED"; exit 1; fi

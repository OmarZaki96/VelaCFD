#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela createPatch` and `vela checkMesh` on an OpenFOAM v2606 case with
# cyclicACMI couples, against the output v2606 wrote for it (stored in
# tests/utilities/data/createPatchAcmi2606; CI has no v2606). The case: two
# blocks of a 2-D channel touching without matching faces (a wide block and
# a narrow one beside it), each side of the interface its own patch, the
# front and back an empty patch. createPatch makes, from each interface
# patch, a cyclicACMI couple and its blockage wall (every face goes to both:
# duplicate faces), plus a patch built from no faces. v2606's
# fvMeshTools::addPatch puts new patches before the first empty (or
# processor) patch and keeps the empty patches it added. checkMesh then
# builds the ACMI interpolation (logged as the mesh is read) and runs its
# checks on the coverage-scaled face areas.
# The polyMesh files must be identical from their FoamFile line on, the
# logs from "Create mesh" on (but checkMesh's boundary openness, a
# round-off value here).
# Must-fail control: the narrow block moved by 0.1 must FAIL.
# MAKE_REFERENCE=1 with v2606 sourced rewrites the reference.
#
# Usage: tests/utilities/create_patch_acmi2606_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "create_patch_acmi2606_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: create_patch_acmi2606_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/createPatchAcmi2606"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

makeCase() {  # dir, narrow block's lower y
    local c=$1 y0=$2 y1
    y1=$(python3 -c "print($2 + 0.4)")
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant"
    cat > "$c/system/controlDict" << 'EOF'
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2606                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application icoFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 8; writeCompression off;
timeFormat general; timePrecision 6;
EOF
    cat > "$c/system/blockMeshDict" << EOF
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)
    (1 $y0 0) (2 $y0 0) (2 $y1 0) (1 $y1 0) (1 $y0 0.1) (2 $y0 0.1) (2 $y1 0.1) (1 $y1 0.1)
);
blocks ( hex (0 1 2 3 4 5 6 7) (5 6 1) simpleGrading (1 1 1) hex (8 9 10 11 12 13 14 15) (4 3 1) simpleGrading (1 1 1) );
boundary
(
    walls { type wall; faces ( (0 4 7 3) (1 5 4 0) (3 7 6 2) (9 13 12 8) (11 15 14 10) ); }
    outlet { type patch; faces ( (10 14 13 9) ); }
    frontAndBack { type empty; faces ( (0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15) ); }
    aSide { type wall; faces ( (2 6 5 1) ); }
    bSide { type wall; faces ( (8 12 15 11) ); }
);
EOF
    cat > "$c/system/fvSchemes" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
EOF
    cat > "$c/system/createPatchDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
pointSync false;
patches
(
    { name aCouple; patchInfo { type cyclicACMI; nonOverlapPatch aBlockage; neighbourPatch bCouple; } constructFrom patches; patches (aSide); }
    { name aBlockage; patchInfo { type wall; } constructFrom patches; patches (aSide); }
    { name bCouple; patchInfo { type cyclicACMI; nonOverlapPatch bBlockage; neighbourPatch aCouple; } constructFrom patches; patches (bSide); }
    { name bBlockage; patchInfo { type wall; } constructFrom patches; patches (bSide); }
    { name spare; patchInfo { type patch; } constructFrom patches; patches (noSuchPatch); }
);
EOF
}

runCase() {  # dir -> logs (OpenFOAM's tools when V is empty)
    (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1 && "${V[@]}" createPatch -overwrite > log.createPatch 2>&1 &&
        "${V[@]}" checkMesh > log.checkMesh 2>&1)
}

body() { sed -n '/^FoamFile/,$p' | grep -v '^    note '; }
# (Boundary openness is left out: its x component here is the round-off
# of the partly covered faces' scaled areas, ~1e-18 against areas of 0.03,
# and its last digit differs.)
logOf() {
    sed -n '/^Create mesh/,$p' | grep -v '^End$' | sed -e '/^$/d' -e '/^ExecutionTime/d' -e '/Boundary openness/d'
}
FILES="points faces owner neighbour boundary"
LOGS="createPatch checkMesh"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v createPatch >/dev/null || { echo "OpenFOAM v2606 is not sourced"; exit 1; }
    makeCase "$WORK/case" 0.2
    runCase "$WORK/case" || { echo "OpenFOAM failed"; tail -n 5 "$WORK"/case/log.*; exit 1; }
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for f in $FILES; do body < "$WORK/case/constant/polyMesh/$f" > "$REF/$f"; done
    for l in $LOGS; do logOf < "$WORK/case/log.$l" > "$REF/log.$l"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir -> 0 when every file and log matches
    local r=0 f l
    for f in $FILES; do
        [ -f "$1/constant/polyMesh/$f" ] && cmp -s "$REF/$f" <(body < "$1/constant/polyMesh/$f") ||
            { echo "  $f differs"; r=1; }
    done
    for l in $LOGS; do
        cmp -s "$REF/log.$l" <(logOf < "$1/log.$l") || { echo "  log.$l differs"; r=1; }
    done
    return $r
}

fail=0
makeCase "$WORK/case" 0.2
if runCase "$WORK/case" && compare "$WORK/case"; then
    echo "PASS case"
else
    echo "FAIL case"; tail -n 5 "$WORK"/case/log.*; fail=1
fi
makeCase "$WORK/control" 0.3
if runCase "$WORK/control" && compare "$WORK/control" > /dev/null; then
    echo "control unexpectedly PASSED"; fail=1
else
    echo "control FAILED as expected"
fi

if [ $fail = 0 ]; then echo "createPatchAcmi2606 validation PASSED"; else echo "createPatchAcmi2606 validation FAILED"; exit 1; fi

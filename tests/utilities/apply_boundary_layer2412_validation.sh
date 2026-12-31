#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela applyBoundaryLayer` on OpenFOAM v2412 cases against the 0/U v2412
# wrote, stored in tests/utilities/data/applyBoundaryLayer2412 (CI has no
# v2412). The case is a graded channel with a wall floor, a slip lid,
# inlet/outlet and cyclic sides (as NACA4412), and a 0/U with macro entries
# beside the field (OpenFOAM writes only the field's own entries back):
#  - "wave": the meshWave wall distance, waving through the cyclic sides;
#  - "exact": fvSchemes wallDist method exactDistance (the nearest point of
#    the triangulated walls), ASCII at writePrecision 17.
# 0/U must hold the same tokens as v2412's from its FoamFile line on (values
# within 1e-12 relative: exactDistance's nearest points can differ by a
# few ulps), and the log must match from "Reading field U" on.
# Must-fail control: -ybl 0.21 (not 0.2) must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/apply_boundary_layer2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "apply_boundary_layer2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: apply_boundary_layer2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/applyBoundaryLayer2412"
CASES="wave exact"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

makeCase() {  # dir, method
    local c=$1
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant" "$c/0"
    cat > "$c/system/controlDict" << 'EOF'
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6;
EOF
    cat > "$c/system/fvSchemes" << EOF
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method $2; }
EOF
    echo 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }' > "$c/system/fvSolution"
    cat > "$c/system/blockMeshDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ( (0 0 0) (2 0 0) (2 0.7 0) (0 0.5 0) (0 0 0.3) (2 0 0.3) (2 0.7 0.3) (0 0.5 0.3) );
blocks ( hex (0 1 2 3 4 5 6 7) (12 10 4) simpleGrading (1 4 1) );
edges ();
boundary
(
    inlet { type patch; faces ( (0 4 7 3) ); }
    outlet { type patch; faces ( (1 2 6 5) ); }
    floor { type wall; faces ( (0 1 5 4) ); }
    lid { type patch; faces ( (3 7 6 2) ); }
    side0 { type cyclic; neighbourPatch side1; faces ( (0 3 2 1) ); }
    side1 { type cyclic; neighbourPatch side0; faces ( (4 5 6 7) ); }
);
EOF
    cat > "$c/0/U" << 'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
AoA             5;
inletVelocity   (0.996 0.087 0.01);
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform $inletVelocity;
boundaryField
{
    inlet { type fixedValue; value uniform $inletVelocity; }
    outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform $inletVelocity; }
    floor { type noSlip; }
    lid { type slip; }
    side0 { type cyclic; }
    side1 { type cyclic; }
}
EOF
}

body() { sed -n '/^FoamFile/,$p'; }
logOf() { sed -n '/^Reading field U/,$p' | grep -v '^End$\|^ExecutionTime' | sed '/^$/d'; }
ybl() { [ "$1" = control ] && echo 0.21 || echo 0.2; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v applyBoundaryLayer >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}" && mkdir -p "$REF"
fi

fail=0
for c in $CASES control; do
    m=meshWave
    [ "$c" = exact ] && m=exactDistance
    d="$WORK/$c"
    makeCase "$d" "$m"
    (cd "$d" && "${V[@]}" blockMesh > log.blockMesh 2>&1 &&
        "${V[@]}" applyBoundaryLayer -ybl "$(ybl "$c")" > log.applyBoundaryLayer 2>&1) ||
        { echo "FAIL $c: run"; tail -n 5 "$d/log.applyBoundaryLayer"; fail=1; continue; }
    if [ "${MAKE_REFERENCE:-}" = 1 ]; then
        [ "$c" = control ] && continue
        mkdir -p "$REF/$c"
        body < "$d/0/U" > "$REF/$c/U"
        logOf < "$d/log.applyBoundaryLayer" > "$REF/$c/log"
        continue
    fi
    r=wave
    [ "$c" != control ] && r=$c
    ok=1
    python3 - "$REF/$r/U" <(body < "$d/0/U") << 'PY' || ok=0
import re, sys
a, b = (re.findall(r'[^\s()\[\];{}]+|[()\[\];{}]', open(p).read()) for p in sys.argv[1:3])
if len(a) != len(b): sys.exit(1)
for x, y in zip(a, b):
    if x == y: continue
    try:
        fx, fy = float(x), float(y)
    except ValueError:
        sys.exit(1)
    if abs(fx - fy) > 1e-12 * max(abs(fx), abs(fy)): sys.exit(1)
PY
    cmp -s "$REF/$r/log" <(logOf < "$d/log.applyBoundaryLayer") || ok=0
    if [ "$c" = control ]; then
        if [ $ok = 1 ]; then echo "control unexpectedly PASSED"; fail=1; else echo "control FAILED as expected"; fi
    elif [ $ok = 1 ]; then
        echo "PASS $c"
    else
        echo "FAIL $c"; fail=1
    fi
done
[ "${MAKE_REFERENCE:-}" = 1 ] && { echo "reference written to $REF"; exit 0; }

if [ $fail = 0 ]; then echo "applyBoundaryLayer2412 validation PASSED"; else echo "applyBoundaryLayer2412 validation FAILED"; exit 1; fi

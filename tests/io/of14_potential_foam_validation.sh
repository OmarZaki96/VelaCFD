#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's potentialFoam forms against stored
# OpenFOAM 14 results: potential flow past a step in a 2-D channel
# (potentialFoam -functionObjects -writePhi -writep), a coded function
# object at the end that looks a patch up with mesh().boundary().findIndex
# and writes a field from its velocity, and foamPostProcess -func
# streamFunction (the built-in copy of OpenFOAM's configuration file). The
# mesh points are OpenFOAM 14 blockMesh's (stored).
# Must-fail control: inlet velocity 1 -> 1.01.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/io/of14_potential_foam_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_potential_foam_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_potential_foam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14PotentialFoam"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_POTENTIAL_TOL:-1e-9}
NAMES="U phi p Phi UInlet streamFunction"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

banner() {
    printf '/*---------------------------------------------------------------------------*\\\n'
    printf '  =========                 |\n'
    printf '  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n'
    printf '   \\\\    /   O peration     | Website:  https://openfoam.org\n'
    printf '    \\\\  /    A nd           | Version:  14\n'
    printf '     \\\\/     M anipulation  |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
}
header() {
    banner
    printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir inlet-velocity
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.4 0 0) (0.4 0.1 0) (0 0.1 0) (1 0.1 0) (1 0.3 0) (0.4 0.3 0) (0 0.3 0)
    (0 0 0.01) (0.4 0 0.01) (0.4 0.1 0.01) (0 0.1 0.01) (1 0.1 0.01) (1 0.3 0.01) (0.4 0.3 0.01) (0 0.3 0.01)
);
blocks
(
    hex (0 1 2 3 8 9 10 11) (16 5 1) simpleGrading (1 1 1)
    hex (3 2 6 7 11 10 14 15) (16 9 1) simpleGrading (1 1.5 1)
    hex (2 4 5 6 10 12 13 14) (20 9 1) simpleGrading (1.3 1.5 1)
);
boundary
(
    inlet { type patch; faces ((0 8 11 3) (3 11 15 7)); }
    outlet { type patch; faces ((4 12 13 5)); }
    walls { type wall; faces ((0 1 9 8) (1 2 10 9) (2 4 12 10) (7 15 14 6) (6 14 13 5)); }
    frontAndBack { type empty; faces ((0 3 2 1) (3 7 6 2) (2 6 5 4) (8 9 10 11) (11 10 14 15) (10 12 13 14)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary functions
      cat <<'EOF'
inletVelocity
{
    type coded;
    libs ("libutilityFunctionObjects.so");
    codeInclude
    #{
        #include "volFields.H"
    #};
    codeEnd
    #{
        const volVectorField& U = mesh().lookupObject<volVectorField>("U");
        const label inletI = mesh().boundary().findIndex("inlet");
        const label wallsI = mesh().boundary().findIndex("walls");
        const label noneI = mesh().boundary().findIndex("noSuchPatch");
        scalar Uin = 0;
        if (U.boundaryField()[inletI].size()) Uin = U.boundaryField()[inletI][0].x();
        volScalarField UInlet
        (
            IOobject("UInlet", mesh().time().name(), U.mesh(), IOobject::NO_READ, IOobject::AUTO_WRITE),
            mag(U)*(Uin + scalar(noneI + 2*wallsI + inletI))
        );
        UInlet.write();
    #};
}
EOF
    } > "$c/system/functions"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div(div(phi,U)) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    Phi { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    p { $Phi; }
}
potentialFlow { nNonOrthogonalCorrectors 2; }
EOF
    } > "$c/system/fvSolution"
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      printf '    inlet { type fixedValue; value uniform (%s 0 0); }\n' "$2"
      printf '    outlet { type zeroGradient; }\n    walls { type slip; }\n    frontAndBack { type empty; }\n}\n'
    } > "$c/0/U"
    { header volScalarField p
      printf 'dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n'
      printf '    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n'
      printf '    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n'
    } > "$c/0/p"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 1
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 &&
        potentialFoam -functionObjects -writePhi -writep > log.potentialFoam 2>&1 &&
        foamPostProcess -func streamFunction > log.foamPostProcess 2>&1) ||
        { echo "OpenFOAM failed"; tail -n 30 "$WORK"/ref/log.*; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/0/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" -solver potentialFoam -functionObjects -writePhi -writep > log.vela 2>&1 &&
        "$BUILD/vela" foamPostProcess -func streamFunction > log.foamPostProcess 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/0"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/case" 1
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/0" "$r" "$TOL" $NAMES; then
    echo "PASS potentialFoam, coded findIndex and streamFunction"
else
    echo "FAIL potentialFoam, coded findIndex and streamFunction"; fail=1
fi

setUp "$WORK/control" 1.01
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/0" "$r" "$TOL" U phi p Phi streamFunction > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the inlet velocity"; fail=1
else
    echo "PASS must-fail control (inlet velocity 1 -> 1.01)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 potentialFoam validation: PASS" ||
    { echo "== OpenFOAM 14 potentialFoam validation: FAIL"; exit 1; }

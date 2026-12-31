#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13/14 inletOutlet with no "value" entry
# against stored OpenFOAM 14 results: the patch starts at its inletValue
# with the dictionary constructor's coefficients (valueFraction 0,
# refGradient 0) until its first update, as a value read from the file
# (OpenFOAM 14 wingMotion2D_steady: U, k and omega outlets have no value).
# A 2-D channel with kOmegaSST and wall functions, U/k/omega outlets
# inletOutlet without value, four incompressibleFluid steps with converged
# solvers; U, p, k, omega and nut are compared.
# Must-fail control: the U outlet inletValue (0 0 0) -> (0.1 0 0).
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/solvers/of14_inlet_outlet_start_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_inlet_outlet_start_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_inlet_outlet_start_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14InletOutletStart"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_OF14_IO_TOL:-1e-10}
END=0.004
NAMES="U p k omega nut"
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
field() {  # file class dims internal inlet outlet wall top
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    wall { %s }\n    top { %s }\n' "$5" "$6" "$7" "$8"
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$1"
}

setUp() {  # dir outlet-inletValue-Ux
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (1 0 0) (1 0.1 0) (0 0.1 0) (0 0 0.01) (1 0 0.01) (1 0.1 0.01) (0 0.1 0.01) );
blocks ( hex (0 1 2 3 4 5 6 7) (30 20 1) simpleGrading (1 8 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    wall { type wall; faces ((1 5 4 0)); }
    top { type symmetryPlane; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      printf 'solver incompressibleFluid;\nstartFrom startTime; startTime 0; stopAt endTime; endTime %s; deltaT 0.001;\n' "$END"
      printf 'writeControl timeStep; writeInterval 4; writeFormat ascii; writePrecision 17;\n'
      printf 'writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;\n'
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div(phi,k) Gauss upwind; div(phi,omega) Gauss upwind;
             div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    pFinal { $p; }
    "(U|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|omega)Final" { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-4;\n'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model kOmegaSST; turbulence on; printCoeffs on; }\n'
    } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (1 0 0)' 'type fixedValue; value uniform (1 0 0);' \
        "type inletOutlet; inletValue uniform ($2 0 0);" 'type noSlip;' 'type symmetryPlane;'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type fixedValue; value uniform 0;' 'type zeroGradient;' 'type symmetryPlane;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.01' 'type fixedValue; value uniform 0.01;' \
        'type inletOutlet; inletValue uniform 0.02;' 'type kqRWallFunction; value uniform 0.01;' 'type symmetryPlane;'
    field "$c/0/omega" volScalarField '[0 0 -1 0 0 0 0]' 'uniform 20' 'type fixedValue; value uniform 20;' \
        'type inletOutlet; inletValue uniform 30;' 'type omegaWallFunction; value uniform 20;' 'type symmetryPlane;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' 'type nutkWallFunction; value uniform 0;' 'type symmetryPlane;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; tail -n 30 "$WORK"/ref/log.*; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference"
rm -rf "$r"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/case" 0
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS inletOutlet with no value starts as OpenFOAM 14"
else
    echo "FAIL inletOutlet with no value starts as OpenFOAM 14"; fail=1
fi

setUp "$WORK/control" 0.1
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the outlet inletValue"; fail=1
else
    echo "PASS must-fail control (outlet inletValue 0 -> 0.1)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 inletOutlet start validation: PASS" ||
    { echo "== OpenFOAM 14 inletOutlet start validation: FAIL"; exit 1; }

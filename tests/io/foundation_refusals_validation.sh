#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Refusal gate: forms that OpenFOAM refuses must be refused by Vela too
# (found by the OpenFOAM 13 settings sweep). A small OpenFOAM 13 lid-driven
# cavity (incompressibleFluid, kOmegaSST with wallDist) runs; then
#   - div(phi,U) Gauss limitedLinear01 1: OpenFOAM builds the bounded (01)
#     limited schemes for scalars only ("Unknown discretisation scheme"),
#   - nut nutUBlendedWallFunction on the lid: not an OpenFOAM 13 condition,
#   - no wallDist in fvSchemes: OpenFOAM 13 reads it as mandatory,
# must each stop with Vela's refusal. The base case must run (control).
#
# Usage: tests/io/foundation_refusals_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_refusals_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: foundation_refusals_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)

header() {  # class object
    printf 'FoamFile\n{\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}
field() {  # file class dims internal lid walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    movingWall { %s }\n    fixedWalls { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6"
    } > "$1"
}

setUp() {  # dir
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (8 8 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      printf 'solver incompressibleFluid;\nstartFrom startTime; startTime 0; stopAt endTime; endTime 0.01;\n'
      printf 'deltaT 0.005; writeControl timeStep; writeInterval 2; writeFormat ascii; writePrecision 12;\n'
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss limitedLinearV 1;
    div(phi,k) Gauss upwind; div(phi,omega) Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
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
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; }
    "(U|k|omega).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-05;\n'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType RAS;\nRAS { model kOmegaSST; turbulence on; }\n'; } \
        > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' \
        'type fixedValue; value uniform (1 0 0);' 'type noSlip;'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'type zeroGradient;' 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.00375' \
        'type kqRWallFunction; value uniform 0.00375;' 'type kqRWallFunction; value uniform 0.00375;'
    field "$c/0/omega" volScalarField '[0 0 -1 0 0 0 0]' 'uniform 2.6' \
        'type omegaWallFunction; value uniform 2.6;' 'type omegaWallFunction; value uniform 2.6;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' \
        'type nutkWallFunction; value uniform 0;' 'type nutkWallFunction; value uniform 0;'
}

run() {  # dir -> exit code of vela
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$1/log.blockMesh"; exit 1; }
    local rc=0
    (cd "$1" && "$BUILD/vela" > log.vela 2>&1) || rc=$?
    return $rc
}

fail=0
setUp "$WORK/base"
if run "$WORK/base"; then
    echo "PASS control (the base case runs)"
else
    tail -n 20 "$WORK/base/log.vela"; echo "FAIL control (the base case runs)"; fail=1
fi

expectRefusal() {  # name dir pattern
    if run "$2"; then
        echo "FAIL $1: Vela ran a case OpenFOAM refuses"; fail=1
    elif grep -q "$3" "$2/log.vela"; then
        echo "PASS $1"
    else
        tail -n 20 "$2/log.vela"; echo "FAIL $1: stopped without the expected refusal"; fail=1
    fi
}

setUp "$WORK/limited01"
sed -i 's/div(phi,U) Gauss limitedLinearV 1;/div(phi,U) Gauss limitedLinear01 1;/' "$WORK/limited01/system/fvSchemes"
expectRefusal "limitedLinear01 on a vector field" "$WORK/limited01" "bounded (01) limited scheme"

setUp "$WORK/blended"
sed -i 's/movingWall { type nutkWallFunction;/movingWall { type nutUBlendedWallFunction;/' "$WORK/blended/0/nut"
expectRefusal "nutUBlendedWallFunction in an OpenFOAM 13 case" "$WORK/blended" "nutUBlendedWallFunction"

setUp "$WORK/noWallDist"
sed -i '/^wallDist/d' "$WORK/noWallDist/system/fvSchemes"
expectRefusal "kOmegaSST without wallDist" "$WORK/noWallDist" "without a wallDist sub-dictionary"

[ "$fail" = 0 ] && echo "== foundation refusals validation: PASS" ||
    { echo "== foundation refusals validation: FAIL"; exit 1; }

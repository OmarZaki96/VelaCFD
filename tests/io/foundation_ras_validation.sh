#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's RAS turbulence in Foundation cases
# (incompressibleFluid) against stored OpenFOAM 13 results (OpenFOAM v1912,
# which CI installs, computes these differently):
#   - the viscous stress div(interpolate(nuEff) (Sf & interpolate(dev2(T(grad
#     U))))) (v1912 interpolates the product);
#   - kEpsilon's epsilon source C1 G epsilon/k with the wall-function G, and
#     its bound epsilon >= Cmu k^2/(nutMaxCoeff nu);
#   - epsilonWallFunction: log-law or laminar values by yPlus, averaged over
#     a cell's wall faces by area;
#   - OpenFOAM 13's face centres (round-off, but it decides the limitedLinear
#     limiters on the uniform initial k and epsilon). For the same reason the
#     mesh points are OpenFOAM 13 blockMesh's (stored): its graded points
#     differ from VelaCFD's blockMesh in the last digit at a few points.
# A backward-facing step (2-D, 1040 cells graded towards the lower wall) as
# pitzDailySteady: SIMPLE, bounded limitedLinear, uniform initial fields,
# five iterations with tight solver tolerances: U, p, k, epsilon, nut.
# Must-fail control: C1 1.44 -> 1.4401.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_ras_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_ras_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_ras_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationRAS"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_RAS_TOL:-1e-9}
END=5
NAMES="U p k epsilon nut"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet wall
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    "(upperWall|lowerWall)" { %s }\n' "$5" "$6" "$7"
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$1"
}

setUp() {  # dir C1
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (-0.02 0 0) (0 0 0) (0 0.02 0) (-0.02 0.02 0) (0 -0.01 0) (0.1 -0.01 0) (0.1 0 0) (0.1 0.02 0)
    (-0.02 0 0.001) (0 0 0.001) (0 0.02 0.001) (-0.02 0.02 0.001) (0 -0.01 0.001) (0.1 -0.01 0.001)
    (0.1 0 0.001) (0.1 0.02 0.001)
);
blocks
(
    hex (0 1 2 3 8 9 10 11) (8 8 1) simpleGrading (1 1 1)
    hex (4 5 6 1 12 13 14 9) (40 6 1) simpleGrading (2 0.2 1)
    hex (1 6 7 2 9 14 15 10) (40 8 1) simpleGrading (2 1 1)
);
boundary
(
    inlet { type patch; faces ((0 8 11 3)); }
    outlet { type patch; faces ((5 6 14 13) (6 7 15 14)); }
    upperWall { type wall; faces ((3 11 10 2) (2 10 15 7)); }
    lowerWall { type wall; faces ((0 1 9 8) (1 4 12 9) (4 5 13 12)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 1 6 5) (1 2 7 6) (8 9 10 11) (12 13 14 9) (9 14 15 10)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; purgeWrite 0;
writeFormat ascii; writePrecision 15; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss limitedLinear 1;
    div(phi,epsilon) bounded Gauss limitedLinear 1;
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
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors { equations { U 0.9; ".*" 0.9; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-5;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; kEpsilonCoeffs { C1 %s; } }\n' "$2"
    } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type fixedValue; value uniform (10 0 0);' \
        'type zeroGradient;' 'type noSlip;'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type fixedValue; value uniform 0;' 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.375' 'type fixedValue; value uniform 0.375;' \
        'type inletOutlet; inletValue uniform 0.375; value uniform 0.375;' 'type kqRWallFunction; value uniform 0.375;'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 14.855' \
        'type fixedValue; value uniform 14.855;' 'type inletOutlet; inletValue uniform 14.855; value uniform 14.855;' \
        'type epsilonWallFunction; value uniform 14.855;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' 'type nutkWallFunction; value uniform 0;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 1.44
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    gzip -9 -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; exit 1; }
}

fail=0
setUp "$WORK/case" 1.44
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS kEpsilon backward-facing step"
else
    echo "FAIL kEpsilon backward-facing step"; fail=1
fi

setUp "$WORK/control" 1.4401
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see C1"; fail=1
else
    echo "PASS must-fail control (C1 1.44 -> 1.4401)"
fi

[ "$fail" = 0 ] && echo "== foundation RAS validation: PASS" || { echo "== foundation RAS validation: FAIL"; exit 1; }

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's omegaWallFunction `blending` (the
# wallFunctionBlenders: stepwise, binomial with exponent n, max, exponential
# and tanh; v2412's default is binomial with n 2, v1912's blended form).
# The case is a 2-D channel with a fine first cell at the lower wall
# (y+ spans the buffer layer), kOmegaSST and nutkWallFunction. OpenFOAM
# v1912, which CI installs, has no v2412, so the results are compared with
# what OpenFOAM v2412 computed for the same cases, stored in
# tests/solvers/data/omegaBlending2412 (17 digits, gzipped).
#
# 5 SIMPLE iterations per blending; U, p, k, omega and nut must agree within
# 1e-8 of their largest reference values.
# Control: the binomial n 3 reference against a run with the default
# blending (n 2) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/omega_blending2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "omega_blending2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: omega_blending2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/omegaBlending2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
END=5
[ -x "$BUILD/vela" ] || [ -n "$MAKE_REFERENCE" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {  # <release>
    cat <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  $1                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOF
}
header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}
field() {  # <class> <name> <dimensions> <internal> <inlet> <wall> <outlet>
    { header "$1" "$2"
      cat <<EOF
dimensions $3;
internalField uniform $4;
boundaryField
{
    inlet { $5 }
    lowerWall { $6 }
    outlet { $7 }
    top { type symmetryPlane; }
    frontAndBack { type empty; }
}
EOF
    }
}

makeCase() {  # <dir> <omega wall entries>
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (0.5 0 0) (0.5 0.05 0) (0 0.05 0)
    (0 0 0.01) (0.5 0 0.01) (0.5 0.05 0.01) (0 0.05 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) (20 30 1) simpleGrading (1 4 1) );
edges ();
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    lowerWall { type wall; faces ((0 1 5 4)); }
    top { type symmetryPlane; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { banner v2412
      header dictionary controlDict
      cat <<EOF
application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6;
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
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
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
    "(U|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors { equations { U 0.9; ".*" 0.8; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      echo 'simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }'
    } > "$c/constant/turbulenceProperties"
    field volVectorField U '[0 1 -1 0 0 0 0]' '(1 0 0)' 'type fixedValue; value uniform (1 0 0);' \
        'type noSlip;' 'type zeroGradient;' > "$c/0/U"
    field volScalarField p '[0 2 -2 0 0 0 0]' 0 'type zeroGradient;' 'type zeroGradient;' \
        'type fixedValue; value uniform 0;' > "$c/0/p"
    field volScalarField k '[0 2 -2 0 0 0 0]' 0.00375 'type fixedValue; value uniform 0.00375;' \
        'type kqRWallFunction; value uniform 0.00375;' 'type zeroGradient;' > "$c/0/k"
    field volScalarField omega '[0 0 -1 0 0 0 0]' 44 'type fixedValue; value uniform 44;' \
        "type omegaWallFunction; $2 value uniform 44;" 'type zeroGradient;' > "$c/0/omega"
    field volScalarField nut '[0 2 -1 0 0 0 0]' 0 'type calculated; value uniform 0;' \
        'type nutkWallFunction; value uniform 0;' 'type calculated; value uniform 0;' > "$c/0/nut"
}

# name and omegaWallFunction entries of each case
CASES=(
    "stepwise|blending stepwise;"
    "binomial3|blending binomial; n 3;"
    "max|blending max;"
    "exponential|blending exponential;"
    "tanh|blending tanh;"
)

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    for e in "${CASES[@]}"; do
        n=${e%%|*}
        makeCase "$WORK/$n" "${e#*|}"
        (cd "$WORK/$n" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1)
        mkdir -p "$REF/$n"
        cp "$WORK/$n/$END/"{U,p,k,omega,nut} "$REF/$n/"
        gzip -9 "$REF/$n/"*
    done
    echo "reference written to $REF"
    exit 0
fi

run() {  # <case dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed in $1"; tail -5 "$1/log.vela"; exit 1; }
}

# the stored reference is gzipped
R="$WORK/reference"
rm -rf "${R:?}"
cp -r "$REF" "$R"
gunzip -r "$R"

fail=0
for e in "${CASES[@]}"; do
    n=${e%%|*}
    makeCase "$WORK/$n" "${e#*|}"
    run "$WORK/$n"
    echo "== blending $n: fields at $END against OpenFOAM v2412"
    $FIELDS "$WORK/$n/$END" "$R/$n" $TOL U p k omega nut || fail=1
done

echo "== control: default blending (binomial n 2) against the n 3 reference (must fail)"
makeCase "$WORK/default" ""
run "$WORK/default"
if $FIELDS "$WORK/default/$END" "$R/binomial3" $TOL U p k omega nut > /dev/null; then
    echo "  the default blending matches the n 3 reference  FAILED"; fail=1
else
    echo "  differs, as it must"
fi

[ $fail -eq 0 ] && echo "omega_blending2412_validation: PASSED" || { echo "omega_blending2412_validation: FAILED"; exit 1; }

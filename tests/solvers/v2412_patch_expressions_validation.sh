#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's patch functions that OpenFOAM v1912,
# which CI installs, does not have: the PatchFunction1 `expression` as the
# uniformValue of uniformFixedValue (with a variable averaged on another
# patch, "pOut{outlet} = weightAverage(p)", and pos()), and uniformMixed with
# a Function1 value, a constant gradient and an expression value fraction
# (a do-it-yourself inletOutlet, "neg(phi)"), and with a time table value
# only. The results are compared with what OpenFOAM v2412 computed for the
# same case, stored in tests/solvers/data/v2412PatchExpressions (17 digits).
#
# The case: pimpleFoam (laminar, nu 1e-3) in a 2-D 1 x 0.1 m channel (40 x
# 10 cells), 20 steps of 0.002 s. U, p and phi within 1e-9 of their largest
# reference value.
# Must-fail control: the inlet's 0.5*pOut -> 0.6*pOut must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_patch_expressions_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_patch_expressions_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_patch_expressions_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412PatchExpressions"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_PATCH_EXPR_TOL:-1e-9}
END=0.04
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

header() {
    cat <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
\\*---------------------------------------------------------------------------*/
EOF
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <inlet coefficient>
    local c=$1 a=$2
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 0.1 0) (0 0.1 0) (0 0 0.01) (1 0 0.01) (1 0.1 0.01) (0 0.1 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (40 10 1) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.04;
deltaT 0.002; writeControl timeStep; writeInterval 20; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p|pFinal" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    "U|UFinal" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo "transportModel Newtonian; nu 1e-3;"; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo "simulationType laminar;"; } \
        > "$c/constant/turbulenceProperties"
    { header volVectorField U
      cat <<EOF
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet
    {
        type uniformFixedValue;
        value uniform (0 0 0);
        uniformValue
        {
            type expression;
            variables ( "pOut{outlet} = weightAverage(p)" );
            expression "(1 + $a*pOut)*vector(400*pos().y()*(0.1 - pos().y()), 0, 0)";
        }
    }
    outlet
    {
        type uniformMixed;
        value uniform (0 0 0);
        uniformValue constant (0 0 0);
        uniformGradient zero;
        uniformValueFraction { type expression; expression "neg(phi)"; }
    }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type uniformMixed; value uniform 0; uniformValue table ((0 0) (0.04 0.2)); }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
}

FIELDS_LIST="U p phi"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    of=$WORK/of
    makeCase "$of" 0.5
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    mkdir -p "$REF/$END"
    for f in $FIELDS_LIST; do cp "$of/$END/$f" "$REF/$END/"; done
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . "$@" > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
fail=0
c=$WORK/case
makeCase "$c" 0.5
if runCase "$c" -strict; then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/$END" "$REF/$END" "$TOL" $FIELDS_LIST || fail=1
else
    fail=1
fi
ctl=$WORK/control
makeCase "$ctl" 0.6
if runCase "$ctl"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$ctl/$END" "$REF/$END" "$TOL" $FIELDS_LIST > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (0.5*pOut -> 0.6*pOut) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (0.5*pOut -> 0.6*pOut): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "v2412 patch expressions validation: PASS" ||
    { echo "v2412 patch expressions validation: FAIL"; exit 1; }

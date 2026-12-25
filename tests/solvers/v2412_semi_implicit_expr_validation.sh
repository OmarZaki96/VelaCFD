#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's semiImplicitSource forms that OpenFOAM
# v1912, which CI installs, does not have: an explicit source given as an
# `exprField` expression (a cell selection by pos() and a `functions<scalar>`
# square wave called as fn:square(time())), an explicit source as a Function1
# of time (a table) and an implicit coefficient as a Function1, all inside the
# fvOptions of a scalarTransport function object of a compressible solver
# (rhoPimpleFoam; v1912 refuses fvOptions there). The results are compared
# with what OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/v2412SemiImplicitExpr (17 digits).
#
# The case: rhoPimpleFoam (laminar, perfect gas) in a 2-D 1 x 0.1 m channel
# (40 x 10 cells), 10 steps of 0.002 s. tracer, U, p, T and phi within 1e-9 of
# their largest reference value.
# Must-fail control: the square wave's scale 0.25 -> 0.3 must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_semi_implicit_expr_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_semi_implicit_expr_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_semi_implicit_expr_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412SemiImplicitExpr"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_SEMI_EXPR_TOL:-1e-9}
END=0.02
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

makeCase() {  # <dir> <square-wave scale>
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
      cat <<EOF
application rhoPimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime $END;
deltaT 0.002; writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    tracer
    {
        type scalarTransport;
        libs (solverFunctionObjects);
        writeControl writeTime;
        field tracer;
        schemesField tracer;
        D 1e-3;
        fvOptions
        {
            wave
            {
                type scalarSemiImplicitSource;
                volumeMode specific;
                selectionMode all;
                sources
                {
                    tracer
                    {
                        explicit
                        {
                            type exprField;
                            functions<scalar>
                            {
                                square { type square; scale $a; level 0.5; frequency 60; }
                            }
                            expression #{ (hypot(pos().x() - 0.3, pos().y() - 0.05) < 0.04) ? fn:square(time()) : 0 #};
                        }
                        implicit 0;
                    }
                }
            }
            ramp
            {
                type scalarSemiImplicitSource;
                volumeMode absolute;
                selectionMode points;
                points ((0.6 0.05 0.005));
                sources
                {
                    tracer
                    {
                        explicit table ((0 0) (0.02 2e-6));
                        implicit { type constant; value -1e-7; }
                    }
                }
            }
        }
    }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,h) Gauss linear;
    div(phi,K) Gauss linear;
    div(phi,tracer) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "rho.*" { solver diagonal; }
    "p|pFinal" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    "(U|h|tracer)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary thermophysicalProperties
      cat <<'EOF'
thermoType
{
    type hePsiThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; Hf 0; }
    transport { mu 1.8e-3; Pr 0.7; }
}
EOF
    } > "$c/constant/thermophysicalProperties"
    { header dictionary turbulenceProperties; echo "simulationType laminar;"; } \
        > "$c/constant/turbulenceProperties"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 1e5;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 1e5; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
    { header volScalarField T
      cat <<'EOF'
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    inlet { type fixedValue; value uniform 300; }
    outlet { type zeroGradient; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/T"
    { header volScalarField tracer
      cat <<'EOF'
dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type fixedValue; value uniform 0; }
    outlet { type zeroGradient; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/tracer"
}

FIELDS_LIST="tracer U p T phi"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    of=$WORK/of
    makeCase "$of" 0.25
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && rhoPimpleFoam > log.run 2>&1) ||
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
makeCase "$c" 0.25
if runCase "$c" -strict; then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/$END" "$REF/$END" "$TOL" $FIELDS_LIST || fail=1
else
    fail=1
fi
ctl=$WORK/control
makeCase "$ctl" 0.3
if runCase "$ctl"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$ctl/$END" "$REF/$END" "$TOL" $FIELDS_LIST > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (square scale 0.25 -> 0.3) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (square scale 0.25 -> 0.3): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "v2412 semiImplicitSource expressions validation: PASS" ||
    { echo "v2412 semiImplicitSource expressions validation: FAIL"; exit 1; }

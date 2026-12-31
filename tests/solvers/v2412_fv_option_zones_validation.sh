#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's `cellZones` list in an fvOption's cell selection, against
# stored output of OpenFOAM v2412 (tests/solvers/data/v2412FvOptionZones, 17
# digits). With selectionMode cellZone, v2412 uses the cellZones list when it
# is given and ignores cellZone; several zones select the sorted union of their
# cells. Vela used cellZone before, a silently different source.
#
# The case: laminar pimpleFoam in a 1 x 0.1 m channel of three blocks (zones
# z1, z2, z3; 30 x 10 cells), a vectorSemiImplicitSource on U with
# `cellZone z1; cellZones (z3 z2);`, 5 steps of 0.01 s. U and p within 1e-9
# of their largest reference value.
# Must-fail control: the same case without the cellZones line must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_fv_option_zones_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_fv_option_zones_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_fv_option_zones_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412FvOptionZones"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_FV_ZONES_TOL:-1e-9}
END=0.05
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

makeCase() {  # <dir> <cellZones line>
    local c=$1 zones=$2
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ((0 0 0) (0.3 0 0) (0.6 0 0) (1 0 0) (1 0.1 0) (0.6 0.1 0) (0.3 0.1 0) (0 0.1 0)
          (0 0 0.01) (0.3 0 0.01) (0.6 0 0.01) (1 0 0.01) (1 0.1 0.01) (0.6 0.1 0.01) (0.3 0.1 0.01) (0 0.1 0.01));
blocks
(
    hex (0 1 6 7 8 9 14 15) z1 (9 10 1) simpleGrading (1 1 1)
    hex (1 2 5 6 9 10 13 14) z2 (9 10 1) simpleGrading (1 1 1)
    hex (2 3 4 5 10 11 12 13) z3 (12 10 1) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((0 8 15 7)); }
    outlet { type patch; faces ((3 4 12 11)); }
    walls { type wall; faces ((0 1 9 8) (1 2 10 9) (2 3 11 10) (7 15 14 6) (6 14 13 5) (5 13 12 4)); }
    frontAndBack { type empty; faces ((0 7 6 1) (1 6 5 2) (2 5 4 3) (8 9 14 15) (9 10 13 14) (10 11 12 13)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.01;
writeControl timeStep; writeInterval 5; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    "(U|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary fvOptions
      cat <<EOF
source
{
    type vectorSemiImplicitSource;
    selectionMode cellZone;
    cellZone z1;
    $zones
    volumeMode specific;
    injectionRateSuSp { U ((5 1 0) -2); }
}
EOF
    } > "$c/constant/fvOptions"
    { header dictionary transportProperties; echo "transportModel Newtonian; nu 1e-03;"; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo "simulationType laminar;"; } \
        > "$c/constant/turbulenceProperties"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (0.5 0 0); }
    outlet { type zeroGradient; }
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
    outlet { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
}

FIELDS_LIST="U p"
ZONES="cellZones (z3 z2);"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" "$ZONES"
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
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
makeCase "$c" "$ZONES"
if runCase "$c" -strict; then
    grep -q "selecting cells using cellZones (z3 z2)" "$c/log.run" || { echo "cellZones not selected"; fail=1; }
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/$END" "$REF/$END" "$TOL" $FIELDS_LIST || fail=1
else
    fail=1
fi
ctl=$WORK/control
makeCase "$ctl" ""
if runCase "$ctl"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$ctl/$END" "$REF/$END" "$TOL" $FIELDS_LIST > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (no cellZones list) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (no cellZones list): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "v2412 fvOption cellZones validation: PASS" ||
    { echo "v2412 fvOption cellZones validation: FAIL"; exit 1; }

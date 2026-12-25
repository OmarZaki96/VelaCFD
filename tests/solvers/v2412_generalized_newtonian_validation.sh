#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's laminar model generalizedNewtonian
# (viscosityModel powerLaw: nu = max(nuMin, min(nuMax, nu sr^(n - 1))) with
# sr = sqrt(2)|symm(grad(U))|), which OpenFOAM v1912, which CI installs, does
# not have. The results are compared with what OpenFOAM v2412 computed for
# the same case, stored in tests/solvers/data/v2412GeneralizedNewtonian
# (17 digits).
#
# The case: simpleFoam in a 1 x 1 x 0.1 lid-driven cavity (24 x 24 x 1
# cells, the lid at 1 m/s), nu 0.01, powerLaw n 0.5, nuMin 1e-4, nuMax 1,
# 20 SIMPLE iterations. U, p and generalizedNewtonian:nu must agree within
# 1e-9 of their largest reference value (they agree to ~1e-13).
# Must-fail control: n 0.505 must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_generalized_newtonian_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_generalized_newtonian_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_generalized_newtonian_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412GeneralizedNewtonian"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_GN_TOL:-1e-9}
END=20
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

# The v2412 banner: Vela picks the v2412 forms from it.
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

makeCase() {  # dir n
    local c=$1 n=$2
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 24 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    lid { type wall; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable no;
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
    div(((nu*nuEff)*dev2(T(grad(U))))) Gauss linear;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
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
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; consistent no; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo "transportModel Newtonian; nu 0.01;"; } \
        > "$c/constant/transportProperties"
    { header dictionary momentumTransport
      cat <<EOF
simulationType laminar;
laminar
{
    model generalizedNewtonian;
    viscosityModel powerLaw;
    n $n;
    nuMin 1e-4;
    nuMax 1;
}
EOF
    } > "$c/constant/momentumTransport"
    cp "$c/constant/momentumTransport" "$c/constant/turbulenceProperties"
    sed -i 's/object momentumTransport;/object turbulenceProperties;/' "$c/constant/turbulenceProperties"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    lid { type fixedValue; value uniform (1 0 0); }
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
    lid { type zeroGradient; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
}

FIELDS_LIST="U p generalizedNewtonian:nu"
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 0.5
    rm -f "$of/constant/momentumTransport"
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $FIELDS_LIST; do cp "$of/$END/$f" "$REF/"; done
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    shift
    rm -f "$c/constant/momentumTransport"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . "$@" > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
fail=0
makeCase "$WORK/cavity" 0.5
runCase "$WORK/cavity" -strict || fail=1
if [ $fail = 0 ]; then
    echo "-- cavity"
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/cavity/$END" "$REF" "$TOL" $FIELDS_LIST || fail=1
fi
ctl=$WORK/cavity_control
makeCase "$ctl" 0.505
if runCase "$ctl"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$ctl/$END" "$REF" "$TOL" $FIELDS_LIST > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (n 0.5 -> 0.505) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (n 0.5 -> 0.505): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "v2412 generalizedNewtonian validation: PASS" ||
    { echo "v2412 generalizedNewtonian validation: FAIL"; exit 1; }

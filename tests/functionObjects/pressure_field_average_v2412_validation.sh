#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's pressure hydrostaticMode and fieldAverage restart options
# against stored output of OpenFOAM v2412
# (tests/functionObjects/data/pressureFieldAverageV2412, 17 digits). Vela
# ignored both before (an "unread keyword" notice), which gave other
# numbers. The case: laminar pisoFoam in a 20 x 20 lid-driven cavity, 6
# steps of 5 ms, writing every 2 steps, and:
#   pressureH  mode totalCoeff, hydrostaticMode subtract with an oblique g,
#              hRef, pRef, pInf, UInf, rhoInf (result total(p)-rgh_coeff)
#   pressureT  no mode, calcTotal yes (ESI's older switch)
#   averageP   p on time, periodicRestart with restartPeriod 0.0125
#   averageU   U on iterations with prime2Mean, restartOnOutput
# The fields of every write must agree within 1e-9 of their largest value
# (they agree to ~1e-15). Must-fail control: restartPeriod 0.0125 -> 0.0175
# must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/pressure_field_average_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "pressure_field_average_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: pressure_field_average_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/pressureFieldAverageV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FO_TOL:-1e-9}
TIMES="0.01 0.02 0.03"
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

turbField() {  # case name class dimensions value wall
    { header "$3" "$2"
      cat <<EOF
dimensions $4;
internalField uniform $5;
boundaryField
{
    "(movingWall|fixedWalls)" { $6 }
    frontAndBack { type empty; }
}
EOF
    } > "$1/0/$2"
}

makeCase() {  # dir restartPeriod
    local c=$1 period=$2
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF2'
scale 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF2
application pisoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 0.005;
writeControl timeStep; writeInterval 2; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    pressureH { type pressure; libs (fieldFunctionObjects); mode totalCoeff; hydrostaticMode subtract;
        g (2 -9.81 0); hRef 0.03; rho rhoInf; rhoInf 1.2; pRef 10; pInf 0.5; UInf (1 0 0); writeControl writeTime; }
    pressureT { type pressure; libs (fieldFunctionObjects); calcTotal yes; rho rhoInf; rhoInf 1.2; pRef 0;
        result pTot; writeControl writeTime; }
    averageP { type fieldAverage; libs (fieldFunctionObjects); writeControl writeTime;
        periodicRestart yes; restartPeriod $period; fields ( p { mean on; prime2Mean on; base time; } ); }
    averageU { type fieldAverage; libs (fieldFunctionObjects); writeControl writeTime; restartOnOutput yes;
        fields ( U { mean on; prime2Mean on; base iteration; } ); }
}
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF2
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo "transportModel Newtonian; nu 1e-03;"; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo "simulationType laminar;"; } \
        > "$c/constant/turbulenceProperties"
    { header volVectorField U
      cat <<'EOF2'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type fixedValue; value uniform (1 0 0); }
    fixedWalls { type noSlip; }
    frontAndBack { type empty; }
}
EOF2
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF2'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    "(movingWall|fixedWalls)" { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF2
    } > "$c/0/p"
}

FIELD_LIST="U p total(p)-rgh_coeff pTot pMean pPrime2Mean UMean UPrime2Mean"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 0.0125
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    for t in $TIMES; do mkdir -p "$REF/$t"; for f in $FIELD_LIST; do gzip -9 -n -c "$of/$t/$f" > "$REF/$t/$f.gz"; done; done
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
refDir=$WORK/ref
rm -rf "${refDir:?}"
for t in $TIMES; do mkdir -p "$refDir/$t"; for f in $FIELD_LIST; do gzip -dc "$REF/$t/$f.gz" > "$refDir/$t/$f"; done; done
compareAll() {  # case
    local ok=0
    for t in $TIMES; do
        echo "-- $t"
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$1/$t" "$refDir/$t" "$TOL" $FIELD_LIST || ok=1
    done
    return $ok
}
fail=0
c=$WORK/cavity
makeCase "$c" 0.0125
runCase "$c" || fail=1
if [ $fail = 0 ]; then
    grep -q "Restarting averaging" "$c/log.run" || { echo "no averaging restart in the log"; fail=1; }
    compareAll "$c" || fail=1
fi
ctl=$WORK/cavity_control
makeCase "$ctl" 0.0175
if runCase "$ctl"; then
    if compareAll "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (restartPeriod 0.0125 -> 0.0175) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (restartPeriod 0.0125 -> 0.0175): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "pressure/fieldAverage v2412 validation: PASS" ||
    { echo "pressure/fieldAverage v2412 validation: FAIL"; exit 1; }

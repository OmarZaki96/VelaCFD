#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's moving coneNozzleInjection: `position`
# and `direction` given as tables of the time since SOI (v2412's
# movingInjectorBox tutorial). OpenFOAM v1912, which CI installs, has only
# fixed injectors, so the parcels are compared with a reference that
# OpenFOAM v2412's kinematicParcelFoam computed for the same cases, stored in
# tests/lagrangian/data/movingInjectorV2412.
#
# v2412 facts: each parcel's position is the table's value at its injection
# time; the injector velocity (position(t) - position(t0))/(t - t0), with t0
# the previous parcel's time (kept when t = t0), is added to the parcel
# velocity; a direction table is normalised and gets new tangents (random
# vectors drawn per parcel) before the cone angle; t0 is written to the
# cloud's OutputProperties.
#
# Case: a 1 m cube (5 x 5 x 5 cells, walls) of still air (nu 1.5e-5,
# rhoInf 1.2), an uncoupled kinematic cloud (rho0 1000, sphere drag,
# gravity, rebounding walls), point injector 10 m/s in a 0-10 degree cone,
# 400 parcels per second for 0.5 s with uniform sizes 0.1-0.5 mm;
# 60 steps of 5 ms.
# Cases:
#   moving   position and direction tables
#   turning  fixed position, direction table
# Compared at 0.1 s and 0.3 s: parcel positions, U, d and age within 1e-9
# (relative), and the injector's t0.
# Must-fail control: moving with UMag 1% larger must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/moving_injector_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "moving_injector_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: moving_injector_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/movingInjectorV2412"
CLOUD="$HERE/compare_cloud.py"
TOL=${VELA_MI_TOL:-1e-9}
TIMES="0.1 0.3"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

POSITION_TABLE='table ( (0 (0.2 0.5 0.5)) (0.1 (0.5 0.8 0.5)) (0.2 (0.8 0.5 0.4)) (0.4 (0.5 0.3 0.6)) )'
DIRECTION_TABLE='table ( (0 (1 0 0)) (0.1 (0 -1 0)) (0.2 (-1 0.2 0)) (0.3 (0 1 1)) )'

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # dir position direction [UMag]
    local c=$1 pos=$2 dir=$3 umag=${4:-10}
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (5 5 5) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
application kinematicParcelFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.3; deltaT 0.005;
writeControl timeStep; writeInterval 20; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p|pFinal" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U|UFinal" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; printf 'transportModel Newtonian;\nnu 1.5e-05;\nrhoInf 1.2;\n'; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; printf 'simulationType laminar;\n'; } > "$c/constant/turbulenceProperties"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
        > "$c/constant/g"
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n'
      printf 'boundaryField { walls { type noSlip; } }\n'; } > "$c/0/U"
    { header volScalarField p
      printf 'dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n'
      printf 'boundaryField { walls { type zeroGradient; } }\n'; } > "$c/0/p"
    { header dictionary kinematicCloudProperties
      cat <<EOF
solution
{
    active true;
    coupled no;
    transient yes;
    cellValueSourceCorrection no;
    maxCo 0.3;
    interpolationSchemes { rho cell; U cell; muc cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 1000; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        nozzle
        {
            type coneNozzleInjection;
            SOI 0;
            massTotal 1;
            parcelBasisType fixed;
            nParticle 1;
            injectionMethod point;
            flowType constantVelocity;
            UMag $umag;
            outerDiameter 0.001;
            innerDiameter 0;
            duration 0.5;
            parcelsPerSecond 400;
            flowRateProfile constant 1;
            thetaInner constant 0;
            thetaOuter constant 10;
            position $pos;
            direction $dir;
            sizeDistribution { type uniform; uniformDistribution { minValue 1e-4; maxValue 5e-4; } }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; }
    stochasticCollisionModel none;
    surfaceFilmModel none;
}
cloudFunctions {}
EOF
    } > "$c/constant/kinematicCloudProperties"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
}

caseSpec() {  # name -> position and direction
    case $1 in
        moving) echo "$POSITION_TABLE|$DIRECTION_TABLE" ;;
        turning) echo "(0.5 0.5 0.5)|$DIRECTION_TABLE" ;;
    esac
}

t0Of() {  # case-time-dir
    sed -n 's/^ *t0 *\([^;]*\);.*/\1/p' "$1/uniform/lagrangian/kinematicCloud/kinematicCloudOutputProperties"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v kinematicParcelFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for name in moving turning; do
        IFS='|' read -r pos dir <<< "$(caseSpec $name)"
        c="$WORK/of_$name"
        rm -rf "${c:?}"
        makeCase "$c" "$pos" "$dir"
        (cd "$c" && kinematicParcelFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
        for t in $TIMES; do
            mkdir -p "$REF/$name/$t"
            for f in positions origId origProcId U d age; do
                cp "$c/$t/lagrangian/kinematicCloud/$f" "$REF/$name/$t/"
            done
            t0Of "$c/$t" > "$REF/$name/$t/t0"
        done
    done
    echo "== reference written: $REF"
    exit 0
fi

run() {  # dir
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-2} "$BUILD/vela" -strict > log.run 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.run"; exit 1; }
}

compareCase() {  # name dir
    local t ok=0
    for t in $TIMES; do
        python3 "$CLOUD" "$REF/$1/$t" "$2/$t/lagrangian/kinematicCloud" "$TOL" positions,U,d,age || ok=1
        if [ "$(t0Of "$2/$t")" != "$(cat "$REF/$1/$t/t0")" ]; then
            echo "t0 at $t: $(t0Of "$2/$t") (reference $(cat "$REF/$1/$t/t0"))"; ok=1
        fi
    done
    return $ok
}

fail=0
for name in moving turning; do
    IFS='|' read -r pos dir <<< "$(caseSpec $name)"
    c="$WORK/$name"
    rm -rf "${c:?}"
    makeCase "$c" "$pos" "$dir"
    run "$c"
    echo "== $name"
    if compareCase "$name" "$c"; then echo "$name: PASS"; else echo "$name: FAIL"; fail=1; fi
done

echo "== must-fail control: moving with UMag 1% larger"
c="$WORK/control"
rm -rf "${c:?}"
makeCase "$c" "$POSITION_TABLE" "$DIRECTION_TABLE" 10.1
run "$c"
if compareCase moving "$c" > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"; echo "control PASSED (must FAIL)"; fail=1
else
    echo "control FAILS as required"
fi

[ $fail = 0 ] && echo "moving_injector_v2412_validation: PASS" || { echo "moving_injector_v2412_validation: FAIL"; exit 1; }

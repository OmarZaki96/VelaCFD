#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of two OpenFOAM v2606 changes in kinematicParcelFoam that
# give different results from v2412 without any notice:
#   - the parcels' momentum source enters the gas momentum equation as
#     invRhoInf*parcels.SU(U) (v2412: parcels.SU(U, true), which changes
#     only its dimensions, so the source is rhoInf times larger);
#   - coneNozzleInjection with injectionMethod disc places a parcel at the
#     radius fraction sqrt(rnd) (v2412: rnd); the speed is read as Umag
#     (UMag still accepted).
# Vela follows the case's version (the controlDict banner). The reference
# was computed by OpenFOAM v2606's kinematicParcelFoam and is stored in
# tests/lagrangian/data/kinematicParcelV2606.
#
# Case: a 1 m cube (6 x 6 x 6 cells, walls) of still air (nu 1.5e-5,
# rhoInf 1.2), a coupled kinematic cloud (rho0 1000, sphere drag, gravity,
# semi-implicit U source, rebounding walls), one coneNozzleInjection at
# (0.3 0.5 0.5) along x at 10 m/s in a 0-10 degree cone, 400 parcels per
# second (nParticle 2000) for 0.5 s with uniform sizes 0.1-0.5 mm;
# 60 steps of 5 ms.
# Cases:
#   point  injectionMethod point (the source scale alone)
#   disc   injectionMethod disc, inner/outer diameters 0.05/0.2
# Compared at 0.1 s and 0.3 s: parcel positions, U, d and age within 1e-9
# (relative), the gas U within 1e-9 of its largest magnitude.
# Must-fail controls: each case read as a v2412 case (banner v2412, UMag)
# must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2606 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/kinematic_parcel_v2606_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "kinematic_parcel_v2606_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: kinematic_parcel_v2606_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/kinematicParcelV2606"
CLOUD="$HERE/compare_cloud.py"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_KP_TOL:-1e-9}
TIMES="0.1 0.3"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # class object [version]
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # dir method version(v2606|v2412)
    local c=$1 method=$2 ver=$3 umagKey=Umag
    [ "$ver" = v2412 ] && umagKey=UMag
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (6 6 6) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
EOF
    } > "$c/system/blockMeshDict"
    { printf '/*---------------------------------------------------------------------------*\\\n'
      printf '| =========                 |                                                 |\n'
      printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
      printf '|  \\\\    /   O peration     | Version:  %-38s|\n' "$ver"
      printf '\\*---------------------------------------------------------------------------*/\n'
      header dictionary controlDict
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
    coupled yes;
    transient yes;
    cellValueSourceCorrection no;
    maxCo 0.3;
    sourceTerms { schemes { U semiImplicit 1; } }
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
            nParticle 2000;
            injectionMethod $method;
            flowType constantVelocity;
            $umagKey 10;
            outerDiameter 0.2;
            innerDiameter 0.05;
            duration 0.5;
            parcelsPerSecond 400;
            flowRateProfile constant 1;
            thetaInner constant 0;
            thetaOuter constant 10;
            position (0.3 0.5 0.5);
            direction (1 0 0);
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

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v kinematicParcelFoam >/dev/null || { echo "OpenFOAM v2606 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for name in point disc; do
        c="$WORK/of_$name"
        rm -rf "${c:?}"
        makeCase "$c" $name v2606
        (cd "$c" && kinematicParcelFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
        for t in $TIMES; do
            mkdir -p "$REF/$name/$t/cloud"
            for f in positions origId origProcId U d age; do
                cp "$c/$t/lagrangian/kinematicCloud/$f" "$REF/$name/$t/cloud/"
            done
            cp "$c/$t/U" "$REF/$name/$t/"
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
        python3 "$CLOUD" "$REF/$1/$t/cloud" "$2/$t/lagrangian/kinematicCloud" "$TOL" positions,U,d,age || ok=1
        python3 "$FIELDS" "$2/$t" "$REF/$1/$t" "$TOL" U || ok=1
    done
    return $ok
}

fail=0
for name in point disc; do
    c="$WORK/$name"
    rm -rf "${c:?}"
    makeCase "$c" $name v2606
    run "$c"
    echo "== $name"
    if compareCase $name "$c"; then echo "$name: PASS"; else echo "$name: FAIL"; fail=1; fi
done

for name in point disc; do
    echo "== must-fail control: $name read as a v2412 case"
    c="$WORK/control-$name"
    rm -rf "${c:?}"
    makeCase "$c" $name v2412
    run "$c"
    if compareCase $name "$c" > "$c/compare.log" 2>&1; then
        cat "$c/compare.log"; echo "control $name PASSED (must FAIL)"; fail=1
    else
        echo "control $name FAILS as required"
    fi
done

[ $fail = 0 ] && echo "kinematic_parcel_v2606_validation: PASS" || { echo "kinematic_parcel_v2606_validation: FAIL"; exit 1; }

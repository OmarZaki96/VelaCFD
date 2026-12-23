#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's TomiyamaDrag particle force, the
# FreezeParticles cloud function and kinematicParcelFoam's PIMPLE
# `solvePrimaryRegion no` (the setup of v2412's particleDrag tutorial: a
# bubble's drag at rest in still water). OpenFOAM v1912, which CI installs,
# has none of them, so the parcels are compared with a reference that
# OpenFOAM v2412's kinematicParcelFoam computed for the same cases, stored in
# tests/lagrangian/data/particleDragV2412.
#
# Case: a 0.1 x 0.1 x 0.01 m box (4 x 4 x 1 cells, walls) of still water
# (rhoInf 1000, nu 1e-6) that is not solved (solvePrimaryRegion no); one
# parcel of density 1.2 injected at rest at t = 0, gravity (0 -9.81 0),
# TomiyamaDrag (sigma 0.07), U interpolated cellPoint; 100 steps of 1 ms.
# Cases (contamination, diameter):
#   pure4    pure, 4 mm     (the Eotvos limit decides)
#   pure03   pure, 0.3 mm   (min(16 f, 48))
#   slight12 slight, 1.2 mm
#   full30   full, 30 mm
#   rising   slight, 2 mm, without FreezeParticles (the bubble moves)
# With FreezeParticles the parcel is tracked in its injection step only and
# then stays put while its velocity relaxes. Compared at 0.02 s and 0.1 s:
# the parcels' positions, U, d and age within 1e-10 (relative).
# Must-fail control: pure4 with sigma 1% larger must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/particle_drag_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "particle_drag_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: particle_drag_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/particleDragV2412"
CLOUD="$HERE/compare_cloud.py"
TOL=${VELA_PD_TOL:-1e-10}
CASES="pure4:pure:0.004:1 pure03:pure:0.0003:1 slight12:slight:0.0012:1 full30:full:0.03:1 rising:slight:0.002:0"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # dir contamination diameter freeze [sigma]
    local c=$1 cont=$2 d=$3 freeze=$4 sigma=${5:-0.07}
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices ((0 0 0) (10 0 0) (10 10 0) (0 10 0) (0 0 1) (10 0 1) (10 10 1) (0 10 1));
blocks (hex (0 1 2 3 4 5 6 7) (4 4 1) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
application kinematicParcelFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 0.1;
deltaT 0.001;
writeControl timeStep;
writeInterval 20;
purgeWrite 0;
writeFormat ascii;
writePrecision 17;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-5; relTol 0.1; }
    UFinal { $U; relTol 0; }
    p { solver PCG; preconditioner DIC; tolerance 1e-6; relTol 0.1; }
    pFinal { $p; relTol 0; }
}
PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; pRefCell 0; pRefValue 0; solvePrimaryRegion no; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; printf 'transportModel Newtonian;\nnu 1e-06;\nrhoInf 1000;\n'; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; printf 'simulationType laminar;\n'; } > "$c/constant/turbulenceProperties"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
        > "$c/constant/g"
    { header vectorField parcelPositions; printf '(\n(0.05 0.03 0.005)\n)\n'; } > "$c/constant/parcelPositions"
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n'
      printf 'boundaryField { walls { type noSlip; } }\n'; } > "$c/0/U"
    { header volScalarField p
      printf 'dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n'
      printf 'boundaryField { walls { type zeroGradient; } }\n'; } > "$c/0/p"
    local fns='cloudFunctions {}'
    [ "$freeze" = 1 ] && fns='cloudFunctions { freeze { type FreezeParticles; } }'
    { header dictionary kinematicCloudProperties
      cat <<EOF
solution
{
    active true;
    coupled no;
    transient yes;
    cellValueSourceCorrection no;
    maxCo 0.3;
    sourceTerms { schemes { U semiImplicit 1; } }
    interpolationSchemes { rho cell; U cellPoint; muc cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 1.2; }
subModels
{
    particleForces
    {
        gravity;
        TomiyamaDrag { sigma $sigma; contamination $cont; }
    }
    injectionModels
    {
        model1
        {
            type manualInjection;
            massTotal 1;
            parcelBasisType fixed;
            nParticle 1;
            SOI 0;
            positionsFile "parcelPositions";
            U0 (0 0 0);
            sizeDistribution { type fixedValue; fixedValueDistribution { value $d; } }
        }
    }
    dispersionModel none;
    patchInteractionModel none;
    stochasticCollisionModel none;
    surfaceFilmModel none;
}
$fns
EOF
    } > "$c/constant/kinematicCloudProperties"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v kinematicParcelFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for spec in $CASES; do
        IFS=: read -r name cont d freeze <<< "$spec"
        c="$WORK/of_$name"
        rm -rf "${c:?}"
        makeCase "$c" "$cont" "$d" "$freeze"
        (cd "$c" && kinematicParcelFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
        for t in 0.02 0.1; do
            mkdir -p "$REF/$name/$t"
            for f in positions origId U d age active; do
                cp "$c/$t/lagrangian/kinematicCloud/$f" "$REF/$name/$t/"
            done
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
    for t in 0.02 0.1; do
        python3 "$CLOUD" "$REF/$1/$t" "$2/$t/lagrangian/kinematicCloud" "$TOL" positions,U,d,age || ok=1
    done
    return $ok
}

fail=0
for spec in $CASES; do
    IFS=: read -r name cont d freeze <<< "$spec"
    c="$WORK/$name"
    rm -rf "${c:?}"
    makeCase "$c" "$cont" "$d" "$freeze"
    run "$c"
    echo "== $name ($cont, d $d, FreezeParticles $freeze)"
    if compareCase "$name" "$c"; then echo "$name: PASS"; else echo "$name: FAIL"; fail=1; fi
done

echo "== must-fail control: pure4 with sigma 1% larger"
c="$WORK/control"
rm -rf "${c:?}"
makeCase "$c" pure 0.004 1 0.0707
run "$c"
if compareCase pure4 "$c" > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"; echo "control PASSED (must FAIL)"; fail=1
else
    echo "control FAILS as required"
fi

[ $fail = 0 ] && echo "particle_drag_v2412_validation: PASS" || { echo "particle_drag_v2412_validation: FAIL"; exit 1; }

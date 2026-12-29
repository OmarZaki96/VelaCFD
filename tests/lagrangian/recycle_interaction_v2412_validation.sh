#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's multiInteraction and recycleInteraction
# patch interaction models (the setup of v2412's recycleParticles tutorial,
# on a kinematic cloud). OpenFOAM v1912, which CI installs, has neither, so
# the results are compared with a reference that OpenFOAM v2412's
# icoUncoupledKinematicParcelFoam computed for the same cases, stored in
# tests/lagrangian/data/recycleInteractionV2412.
#
# Case: a 0.2 x 0.05 x 0.01 m channel (two blocks of 8 x 2 x 1 cells, one
# above the other) in a fixed carrier flow U = (1 0.15 0); patches inletLow,
# inletHigh (x = 0), outletLow, outletHigh (x = 0.2) and walls. Eight
# parcels (rho 1000, d 0.3 mm, sphereDrag, gravity) start at rest at t = 0;
# recyclePatches ((outletLow inletHigh) (outletHigh inletLow)) with
# recycleFraction 0.8, so parcels leaving through either outlet come back
# at a random point of the other inlet with the carrier velocity of their
# cell, several times over 1 s. Cases:
#   recycleFirst  multiInteraction (recycleInteraction, standardWallInteraction rebound)
#   wallFirst     multiInteraction (standardWallInteraction rebound e 0.9 mu 0.1,
#                 recycleInteraction), oneInteractionOnly yes
# Compared at 0.25, 0.5 and 1 s: the parcels' positions, U, d, age,
# nParticle and origId within 1e-10 (relative), every step's interaction
# report in the log, and the OutputProperties' patchInteractionModel block
# (1e-12). Restart: recycleFirst continued from 0.5 s (the counters come
# from the OutputProperties; the random numbers restart, as in OpenFOAM),
# compared at 1 s with OpenFOAM's restart.
# recycleFirst on 2 processors (inlets on one, outlets on the other),
# reconstructed, against v2412's own 2-processor run.
# Must-fail control: recycleFirst with recycleFraction 0.81 must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/recycle_interaction_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "recycle_interaction_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: recycle_interaction_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/recycleInteractionV2412"
CLOUD="$HERE/compare_cloud.py"
TOL=${VELA_RI_TOL:-1e-10}
CASES="recycleFirst wallFirst"
TIMES="0.25 0.5 1"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # dir order [recycleFraction]
    local c=$1 order=$2 frac=${3:-0.8}
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices
(
    (0 0 0) (20 0 0) (20 2.5 0) (0 2.5 0) (0 0 1) (20 0 1) (20 2.5 1) (0 2.5 1)
    (20 5 0) (0 5 0) (20 5 1) (0 5 1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (8 2 1) simpleGrading (1 1 1)
    hex (3 2 8 9 7 6 10 11) (8 2 1) simpleGrading (1 1 1)
);
boundary
(
    inletLow { type patch; faces ((0 4 7 3)); }
    inletHigh { type patch; faces ((3 7 11 9)); }
    outletLow { type patch; faces ((1 2 6 5)); }
    outletHigh { type patch; faces ((2 8 10 6)); }
    walls { type wall; faces ((0 1 5 4) (9 11 10 8) (0 3 2 1) (3 9 8 2) (4 5 6 7) (7 6 10 11)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
application icoUncoupledKinematicParcelFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 1;
deltaT 0.005;
writeControl timeStep;
writeInterval 50;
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
divSchemes { default none; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; printf 'solvers {}\n'; } > "$c/system/fvSolution"
    { header dictionary transportProperties; printf 'transportModel Newtonian;\nnu 1e-05;\nrhoInf 1.2;\n'; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; printf 'simulationType laminar;\n'; } > "$c/constant/turbulenceProperties"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
        > "$c/constant/g"
    { header vectorField parcelPositions
      printf '(\n(0.012 0.004 0.005)\n(0.031 0.017 0.004)\n(0.055 0.029 0.006)\n(0.074 0.041 0.005)\n'
      printf '(0.102 0.008 0.003)\n(0.133 0.022 0.007)\n(0.161 0.036 0.005)\n(0.188 0.046 0.004)\n)\n'; } \
        > "$c/constant/parcelPositions"
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (1 0.15 0);\n'
      printf 'boundaryField { ".*" { type zeroGradient; } }\n'; } > "$c/0/U"
    local recycle wall models
    recycle="recycleModel
        {
            patchInteractionModel recycleInteraction;
            recycleInteractionCoeffs
            {
                recyclePatches ((outletLow inletHigh) (outletHigh inletLow));
                recycleFraction $frac;
            }
        }"
    if [ "$order" = wallFirst ]; then
        wall="wallModel
        {
            patchInteractionModel standardWallInteraction;
            standardWallInteractionCoeffs { type rebound; e 0.9; mu 0.1; }
        }"
        models="oneInteractionOnly yes;
        $wall
        $recycle"
    else
        wall="wallModel
        {
            patchInteractionModel standardWallInteraction;
            standardWallInteractionCoeffs { type rebound; }
            writeToFile yes;
        }"
        models="oneInteractionOnly no;
        $recycle
        $wall"
    fi
    { header dictionary kinematicCloudProperties
      cat <<EOF
solution
{
    active true;
    coupled no;
    transient yes;
    cellValueSourceCorrection no;
    maxCo 0.3;
    interpolationSchemes { rho.air cell; U.air cellPoint; mu.air cell; rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 1000; }
subModels
{
    particleForces { sphereDrag; gravity; }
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
            sizeDistribution { type fixedValue; fixedValueDistribution { value 0.0003; } }
        }
    }
    dispersionModel none;
    patchInteractionModel multiInteraction;
    multiInteractionCoeffs
    {
        $models
    }
    stochasticCollisionModel none;
    collisionModel none;
    surfaceFilmModel none;
}
cloudFunctions {}
EOF
    } > "$c/constant/kinematicCloudProperties"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
}

# The interaction report of every step (from the first time step on): the
# MultiInteraction's and its sub-models' lines.
report() {  # log
    sed -n '/^Time = /,$p' "$1" | grep -E "Patch interaction model|Parcel fate|- escape|- stick|- removed|- injected"
}

# OutputProperties: the patchInteractionModel block.
props() {  # case time
    sed -n '/^patchInteractionModel/,/^}/p' "$1/$2/uniform/lagrangian/kinematicCloud/kinematicCloudOutputProperties"
}

decomposeDict() {  # dir: 2 processors split in x
    { header dictionary decomposeParDict
      printf 'numberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n'
    } > "$1/system/decomposeParDict"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v icoUncoupledKinematicParcelFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for name in $CASES; do
        c="$WORK/of_$name"
        rm -rf "${c:?}"
        makeCase "$c" "$name"
        (cd "$c" && icoUncoupledKinematicParcelFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
        mkdir -p "$REF/$name"
        report "$c/log.run" > "$REF/$name/report.txt"
        for t in $TIMES; do
            mkdir -p "$REF/$name/$t"
            for f in positions origId U d age nParticle; do
                cp "$c/$t/lagrangian/kinematicCloud/$f" "$REF/$name/$t/"
            done
            props "$c" "$t" > "$REF/$name/$t/patchInteractionModel"
        done
    done
    c="$WORK/of_restart"
    rm -rf "${c:?}"
    cp -r "$WORK/of_recycleFirst" "$c"
    rm -rf "${c:?}/0.75" "${c:?}/1"
    sed -i 's/^startFrom .*/startFrom latestTime;/' "$c/system/controlDict"
    (cd "$c" && icoUncoupledKinematicParcelFoam > log.restart 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
    mkdir -p "$REF/restart/1"
    for f in positions origId U d age nParticle; do cp "$c/1/lagrangian/kinematicCloud/$f" "$REF/restart/1/"; done
    props "$c" 1 > "$REF/restart/1/patchInteractionModel"
    # recycleFirst on 2 processors (the outlets on the second, the inlets on
    # the first: every recycled parcel changes processor), reconstructed.
    c="$WORK/of_parallel"
    rm -rf "${c:?}"
    makeCase "$c" recycleFirst
    decomposeDict "$c"
    (cd "$c" && decomposePar > log.decomposePar 2>&1 &&
        mpirun --oversubscribe -np 2 icoUncoupledKinematicParcelFoam -parallel > log.run 2>&1 &&
        reconstructPar > log.reconstructPar 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
    mkdir -p "$REF/parallel"
    report "$c/log.run" > "$REF/parallel/report.txt"
    for t in $TIMES; do
        mkdir -p "$REF/parallel/$t"
        for f in positions origId U d age nParticle; do cp "$c/$t/lagrangian/kinematicCloud/$f" "$REF/parallel/$t/"; done
        props "$c" "$t" > "$REF/parallel/$t/patchInteractionModel"
    done
    echo "== reference written: $REF"
    exit 0
fi

run() {  # dir
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-2} "$BUILD/vela" -strict > log.run 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.run"; exit 1; }
}

# Numbers within a relative tolerance, everything else identical.
sameText() {  # ref other tol
    python3 - "$1" "$2" "$3" <<'EOF'
import re, sys
a, b = (open(p).read().split() for p in sys.argv[1:3])
tol = float(sys.argv[3])
num = re.compile(r'^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?[,;]?$')
if len(a) != len(b):
    print("  token counts differ: %d vs %d" % (len(a), len(b))); sys.exit(1)
worst = 0.0
for x, y in zip(a, b):
    if num.match(x) and num.match(y):
        fx, fy = float(x.rstrip(',;')), float(y.rstrip(',;'))
        worst = max(worst, abs(fx - fy) / max(abs(fx), abs(fy), 1e-300))
    elif x != y:
        print("  differs: %r vs %r" % (x, y)); sys.exit(1)
print("  worst relative difference %.3g" % worst)
sys.exit(0 if worst <= tol else 1)
EOF
}

compareCase() {  # name dir
    local t ok=0
    echo "-- interaction report (every step)"
    report "$2/log.run" > "$2/report.log"
    sameText "$REF/$1/report.txt" "$2/report.log" 1e-12 || ok=1
    for t in $TIMES; do
        python3 "$CLOUD" "$REF/$1/$t" "$2/$t/lagrangian/kinematicCloud" "$TOL" positions,U,d,age,nParticle,origId || ok=1
        echo "-- OutputProperties patchInteractionModel at $t"
        props "$2" "$t" > "$2/props_$t"
        sameText "$REF/$1/$t/patchInteractionModel" "$2/props_$t" 1e-12 || ok=1
    done
    return $ok
}

fail=0
for name in $CASES; do
    c="$WORK/$name"
    rm -rf "${c:?}"
    makeCase "$c" "$name"
    run "$c"
    echo "== $name"
    if compareCase "$name" "$c"; then echo "$name: PASS"; else echo "$name: FAIL"; fail=1; fi
done

echo "== restart of recycleFirst from 0.5 s"
c="$WORK/restart"
rm -rf "${c:?}"
cp -r "$WORK/recycleFirst" "$c"
rm -rf "${c:?}/0.75" "${c:?}/1"
sed -i 's/^startFrom .*/startFrom latestTime;/' "$c/system/controlDict"
run "$c"
ok=0
python3 "$CLOUD" "$REF/restart/1" "$c/1/lagrangian/kinematicCloud" "$TOL" positions,U,d,age,nParticle,origId || ok=1
props "$c" 1 > "$c/props_1"
sameText "$REF/restart/1/patchInteractionModel" "$c/props_1" 1e-12 || ok=1
if [ $ok = 0 ]; then echo "restart: PASS"; else echo "restart: FAIL"; fail=1; fi

MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
if command -v mpirun > /dev/null; then
    echo "== recycleFirst on 2 processors (every recycled parcel changes processor)"
    c="$WORK/parallel"
    rm -rf "${c:?}"
    makeCase "$c" recycleFirst
    decomposeDict "$c"
    (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.run 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; exit 1; }
    if compareCase parallel "$c"; then echo "parallel: PASS"; else echo "parallel: FAIL"; fail=1; fi
else
    echo "== recycleFirst on 2 processors: skipped (no mpirun)"
fi

echo "== must-fail control: recycleFirst with recycleFraction 0.81"
c="$WORK/control"
rm -rf "${c:?}"
makeCase "$c" recycleFirst 0.81
run "$c"
if compareCase recycleFirst "$c" > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"; echo "control PASSED (must FAIL)"; fail=1
else
    echo "control FAILS as required"
fi

[ $fail = 0 ] && echo "recycle_interaction_v2412_validation: PASS" || { echo "recycle_interaction_v2412_validation: FAIL"; exit 1; }

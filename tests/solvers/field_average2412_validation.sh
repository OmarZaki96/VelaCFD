#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 windowed fieldAverage (a case with
# a v2412 banner): windowType exact on a time base (the stored fields
# inside the window, useNamePrefix, windowName) and on an iteration base,
# and windowType approximate (beta = dt/window once the averaging time
# exceeds the window) with prime2Mean. OpenFOAM v1912, which CI installs,
# has no exact windows, so the averages are compared with what OpenFOAM
# v2412 computed for the same case, stored in
# tests/solvers/data/fieldAverage2412 (17 digits).
#
# Case: the les2412 duct (10 x 8 x 6 cells), laminar pimpleFoam, 5 steps
# of 0.005 s; windows of 0.01 s (exact, time), 2 (exact, iteration),
# 0.006 s (approximate, time) and 1 (approximate, iteration). The means at
# the last step must agree within 1e-8 of their largest reference value.
# Must-fail control: the exact time window run as approximate.
#
# Restart: the exact case continued from 0.025 s to 0.05 s
# (restartOnRestart off, the default): the approximate windows and plain
# averages continue from the totalIter/totalTime of functionObjectProperties
# and the means saved at 0.025 s, the exact windows (allowRestart no) start
# again. Must-fail control: the same restart without the saved
# functionObjectProperties (every average starts again).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/field_average2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "field_average2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: field_average2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/fieldAverage2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
T=0.025
T2=0.05
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {
    cat <<EOB
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  $1                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOB
}

header() {
    banner "$VER"
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# variant name: the window type of the first average.
variant() {
    TP='simulationType laminar;'
    case $1 in
        exact) W1=exact ;;
        approx) W1=approximate ;;
    esac
    VARS='fa1:UMean_w1 pMean_it UMean_a UPrime2Mean_a pMean pPrime2Mean'
}
VARIANTS="exact"

# makeCase dir variant version
makeCase() {
    local c=$1
    VER=$3
    variant "$2"
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary controlDict
      echo "application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime $T; deltaT 0.005;"
      echo 'writeControl timeStep; writeInterval 5; writeFormat ascii; writePrecision 17; writeCompression off;'
      echo 'timeFormat general; timePrecision 6; runTimeModifiable false;'
      cat <<EOF
functions {
 fa1 { type fieldAverage; libs (fieldFunctionObjects); useNamePrefix true; writeControl writeTime;
   fields ( U { mean on; prime2Mean off; base time; windowType $W1; window 0.01; windowName w1; allowRestart no; } ); }
 fa2 { type fieldAverage; libs (fieldFunctionObjects); writeControl writeTime;
   fields ( p { mean on; prime2Mean off; base iteration; windowType exact; window 2; windowName it; allowRestart no; } ); }
 fa3 { type fieldAverage; libs (fieldFunctionObjects); writeControl writeTime;
   fields ( U { mean on; prime2Mean on; base time; windowType approximate; window 0.006; windowName a; } ); }
 fa4 { type fieldAverage; libs (fieldFunctionObjects); writeControl writeTime;
   fields ( p { mean on; prime2Mean on; base iteration; windowType approximate; window 1; } ); }
}
EOF
      } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (1 0 0) (1 0.5 0) (0 0.5 0) (0 0 0.4) (1 0 0.4) (1 0.5 0.4) (0 0.5 0.4));
blocks (hex (0 1 2 3 4 5 6 7) (10 8 6) simpleGrading (1 ((0.5 0.5 3) (0.5 0.5 0.333)) 1.5));
edges ();
boundary ( inlet { type patch; faces ((0 4 7 3)); } outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); } SIDES );
EOD
    } > "$c/system/blockMeshDict"
    sed -i 's/SIDES/sides { type wall; faces ((0 3 2 1) (4 5 6 7)); }/' "$c/system/blockMeshDict"
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default backward; } gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div(phi,nuTilda) Gauss limitedLinear 1;
 div(phi,k) Gauss limitedLinear 1; div(phi,omega) Gauss limitedLinear 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; }
snGradSchemes { default corrected; } wallDist { method meshWave; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers { "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; } "(p|pcorr)Final" { $p; }
 "(U|nuTilda|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
 "(U|nuTilda|k|omega)Final" { $U; } }
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOD
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo "$TP"; } > "$c/constant/turbulenceProperties"
    wall() { echo "  walls { type $1; $2 } sides { type $1; $2 }"; }
    { header volVectorField U; echo 'dimensions [0 1 -1 0 0 0 0];'; echo 'internalField nonuniform List<vector> 480 ('
      python3 -c "
import math
for k in range(6):
  for j in range(8):
    for i in range(10):
      x=(i+.5)/10; y=(j+.5)/8; z=(k+.5)/6
      print('(%r %r %r)'%(1+0.3*math.sin(5*y+2*z), 0.2*math.sin(3*z+x), 0.25*math.cos(4*y+3*x)))"
      echo ');'
      echo 'boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }'
      wall noSlip; echo '}'; } > "$c/0/U"
    { header volScalarField p; echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }'
      wall zeroGradient; echo '}'; } > "$c/0/p"
}

# restartCase from to: a copy of the finished case continued to T2.
restartCase() {
    rm -rf "$2"
    cp -r "$1" "$2"
    rm -rf "$2"/log.*
    sed -i "s/endTime $T;/endTime $T2;/; s/startFrom startTime;/startFrom latestTime;/" "$2/system/controlDict"
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "$REF"
    for v in $VARIANTS; do
        makeCase "$WORK/ref_$v" "$v" v2412
        (cd "$WORK/ref_$v" && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.pimpleFoam 2>&1) ||
            { tail -30 "$WORK/ref_$v/log.pimpleFoam"; exit 1; }
        mkdir -p "$REF/$v"
        for f in $VARS; do gzip -9n -c "$WORK/ref_$v/$T/$f" > "$REF/$v/${f//:/_}.gz"; done
    done
    restartCase "$WORK/ref_exact" "$WORK/ref_restart"
    (cd "$WORK/ref_restart" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref_restart/log.pimpleFoam"; exit 1; }
    mkdir -p "$REF/restart"
    for f in $VARS; do gzip -9n -c "$WORK/ref_restart/$T2/$f" > "$REF/restart/${f//:/_}.gz"; done
    echo "reference written to $REF"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# run dir variant version: Vela on the case.
run() {
    makeCase "$WORK/$1" "$2" "$3"
    (cd "$WORK/$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$WORK/$1/log.blockMesh"; exit 1; }
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare dir variant [time]: the last step within TOL (VARS of the
# variant; the restart reference is of the exact variant's fields).
compare() {
    variant "${2/restart/exact}"
    mkdir -p "$WORK/ref/$2"
    local f
    for f in $VARS; do gunzip -c "$REF/$2/${f//:/_}.gz" > "$WORK/ref/$2/$f"; done
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/$1/${3:-$T}" "$WORK/ref/$2" "$TOL" $VARS
}

for v in $VARIANTS; do
    run "$v" "$v" v2412
    echo "== $v, v2412 banner (must PASS)"
    compare "$v" "$v" || { echo "FAIL: les2412 ($v)"; exit 1; }
done
# restart from to: Vela continuing a finished case to T2.
restart() {
    restartCase "$WORK/$1" "$WORK/$2"
    (cd "$WORK/$2" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$2/log.vela"; exit 1; }
}
restart exact restart
echo "== restart of the exact case to $T2 (must PASS)"
grep -qx "        U: iters = 5 time = 0.025000000000000001" "$WORK/restart/log.vela" || { echo "FAIL: no restart log line"; exit 1; }
compare restart restart "$T2" || { echo "FAIL: les2412 restart"; exit 1; }
cp -r "$WORK/exact" "$WORK/exact_noprops"
rm -rf "$WORK/exact_noprops/$T/uniform/functionObjects"
restart exact_noprops restart_noprops
echo "== the restart without the saved averaging state (must FAIL)"
if compare restart_noprops restart "$T2"; then
    echo "FAIL: the must-fail control (restart without functionObjectProperties) passed"
    exit 1
fi
run approx approx v2412
echo "== the exact time window run as approximate (must FAIL)"
if compare approx exact; then
    echo "FAIL: the must-fail control (approximate window) passed"
    exit 1
fi
echo "PASS: fieldAverage2412 (and its must-fail control failed as it should)"

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's isothermalFilm solver module against
# stored OpenFOAM 13 results. A water film (liquid H2O heRhoThermo, the wall
# side at 330 K) on a panel meshed one cell thick: a filmWall patch with a
# gravitational filmContactAngle, a fixed-thickness inlet on part of the top
# edge, noSlip sides, the film surface side empty; adjustable time steps
# (maxCo 0.2) for 0.04 s.
#   panel   gravity along the panel (no film-normal gravity);
#   incline gravity with a component into the wall, which brings in the
#           hydrostatic film pressure (pbByAlpha terms of the alpha corrector);
#   lsq     the incline case with `default leastSquares` gradients (the
#           film's stress and contact-line gradients take the case's
#           scheme; only filmGauss adds the film patches' terms);
#   ncorr   the incline case with nCorrectors 2 (OpenFOAM 13 interpolates
#           alpha again in every corrector).
# Vela and OpenFOAM 13 agree to 1e-14 here (a film front can amplify
# round-off over many steps: 1e-9 after 0.1 s in a rivuletPanel-like case),
# tolerance 1e-9. Must-fail controls: thetaAdv 90 -> 91 degrees (the contact-line
# force; the gravitational model saturates at thetaAdv or thetaRec wherever
# the front faces up or down the panel).
# Decomposed cases (mpirun -parallel; MPIRUN overrides the launcher): panel
# on 2 processors (2 1 1) and incline on 4 (2 2 1), against the same stored
# serial results (OpenFOAM 13's own decomposed runs agree with its serial
# ones to 1e-14 here): the film's face loops cross the processor faces, and
# the contact line takes a processor neighbour's thickness as OpenFOAM 13's
# patchNeighbourField does.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_isothermal_film_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_isothermal_film_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_isothermal_film_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationIsothermalFilm"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FILM_TOL:-1e-9}
CASES=${VELA_FILM_CASES:-panel incline lsq ncorr}
# name:case:processors:simple n
PAR_CASES=${VELA_FILM_PAR_CASES-panel:2:2_1_1 incline:4:2_2_1}
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
END=0.04
NAMES="delta alpha U phi alphaRhoPhi"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '    surface { type empty; }\n}\n'
    } > "$f"
}

setUp() {  # dir case [thetaAdv]
    local c=$1 k=$2 thetaAdv=${3:-90} g="(0 -9.81 0)" grad="filmGauss linear"
    local ncorr=1
    if [ "$k" = incline ] || [ "$k" = lsq ] || [ "$k" = ncorr ]; then g="(0 -8.5 -4.905)"; fi
    if [ "$k" = ncorr ]; then ncorr=2; fi
    if [ "$k" = lsq ]; then grad=leastSquares; fi
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    # x: side strip, inlet span, side strip; y: down the panel; z: the film
    # cell, wall at z = 0.
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices
(
    (0 0 0) (0.1 0 0) (0.4 0 0) (0.5 0 0)
    (0 0.6 0) (0.1 0.6 0) (0.4 0.6 0) (0.5 0.6 0)
    (0 0 0.005) (0.1 0 0.005) (0.4 0 0.005) (0.5 0 0.005)
    (0 0.6 0.005) (0.1 0.6 0.005) (0.4 0.6 0.005) (0.5 0.6 0.005)
);
blocks
(
    hex (0 1 5 4 8 9 13 12) (4 20 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) (12 20 1) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) (4 20 1) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((5 6 14 13)); }
    outlet { type patch; faces ((0 8 9 1) (1 9 10 2) (2 10 11 3)); }
    sides { type patch; faces ((4 5 13 12) (6 7 15 14) (0 4 12 8) (3 11 15 7)); }
    wall { type filmWall; faces ((0 1 5 4) (1 2 6 5) (2 3 7 6)); }
    surface { type empty; faces ((8 12 13 9) (9 13 14 10) (10 14 15 11)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    field "$c/0/delta" volScalarField "[0 1 0 0 0 0 0]" "uniform 0" \
        "inlet { type fixedValue; value uniform 8e-4; }" \
        "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" \
        "wall { type filmContactAngle; contactAngle { type gravitational; theta0 70; thetaAdv $thetaAdv; thetaRec 50; gTheta 0.1; } value uniform 0; }"
    field "$c/0/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" \
        "inlet { type fixedValue; value uniform (0 -0.06 0); }" \
        "outlet { type zeroGradient; }" \
        "sides { type noSlip; }" \
        "wall { type noSlip; }"
    field "$c/0/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "inlet { type zeroGradient; }" "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" "wall { type zeroGradient; }"
    field "$c/0/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" \
        "inlet { type fixedValue; value uniform 300; }" "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" "wall { type fixedValue; value uniform 330; }"
    { header uniformDimensionedVectorField g
      printf 'dimensions [0 1 -2 0 0 0 0];\nvalue %s;\n' "$g"
    } > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture pureMixture; properties liquid; energy sensibleInternalEnergy;
}
mixture { H2O; }
sigma { type constant; sigma 0.07; }
deltaWet 1e-8;
EOF2
    } > "$c/constant/physicalProperties"
    { header dictionary fvSchemes
      cat <<EOF2
ddtSchemes { default Euler; }
gradSchemes { default $grad; }
divSchemes { default none; div(phid,alpha) Gauss upwind; div(alphaRhoPhi,U) Gauss upwind; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF2
solvers
{
    "alpha.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors $ncorr; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/fvSolution"
    { header dictionary controlDict
      cat <<EOF2
solver isothermalFilm;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-4;
writeControl adjustableRunTime; writeInterval $END; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false;
adjustTimeStep yes; maxCo 0.2; maxDeltaT 5e-3;
EOF2
    } > "$c/system/controlDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for k in $CASES; do
        rm -rf "${REF:?}/$k"; mkdir -p "$REF/$k"
        setUp "$WORK/ref-$k" "$k"
        (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { tail -20 "$WORK/ref-$k/log.foamRun"; echo "OpenFOAM failed ($k)"; exit 1; }
        for f in $NAMES; do gzip -9 -n -c "$WORK/ref-$k/$END/$f" > "$REF/$k/$f.gz"; done
        gzip -9 -n -c "$WORK/ref-$k/constant/polyMesh/points" > "$REF/$k/points.gz"
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir case
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/$2/points.gz" > constant/polyMesh/points && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
for k in $CASES; do
    r="$WORK/reference-$k/$END"
    rm -rf "$WORK/reference-$k"; mkdir -p "$r"
    for f in $NAMES; do gunzip -c "$REF/$k/$f.gz" > "$r/$f"; done
    setUp "$WORK/case-$k" "$k"
    runVela "$WORK/case-$k" "$k"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/case-$k/$END" "$r" "$TOL" $NAMES; then
        echo "PASS $k"
    else
        echo "FAIL $k"; fail=1
    fi
    setUp "$WORK/control-$k" "$k" 91
    runVela "$WORK/control-$k" "$k"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/control-$k/$END" "$r" "$TOL" $NAMES > "$WORK/control-$k/compare.log" 2>&1; then
        cat "$WORK/control-$k/compare.log"
        echo "must-fail control PASSED ($k): the comparison cannot see the change"; fail=1
    else
        echo "PASS must-fail control ($k)"
    fi
done
for e in $PAR_CASES; do
    IFS=: read -r k np n <<< "$e"
    r="$WORK/reference-$k/$END"
    rm -rf "$WORK/reference-$k"; mkdir -p "$r"
    for f in $NAMES; do gunzip -c "$REF/$k/$f.gz" > "$r/$f"; done
    c="$WORK/parallel-$k"
    setUp "$c" "$k"
    { header dictionary decomposeParDict
      printf 'numberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s); }\n' "$np" "${n//_/ }"
    } > "$c/system/decomposeParDict"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/$k/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np "$np" "$BUILD/vela" -parallel -strict -case "$c" > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { tail -n 20 "$c"/log.*; echo "FAIL $k on $np processors"; exit 1; }
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$c/$END" "$r" "$TOL" $NAMES; then
        echo "PASS $k on $np processors"
    else
        echo "FAIL $k on $np processors"; fail=1
    fi
done
[ "$fail" = 0 ] && echo "== foundation isothermalFilm validation: PASS" ||
    { echo "== foundation isothermalFilm validation: FAIL"; exit 1; }

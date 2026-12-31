#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's isothermalFilm solver module against
# stored OpenFOAM 14 results: the cases of
# of14_isothermal_film_validation.sh (a water film on a panel one cell
# thick, fixed-thickness inlet, gravitational filmContactAngle; panel and
# incline) with an OpenFOAM 14 banner. OpenFOAM 14 changed two film rules:
#   - constrainFixedFlux: the buoyant and capillary pressure fluxes are zero
#     on patches where U is not assignable (the fixed-velocity inlet, the
#     noSlip sides and wall);
#   - the filmWall/filmSurface delta coefficients are 1/(max(delta, 1e-8)/2)
#     (OpenFOAM 13: 1/(delta/2 + 1e-8)).
# Vela and OpenFOAM 14 agree to 1e-14 here, tolerance 1e-9. Must-fail
# control: the same cases with an OpenFOAM 13 banner (OpenFOAM 13 rules).
#   symmetry  the panel with symmetry planes on its two long sides
#          (patch type symmetry) and a film already on it, drifting
#          sideways (g has an x component): OpenFOAM's gradient fields take a
#          constraint patch's type, so on the symmetry planes grad(U) starts
#          from the transformed value (the tangential derivatives of the
#          normal velocity drop out) before its normal component is set; it
#          enters the explicit viscous stress there (OpenFOAM 13 and 14).
#          Must-fail control: the sides as plain patches with slip, which
#          OpenFOAM treats like symmetry everywhere except in that gradient.
#   panelPar  the panel with a turbulentInlet thickness inlet, decomposed on
#          2 processors (simple 2 1 1, the inlet split between them) and
#          compared with OpenFOAM 14's decomposed run: each processor's
#          generator starts from OpenFOAM 13/14's per-processor seed.
#          Must-fail control: the same case run serially (one stream).
#          Skipped without mpirun or an MPI build.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/io/of14_isothermal_film_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_isothermal_film_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_isothermal_film_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14IsothermalFilm"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FILM_TOL:-1e-9}
CASES=${VELA_FILM_CASES:-panel incline symmetry panelPar}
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

setUp() {  # dir case [banner version]
    local c=$1 k=$2 ver=${3:-14} thetaAdv=90 g="(0 -9.81 0)"
    [ "$k" = incline ] && g="(0 -8.5 -4.905)"
    # symmetry: the long sides as symmetry planes (symSlip: plain patches
    # with slip, the must-fail control), a film on the whole panel at the
    # start, drifting towards x = 0.5.
    local symType=patch d0="uniform 0" U0="uniform (0 0 0)" sideU="sides { type noSlip; }"
    local longU="" longS=""
    if [ "$k" = symmetry ] || [ "$k" = symSlip ]; then
        g="(2 -9.6 0)"; d0="uniform 5e-4"; U0="uniform (0.01 -0.05 0)"
        [ "$k" = symmetry ] && symType=symmetry
        if [ "$k" = symmetry ]; then longU="long { type symmetry; }"; longS="long { type symmetry; }"
        else longU="long { type slip; }"; longS="long { type zeroGradient; }"; fi
    fi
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
    $sidesEntry
    wall { type filmWall; faces ((0 1 5 4) (1 2 6 5) (2 3 7 6)); }
    surface { type empty; faces ((8 12 13 9) (9 13 14 10) (10 14 15 11)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    local sidesEntry="sides { type patch; faces ((4 5 13 12) (6 7 15 14) (0 4 12 8) (3 11 15 7)); }"
    if [ -n "$longU" ]; then
        sidesEntry="sides { type patch; faces ((4 5 13 12) (6 7 15 14)); } long { type $symType; faces ((0 4 12 8) (3 11 15 7)); }"
    fi
    sed -i "s|\$sidesEntry|$sidesEntry|" "$c/system/blockMeshDict"
    local inlet="inlet { type fixedValue; value uniform 8e-4; }"
    [ "$k" = panelPar ] &&
        inlet="inlet { type turbulentInlet; fluctuationScale 0.2; referenceField uniform 8e-4; alpha 0.1; value uniform 8e-4; }"
    { header dictionary decomposeParDict
      echo 'numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }'
    } > "$c/system/decomposeParDict"
    field "$c/0/delta" volScalarField "[0 1 0 0 0 0 0]" "$d0" \
        "$inlet" \
        "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" $longS \
        "wall { type filmContactAngle; contactAngle { type gravitational; theta0 70; thetaAdv $thetaAdv; thetaRec 50; gTheta 0.1; } value uniform 0; }"
    field "$c/0/U" volVectorField "[0 1 -1 0 0 0 0]" "$U0" \
        "inlet { type fixedValue; value uniform (0 -0.06 0); }" \
        "outlet { type zeroGradient; }" \
        "$sideU" $longU \
        "wall { type noSlip; }"
    field "$c/0/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "inlet { type zeroGradient; }" "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" $longS "wall { type zeroGradient; }"
    field "$c/0/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" \
        "inlet { type fixedValue; value uniform 300; }" "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" $longS "wall { type fixedValue; value uniform 330; }"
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
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default filmGauss linear; }
divSchemes { default none; div(phid,alpha) Gauss upwind; div(alphaRhoPhi,U) Gauss upwind; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "alpha.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/fvSolution"
    { printf '/* OpenFOAM: https://openfoam.org  Version:  %s */\n' "$ver"
      header dictionary controlDict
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
        if [ "$k" = panelPar ]; then
            run="decomposePar > log.decomposePar 2>&1 && mpirun -np 2 foamRun -parallel > log.foamRun 2>&1 &&
                 reconstructPar -latestTime > log.reconstructPar 2>&1"
        else
            run="foamRun > log.foamRun 2>&1"
        fi
        (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && eval "$run") ||
            { tail -20 "$WORK/ref-$k/log.foamRun"; echo "OpenFOAM failed ($k)"; exit 1; }
        for f in $NAMES; do gzip -9 -n -c "$WORK/ref-$k/$END/$f" > "$REF/$k/$f.gz"; done
        gzip -9 -n -c "$WORK/ref-$k/constant/polyMesh/points" > "$REF/$k/points.gz"
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
mkdir -p "$WORK/none"
if [[ " $CASES " == *" panelPar "* ]]; then
    if ! command -v mpirun > /dev/null; then
        echo "== panelPar: SKIPPED (mpirun not found)"; CASES=${CASES//panelPar/}
    elif "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
        echo "== panelPar: SKIPPED (VelaCFD built without MPI)"; CASES=${CASES//panelPar/}
    fi
fi

runVela() {  # dir case [serial]
    local run="\"$BUILD/vela\" -strict > log.vela 2>&1"
    [ "$2" = panelPar ] && [ -z "${3:-}" ] &&
        run="\"$BUILD/vela\" decomposePar > log.decomposePar 2>&1 &&
             $MPIRUN -np 2 \"$BUILD/vela\" -parallel -strict > log.vela 2>&1 &&
             \"$BUILD/vela\" reconstructPar -latestTime > log.reconstructPar 2>&1"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/$2/points.gz" > constant/polyMesh/points && eval "$run") ||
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
    if [ "$k" = panelPar ]; then
        setUp "$WORK/control-$k" "$k"
        runVela "$WORK/control-$k" "$k" serial
    elif [ "$k" = symmetry ]; then
        setUp "$WORK/control-$k" symSlip
        runVela "$WORK/control-$k" "$k"
    else
        setUp "$WORK/control-$k" "$k" 13
        runVela "$WORK/control-$k" "$k"
    fi
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/control-$k/$END" "$r" "$TOL" $NAMES > "$WORK/control-$k/compare.log" 2>&1; then
        cat "$WORK/control-$k/compare.log"
        echo "must-fail control PASSED ($k): the comparison cannot see the change"; fail=1
    else
        echo "PASS must-fail control ($k)"
    fi
done
[ "$fail" = 0 ] && echo "== OpenFOAM 14 isothermalFilm validation: PASS" ||
    { echo "== OpenFOAM 14 isothermalFilm validation: FAIL"; exit 1; }

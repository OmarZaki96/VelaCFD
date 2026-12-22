#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's refiner topology changer
# (fvMeshTopoChangers::refiner) in incompressibleVoF against stored
# OpenFOAM 13 results: a 3-D laminar dam break (8x8x2 cells, gravity, the
# OpenFOAM 13 interface compression), refined on alpha.water every step up
# to two levels with one buffer layer, so that cells are refined and
# unrefined as the water column falls. OpenFOAM 13's rules differ from
# v1912's dynamicRefineFvMesh: the candidates are the cells whose own value
# lies in the band (no point averaging), the buffer layers grow before the
# refinement, the first step of a run does not refine, the unrefinement
# keeps the split points next to any marked cell, and the face velocity
# Uf is re-interpolated from the mapped U on the faces the change touched
# (the hexRef8 master faces too), which the flux phi carries. A second
# case closes the box and turns it (a solidBody mover, rotatingMotion, with
# the refiner): the mesh is refined at its moved points, a new point's
# initial position is the inverse of the last motion of its position, and
# the pressure keeps its reference level through the rebuild. Fields
# (alpha.water, U, p_rgh, phi) are compared cell by cell matched by position
# (compare_refined.py), after 40 steps (0.04 s).
# Must-fail control: nBufferLayers 1 -> 0 (a different refined mesh).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference
# (OpenFOAM 13 runs on VelaCFD's blockMesh and setFields output).
#
# Usage: tests/io/foundation_refiner_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_refiner_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_refiner_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationRefiner"
COMPARE="$HERE/../solvers/compare_refined.py"
TOL=${VELA_REFINER_TOL:-1e-8}
TIMES="0.04"
FIELDS="alpha.water U p_rgh phi"
CASES="static moving"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal wall-condition atmosphere-condition
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    walls { %s }\n    atmosphere { %s }\n}\n' "$5" "$6"
    } > "$1"
}

setUp() {  # dir nBufferLayers static|moving
    local c=$1 top=patch
    [ "$3" = moving ] && top=wall
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<EOF
convertToMeters 1;
vertices ( (0 0 0) (0.16 0 0) (0.16 0.16 0) (0 0.16 0) (0 0 0.04) (0.16 0 0.04) (0.16 0.16 0.04) (0 0.16 0.04) );
blocks ( hex (0 1 2 3 4 5 6 7) (8 8 2) simpleGrading (1 1 1) );
boundary
(
    atmosphere { type $top; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultValues { alpha.water 0; }
zones { column { type box; box (-1 -1 -1) (0.061 0.101 1); values { alpha.water 1; } } }
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<'EOF'
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.04; deltaT 0.001;
writeControl timeStep; writeInterval 20; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss upwind;
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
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
    "alpha.water.*" { nAlphaCorr 2; nAlphaSubCycles 1; MULESCorr yes; nLimiterIter 5;
                      solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0;
    correctPhi yes;
}
EOF
      if [ "$3" = moving ]; then echo 'PIMPLE { pRefPoint (0.071 0.151 0.011); pRefValue 0; }'; fi
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary dynamicMeshDict
      if [ "$3" = moving ]; then
          cat <<'EOF'
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver solidBody;
    cellZone all;
    solidBodyMotionFunction rotatingMotion;
    origin (0.08 0.08 0.02);
    axis (0 0 1);
    omega 2;
}
EOF
      fi
      cat <<EOF
topoChanger
{
    type refiner;
    libs ("libfvMeshTopoChangers.so");
    refineInterval 1;
    field alpha.water;
    lowerRefineLevel 0.001;
    upperRefineLevel 0.999;
    nBufferLayers $2;
    maxRefinement 2;
    maxCells 200000;
    dumpLevel false;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    if [ "$3" = moving ]; then
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' \
            'type movingWallVelocity; value uniform (0 0 0);' 'type movingWallVelocity; value uniform (0 0 0);'
        field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
            'type fixedFluxPressure; value uniform 0;'
        field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' 'type zeroGradient;'
    else
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;' \
            'type pressureInletOutletVelocity; value uniform (0 0 0);'
        field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
            'type prghTotalPressure; p0 uniform 0; value uniform 0;'
        field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
            'type inletOutlet; inletValue uniform 0; value uniform 0;'
    fi
}

prepare() {  # dir: VelaCFD's mesh and initial alpha
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in $CASES; do
        setUp "$WORK/ref-$k" 1 "$k"
        prepare "$WORK/ref-$k"
        (cd "$WORK/ref-$k" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed ($k)"; exit 1; }
        for t in $TIMES; do
            mkdir -p "$REF/$k/$t/polyMesh"
            for f in $FIELDS; do gzip -9 -n -c "$WORK/ref-$k/$t/$f" > "$REF/$k/$t/$f.gz"; done
            for f in $MESH; do
                src="$WORK/ref-$k/constant/polyMesh/$f"
                for s in $TIMES; do  # the newest written at or before t
                    if [ -f "$WORK/ref-$k/$s/polyMesh/$f" ]; then src="$WORK/ref-$k/$s/polyMesh/$f"; fi
                    if [ "$s" = "$t" ]; then break; fi
                done
                gzip -9 -n -c "$src" > "$REF/$k/$t/polyMesh/$f.gz"
            done
        done
        grep -E "^(Refined|Unrefined) " "$WORK/ref-$k/log.foamRun" > "$REF/$k/changes.txt"
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compareAll() {  # dir reference
    local t ok=0
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$2" "$t" "$1" "$t" "$TOL" $FIELDS || ok=1
    done
    return $ok
}

fail=0
for k in $CASES; do
    r="$WORK/reference-$k"
    rm -rf "$r"; mkdir -p "$r/constant"
    for t in $TIMES; do
        mkdir -p "$r/$t/polyMesh"
        for f in $FIELDS; do gunzip -c "$REF/$k/$t/$f.gz" > "$r/$t/$f"; done
        for f in $MESH; do gunzip -c "$REF/$k/$t/polyMesh/$f.gz" > "$r/$t/polyMesh/$f"; done
    done
    setUp "$WORK/case-$k" 1 "$k"
    prepare "$WORK/case-$k"
    runVela "$WORK/case-$k"
    grep -E "^(Refined|Unrefined) " "$WORK/case-$k/log.vela" > "$WORK/case-$k/changes.txt" || true
    if ! cmp -s "$REF/$k/changes.txt" "$WORK/case-$k/changes.txt"; then
        echo "  $k: refinement history differs from OpenFOAM 13's:"
        diff "$REF/$k/changes.txt" "$WORK/case-$k/changes.txt" | head -n 10
        fail=1
    fi
    grep -q "Unrefined" "$REF/$k/changes.txt" || { echo "  $k: the reference has no unrefinement"; fail=1; }
    if compareAll "$WORK/case-$k" "$r"; then
        echo "PASS refiner dam break, $k ($(wc -l < "$REF/$k/changes.txt") mesh changes)"
    else
        echo "FAIL refiner dam break, $k"; fail=1
    fi
done

setUp "$WORK/control" 0 static
prepare "$WORK/control"
runVela "$WORK/control"
if compareAll "$WORK/control" "$WORK/reference-static" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the buffer layers"; fail=1
else
    echo "PASS must-fail control (nBufferLayers 1 -> 0)"
fi

[ "$fail" = 0 ] && echo "== foundation refiner validation: PASS" ||
    { echo "== foundation refiner validation: FAIL"; exit 1; }

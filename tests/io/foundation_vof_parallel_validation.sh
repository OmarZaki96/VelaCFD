#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a decomposed OpenFOAM 14 incompressibleVoF case whose
# initial fields leave the processor patches without a `value` entry
# (setConstraintTypes, decomposePar -copyZero, a `zonal` alpha), against
# stored OpenFOAM 14 output:
#   - OpenFOAM (v2412, 13 and 14) starts such a processor patch with the
#     values of its own cells (processorFvPatchField: patchInternalField),
#     not those of the cells across it, and keeps them until the field's
#     first evaluation. For alpha that is the start of the first MULES
#     solve, so the high-order flux computed before it (and the interface
#     normals computed at start-up) see the stale values.
# A 2-D channel (24 x 24 cells, open at the top and bottom) on two
# processors (simple 1 2 1): a water layer below the processor cut whose
# interface is spread over the two rows of cells beside it (0.7 below, 0.3
# above, so the limiter keeps part of the high-order flux), air above, a
# uniform upward initial velocity (MULES evaluates the boundaries before its
# upwind flux and limiter, so only the high-order flux sees the stale
# values), two alpha
# sub-cycles, interfaceCompression vanLeer, three time steps of 1e-3 s with
# tight solver tolerances, reconstructed and compared with OpenFOAM 14's
# decomposed run.
# Must-fail control: the same run with the processor values evaluated from
# the start (VELA_PROCESSOR_HOLD=0).
# Case "inverted": the spread rows swapped (0.3 below the cut, 0.7 above).
# The processor side below then has no high-order correction (its stale
# value equals its upwind value) while the side above has one of the same
# sign, so OpenFOAM 13/14's MULES limiter on the processor faces (each side
# takes its own face cell's limiter, chosen by its own correction flux, and
# the face keeps the smaller) differs from taking the neighbour's as the
# mirror of ours. Must-fail control: VELA_MULES_PROCESSOR_MIRROR=1.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_vof_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_vof_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_vof_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationVoFParallel"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_VOF_PARALLEL_TOL:-1e-9}
END=0.003
NAMES="alpha.water U p_rgh phi"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
MPIRUN=$(command -v mpirun || true)
[ -n "$MPIRUN" ] || { echo "SKIP: no mpirun"; exit 0; }
MPIOPT="--oversubscribe"
[ "$(id -u)" = 0 ] && MPIOPT="$MPIOPT --allow-run-as-root"

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal walls-condition top-condition bottom-condition
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\n' "$3"
      printf 'internalField %s;\n' "$4"
      printf 'boundaryField\n{\n    #includeEtc "caseDicts/setConstraintTypes"\n'
      printf '    walls { %s }\n    atmosphere { %s }\n    outlet { %s }\n    frontAndBack { type empty; }\n}\n' \
          "$5" "$6" "$7"
    } > "$1"
}

setUp() {  # dir [inverted]
    local c=$1 below=0.7 above=0.3
    [ "${2:-}" = inverted ] && { below=0.3; above=0.7; }
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.584 0 0) (0.584 0.584 0) (0 0.584 0) (0 0 0.0146) (0.584 0 0.0146) (0.584 0.584 0.0146) (0 0.584 0.0146) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 24 1) simpleGrading (1 1 1) );
boundary
(
    walls { type wall; faces ((0 4 7 3) (2 6 5 1)); }
    atmosphere { type patch; faces ((3 7 6 2)); }
    outlet { type patch; faces ((1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary decomposeParDict
      echo 'numberOfSubdomains 2; method simple; simpleCoeffs { n (1 2 1); }'
    } > "$c/system/decomposeParDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 3; purgeWrite 0;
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
    div(rhoPhi,U) Gauss linearUpwind grad(U);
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
    "alpha.water.*" { nCorrectors 1; nSubCycles 2; MULESCorr no; MULES { nIter 3; tolerance 0; } }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-300; relTol 0; maxIter 100; }
}
PIMPLE
{
    momentumPredictor yes; correctPhi yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0.05 0)' 'type noSlip;' \
        'type pressureInletOutletVelocity; value uniform (0 0 0);' 'type zeroGradient;'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
        'type prghTotalPressure; p0 uniform 0; value uniform 0;' 'type fixedValue; value uniform 0;'
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' \
        '{ type zonal; defaultValue 0; zones { layer { type box; box (-1 0.19 -1) (1 0.27 1); value 1; } below { type box; box (-1 0.27 -1) (1 0.29 1); value '"$below"'; } above { type box; box (-1 0.295 -1) (1 0.31 1); value '"$above"'; } } }' \
        'type zeroGradient;' 'type inletOutlet; inletValue uniform 0; value uniform 0;' 'type zeroGradient;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF/inverted"
    for k in plain inverted; do
        setUp "$WORK/ref-$k" "$k"
        (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && decomposePar -copyZero > log.decomposePar 2>&1 &&
            mpirun --oversubscribe -np 2 foamRun -parallel > log.foamRun 2>&1 &&
            reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    done
    for f in $NAMES; do
        gzip -9 -n -c "$WORK/ref-plain/$END/$f" > "$REF/$f.gz"
        gzip -9 -n -c "$WORK/ref-inverted/$END/$f" > "$REF/inverted/$f.gz"
    done
    gzip -9 -n -c "$WORK/ref-plain/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir [env]
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" decomposePar -copyZero > log.decomposePar 2>&1 &&
        env ${2:-} OMP_NUM_THREADS=1 "$MPIRUN" $MPIOPT -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
setUp "$WORK/case"
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS decomposed incompressibleVoF, processor values held at the own cells' until evaluated"
else
    echo "FAIL decomposed incompressibleVoF, processor values held at the own cells' until evaluated"; fail=1
fi

setUp "$WORK/control"
runVela "$WORK/control" VELA_PROCESSOR_HOLD=0
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the held processor values"; fail=1
else
    echo "PASS must-fail control (processor values evaluated from the start)"
fi

ri="$WORK/reference-inverted/$END"
rm -rf "$WORK/reference-inverted"; mkdir -p "$ri"
for f in $NAMES; do gunzip -c "$REF/inverted/$f.gz" > "$ri/$f"; done
setUp "$WORK/inverted" inverted
runVela "$WORK/inverted"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/inverted/$END" "$ri" "$TOL" $NAMES; then
    echo "PASS decomposed incompressibleVoF, inverted rows (processor-face MULES limiter)"
else
    echo "FAIL decomposed incompressibleVoF, inverted rows (processor-face MULES limiter)"; fail=1
fi
setUp "$WORK/mirror" inverted
runVela "$WORK/mirror" VELA_MULES_PROCESSOR_MIRROR=1
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/mirror/$END" "$ri" "$TOL" $NAMES > "$WORK/mirror/compare.log" 2>&1; then
    cat "$WORK/mirror/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the processor-face limiter"; fail=1
else
    echo "PASS must-fail control (processor-face limiter mirrored)"
fi

[ "$fail" = 0 ] && echo "== foundation decomposed VoF validation: PASS" ||
    { echo "== foundation decomposed VoF validation: FAIL"; exit 1; }

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's incompressibleFluid module with local time
# stepping (ddtSchemes default localEuler) against stored OpenFOAM 13
# results: the per-cell reciprocal time step rDeltaT from the local Courant
# number, clipped by maxDeltaT, smoothed (fvc::smooth) and damped, in the
# momentum ddt, the ddtCorr flux and the turbulence ddt.
# The case: a 2-D channel with a graded mesh, 60 x 20 cells, a uniform inlet
# into fluid at rest, kEpsilon, 6 steps.
# Must-fail control: rDeltaTSmoothingCoeff 1 (no smoothing).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_lts_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_lts_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_lts_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationLts"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_LTS13_TOL:-1e-10}
END=6
NAMES="U p k epsilon nut rDeltaT"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

scalarField() {  # dir name dimensions internal inlet outlet walls
    { header volScalarField "$2"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    walls { %s }\n    frontAndBack { type empty; }\n}\n' \
          "$5" "$6" "$7"
    } > "$1/0/$2"
}

setUp() {  # dir smoothingCoeff
    local c=$1 smooth=$2
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices ( (0 0 -1) (30 0 -1) (30 5 -1) (0 5 -1) (0 0 1) (30 0 1) (30 5 1) (0 5 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (60 20 1) simpleGrading (4 ((0.5 0.5 4) (0.5 0.5 0.25)) 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default localEuler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    nNonOrthogonalCorrectors 0; nCorrectors 2;
    maxCo 2; rDeltaTSmoothingCoeff $smooth; rDeltaTDampingCoeff 0.5; maxDeltaT 1;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-05;\n'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; printCoeffs off; }\n'; } \
        > "$c/constant/momentumTransport"
    scalarField "$c" p '[0 2 -2 0 0 0 0]' 0 'type zeroGradient;' 'type fixedValue; value uniform 0;' \
        'type zeroGradient;'
    scalarField "$c" k '[0 2 -2 0 0 0 0]' 0.375 'type fixedValue; value uniform 0.375;' 'type zeroGradient;' \
        'type kqRWallFunction; value uniform 0.375;'
    scalarField "$c" epsilon '[0 2 -3 0 0 0 0]' 14.855 'type fixedValue; value uniform 14.855;' \
        'type zeroGradient;' 'type epsilonWallFunction; value uniform 14.855;'
    scalarField "$c" nut '[0 2 -1 0 0 0 0]' 0 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' 'type nutkWallFunction; value uniform 0;'
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      printf '    inlet { type fixedValue; value uniform (10 0 0); }\n'
      printf '    outlet { type zeroGradient; }\n'
      printf '    walls { type noSlip; }\n'
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$c/0/U"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.1
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/lts" 0.1
runVela "$WORK/lts"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/lts/$END" "$r" "$TOL" $NAMES; then
    echo "PASS graded channel"
else
    echo "FAIL graded channel"; fail=1
fi

setUp "$WORK/control" 1
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the smoothing"; fail=1
else
    echo "PASS must-fail control (no smoothing)"
fi

[ "$fail" = 0 ] && echo "== foundation incompressibleFluid local time stepping validation: PASS" ||
    { echo "== foundation incompressibleFluid local time stepping validation: FAIL"; exit 1; }

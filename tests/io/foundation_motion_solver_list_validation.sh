#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's `mover { motionSolver motionSolverList; }`
# against stored OpenFOAM 13 results: a 2-D channel (20 x 10 cells) of
# `solver incompressibleFluid` whose left half (cellZone left) turns about its
# centre and whose right half (cellZone right) moves up, each with its own
# solidBody motion solver in the list. The points the two zones share move by
# the sum of both displacements (OpenFOAM 13 adds the listed solvers'
# displacements), so the mesh, the mesh fluxes and the flow depend on the
# summation. 5 steps, tight linear solvers; Vela and OpenFOAM 13 agree to
# about 1e-12; tolerance 1e-8.
# Must-fail control: the right zone's velocity 0.1 -> 0.101 m/s.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_motion_solver_list_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_motion_solver_list_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_motion_solver_list_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationMotionSolverList"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_MOTION_SOLVER_LIST_TOL:-1e-8}
END=0.05
NAMES="U p phi meshPhi"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    walls { %s }\n    frontAndBack { type empty; }\n}\n' \
          "$5" "$6" "$7"
    } > "$1"
}

setUp() {  # dir right-zone-velocity
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices
(
    (0 0 0) (0.5 0 0) (1 0 0) (0 0.5 0) (0.5 0.5 0) (1 0.5 0)
    (0 0 0.05) (0.5 0 0.05) (1 0 0.05) (0 0.5 0.05) (0.5 0.5 0.05) (1 0.5 0.05)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) left (10 10 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) right (10 10 1) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((0 6 9 3)); }
    outlet { type patch; faces ((2 5 11 8)); }
    walls { type wall; faces ((0 1 7 6) (1 2 8 7) (3 9 10 4) (4 10 11 5)); }
    frontAndBack { type empty; faces ((0 3 4 1) (1 4 5 2) (6 7 10 9) (7 8 11 10)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF2
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.01;
writeControl timeStep; writeInterval 5; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "(p|pcorr).*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors 2;
    nNonOrthogonalCorrectors 1;
    correctPhi yes;
}
EOF2
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict
      cat <<EOF2
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver motionSolverList;
    solvers
    {
        turn
        {
            motionSolver solidBody;
            cellZone left;
            solidBodyMotionFunction rotatingMotion;
            origin (0.25 0.25 0);
            axis (0 0 1);
            omega 0.5;
        }
        lift
        {
            motionSolver solidBody;
            cellZone right;
            solidBodyMotionFunction linearMotion;
            velocity (0 $2 0);
        }
    }
}
EOF2
    } > "$c/constant/dynamicMeshDict"
    { header dictionary physicalProperties
      printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 0.01;\n'
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType laminar;\n'
    } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (1 0 0)' \
        'type fixedValue; value uniform (1 0 0);' \
        'type inletOutlet; inletValue uniform (0 0 0); value uniform (1 0 0);' \
        'type movingWallVelocity; value uniform (0 0 0);'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type fixedValue; value uniform 0;' 'type zeroGradient;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.1
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES polyMesh/points; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$(basename "$f").gz"; done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

# Largest point distance between two points files.
pointsDiff() {
    python3 - "$1" "$2" <<'PY'
import re, sys
def pts(f):
    s = open(f).read()
    return re.findall(r"\(([^()]+)\)", s[s.index("\n(") + 2:])
a, b = pts(sys.argv[1]), pts(sys.argv[2])
assert len(a) == len(b), (len(a), len(b))
print(max(abs(float(x) - float(y)) for p, q in zip(a, b) for x, y in zip(p.split(), q.split())))
PY
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES points; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
fail=0
setUp "$WORK/case" 0.1
runVela "$WORK/case"
d=$(pointsDiff "$WORK/case/$END/polyMesh/points" "$r/points")
if python3 -c "import sys; sys.exit(0 if $d <= 1e-12 else 1)"; then
    echo "PASS points (largest difference $d m)"
else
    echo "FAIL points (largest difference $d m)"; fail=1
fi
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS motion solver list"
else
    echo "FAIL motion solver list"; fail=1
fi
setUp "$WORK/control" 0.101
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the zone velocity"; fail=1
else
    echo "PASS must-fail control (right zone velocity 0.1 -> 0.101 m/s)"
fi
[ "$fail" = 0 ] && echo "== foundation motion solver list validation: PASS" ||
    { echo "== foundation motion solver list validation: FAIL"; exit 1; }

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's meshToMesh topology changer
# (fvMeshTopoChangers::meshToMesh) in incompressibleFluid against stored
# OpenFOAM 13 results: an axisymmetric wedge (2-D, 244 cells) with a cone
# that a square-wave velocity pushes forward and back (a
# velocityComponentLaplacian mover). The mesh is swapped for stored meshes
# (constant/meshes/<time>, the cone moved by 1 and 2 mm) at the listed times,
# forward and, through `cycle`, backward. A swap maps the volume fields by
# cell-volume intersection (the overlaps OpenFOAM 13's advancing front
# reaches; uncovered cells take the nearest mapped value), the patch fields
# by face-area intersection, re-evaluates the constraint patches (wedge),
# drops the surface and point fields, makes Uf from the mapped U and lets
# the time step land on the next swap. U and p are compared cell by cell:
# after the first swap to 1e-9, after the second and the backward swap to
# 2e-3, because OpenFOAM's patch intersection projects along point normals
# and couples a little of the faces round the cone's corners, which VelaCFD
# leaves out (the wall pressure there before the first corrector differs).
# Must-fail control: `cycle` -> `repeat` (no swap at 2 ms).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference
# (OpenFOAM 13 runs on VelaCFD's blockMesh output).
#
# Usage: tests/io/foundation_mesh_to_mesh_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_mesh_to_mesh_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_mesh_to_mesh_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationMeshToMesh"
COMPARE="$HERE/../solvers/compare_fields.py"
TIGHT=${VELA_M2M_TOL:-1e-9}
CORNER=${VELA_M2M_CORNER_TOL:-2e-3}
TIMES="0.0015 0.0025 0.0035"
FIELDS="U p"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

setUp() {  # dir cycle|repeat
    rm -rf "$1"
    python3 - "$1" "$2" <<'PYEOF'
import math, os, sys

case = sys.argv[1]
ctrl = sys.argv[2] if len(sys.argv) > 2 else "cycle"
S, C = math.sin(math.radians(2.5)), math.cos(math.radians(2.5))
HEAD = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"


def write(path, cls, text):
    os.makedirs(os.path.dirname(os.path.join(case, path)), exist_ok=True)
    with open(os.path.join(case, path), "w") as f:
        f.write(HEAD % (cls, os.path.basename(path)) + text)


def block_mesh(shift):
    x0, x1, x2, x3 = -6.0, -5.5 + shift, -3.0 + shift, 0.0
    r1, r2, r3 = 0.6, 1.6, 2.0
    xs = [(x0, 0), (x1, 0), (x2, 0), (x3, 0), (x0, r1), (x1, r1), (x2, r2), (x3, r2),
          (x0, r3), (x1, r3), (x2, r3), (x3, r3)]
    pts = [(x, 0, 0) if r == 0 else (x, r * C, -r * S) for x, r in xs]
    pts += [(x, r * C, r * S) for x, r in xs[4:]]
    v = " ".join("(%.12g %.12g %.12g)" % p for p in pts)
    return """convertToMeters 0.001;
vertices ( %s );
blocks
(
    hex (0 1 5 4 0 1 13 12) (4 6 1) simpleGrading (1 1 1)
    hex (2 3 7 6 2 3 15 14) (10 10 1) simpleGrading (2 0.25 1)
    hex (4 5 9 8 12 13 17 16) (4 4 1) simpleGrading (1 1 1)
    hex (5 6 10 9 13 14 18 17) (16 4 1) simpleGrading (1 1 1)
    hex (6 7 11 10 14 15 19 18) (10 4 1) simpleGrading (2 1 1)
);
boundary
(
    movingWall { type wall; faces ((1 5 13 1) (5 6 14 13) (2 2 14 6)); }
    farFieldMoving { type patch; faces ((9 17 18 10)); }
    fixedWall { type wall; faces ((3 7 15 3) (7 11 19 15)); }
    axis { type empty; faces ((0 1 1 0) (2 3 3 2)); }
    left { type patch; faces ((0 0 12 4) (4 12 16 8)); }
    farField { type patch; faces ((8 16 17 9) (10 18 19 11)); }
    back { type wedge; faces ((0 4 5 1) (2 6 7 3) (4 8 9 5) (5 9 10 6) (6 10 11 7)); }
    front { type wedge; faces ((0 1 13 12) (2 3 15 14) (12 13 17 16) (13 14 18 17) (14 15 19 18)); }
);
""" % v


write("system/blockMeshDict", "dictionary", block_mesh(0.0))
for t, s in (("0.001", 1.0), ("0.002", 2.0)):
    write("system/meshes/%s/blockMeshDict" % t, "dictionary", block_mesh(s))
write("system/controlDict", "dictionary", """solver incompressibleFluid;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 0.0035;
deltaT 1e-5;
writeControl adjustableRunTime;
writeInterval 5e-4;
writeFormat ascii;
writePrecision 17;
timeFormat general;
timePrecision 6;
adjustTimeStep yes;
maxCo 0.5;
""")
write("system/fvSchemes", "dictionary", """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; laplacian(diffusivity,cellMotionU) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
write("system/fvSolution", "dictionary", """solvers
{
    cellMotionUx { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(p|pcorr)(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { correctPhi yes; nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
""")
write("constant/physicalProperties", "dictionary", "viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 2e-05;\n")
write("constant/momentumTransport", "dictionary", "simulationType laminar;\n")
write("constant/dynamicMeshDict", "dictionary", """mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver velocityComponentLaplacian;
    component x;
    diffusivity directional (1 100 0);
}
topoChanger
{
    type meshToMesh;
    libs ("libmeshToMeshTopoChanger.so");
    times (0.001 0.002);
    %s #calc "1.0/500.0";
    begin 0;
    timeDelta 1e-6;
}
""" % ctrl)
CONSTRAINTS = "    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n"


def field(name, cls, dims, internal, patches):
    body = "dimensions %s;\ninternalField %s;\nboundaryField\n{\n" % (dims, internal)
    body += "".join("    %s { %s }\n" % kv for kv in patches) + CONSTRAINTS + "}\n"
    write("0/" + name, cls, body)


field("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", [
    ("movingWall", "type movingWallVelocity; value uniform (0 0 0);"), ("farFieldMoving", "type noSlip;"),
    ("fixedWall", "type noSlip;"), ("left", "type pressureInletOutletVelocity; value uniform (0 0 0);"),
    ("farField", "type noSlip;")])
field("p", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0", [
    ("movingWall", "type zeroGradient;"), ("farFieldMoving", "type zeroGradient;"),
    ("fixedWall", "type zeroGradient;"), ("left", "type totalPressure; p0 uniform 0;"),
    ("farField", "type zeroGradient;")])
move = "type uniformFixedValue; uniformValue { type square; amplitude 1; frequency 250; start 0; level 0; }"
field("pointMotionUx", "pointScalarField", "[0 1 -1 0 0 0 0]", "uniform 0", [
    ("movingWall", move), ("farFieldMoving", move),
    ("fixedWall", "type uniformFixedValue; uniformValue constant 0;"),
    ("left", "type uniformFixedValue; uniformValue constant 0;"), ("farField", "type slip;")])
PYEOF
}

prepare() {  # dir: VelaCFD's meshes (the start mesh and the stored ones)
    local t
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$1/log.blockMesh"; exit 1; }
    for t in 0.001 0.002; do
        rm -rf "$1/mesh-$t"; mkdir -p "$1/mesh-$t/system"
        cp "$1/system/meshes/$t/blockMeshDict" "$1/system/controlDict" "$1/mesh-$t/system/"
        (cd "$1/mesh-$t" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$1/mesh-$t/log.blockMesh"; exit 1; }
        mkdir -p "$1/constant/meshes/$t"
        mv "$1/mesh-$t/constant/polyMesh" "$1/constant/meshes/$t/"
        rm -rf "${1:?}/mesh-$t"
    done
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" cycle
    prepare "$WORK/ref"
    (cd "$WORK/ref" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS; do gzip -9 -n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    grep "^Mapping to mesh time" "$WORK/ref/log.foamRun" > "$REF/swaps.txt"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

compareAll() {  # dir
    local t ok=0 tol
    for t in $TIMES; do
        tol=$CORNER
        [ "$t" = 0.0015 ] && tol=$TIGHT
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$1/$t" "$WORK/reference/$t" "$tol" $FIELDS || ok=1
    done
    return $ok
}

rm -rf "$WORK/reference"
for t in $TIMES; do
    mkdir -p "$WORK/reference/$t"
    for f in $FIELDS; do gunzip -c "$REF/$t/$f.gz" > "$WORK/reference/$t/$f"; done
done

fail=0
setUp "$WORK/case" cycle
prepare "$WORK/case"
(cd "$WORK/case" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$WORK/case/log.vela"; exit 1; }
grep "^Mapping to mesh time" "$WORK/case/log.vela" > "$WORK/case/swaps.txt" || true
if ! cmp -s "$REF/swaps.txt" "$WORK/case/swaps.txt"; then
    echo "  the mesh swaps differ from OpenFOAM 13's:"; diff "$REF/swaps.txt" "$WORK/case/swaps.txt" | head; fail=1
fi
if compareAll "$WORK/case"; then
    echo "PASS meshToMesh moving cone ($(wc -l < "$REF/swaps.txt") mesh swaps)"
else
    echo "FAIL meshToMesh moving cone"; fail=1
fi

setUp "$WORK/control" repeat
prepare "$WORK/control"
(cd "$WORK/control" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$WORK/control/log.vela"; exit 1; }
if compareAll "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the backward swaps"; fail=1
else
    echo "PASS must-fail control (cycle -> repeat)"
fi

[ "$fail" = 0 ] && echo "== foundation meshToMesh validation: PASS" ||
    { echo "== foundation meshToMesh validation: FAIL"; exit 1; }

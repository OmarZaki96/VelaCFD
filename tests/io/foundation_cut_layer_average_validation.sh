#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's cutLayerAverage function object against
# stored OpenFOAM 13 graphs: volume averages of cell fields in slabs normal
# to a direction, the slab bounds graded by nOptimiseIter passes, cells that
# span several slabs cut by the slab planes. Also OpenFOAM 13's cutPlane
# surface (cutPlaneSurface): the cut polygons of each cell with cell values,
# written as OpenFOAM 13's legacy .vtk, compared byte for byte.
# The case: a 9x7x6 block with skewed, warped faces and graded cells,
# nonuniform T and U (stored), so every slab plane cuts cells.
#  - post-processing (foamPostProcess -func graphCutLayerAverage(...)): the
#    default columns, axis x, distance and xyz, another direction, and
#    nOptimiseIter 5;
#  - cutPlaneSurface(...) for four planes, one through a row of cells, and
#    the planeEquation and embeddedPoints forms, a cell zone and
#    interpolate yes (cellPoint, compared within the tolerance);
#  - decomposed: a laminar incompressibleFluid run of 2 steps on 3
#    processors, the graph of U and p and a cut plane (its processors'
#    points merged as OpenFOAM 13 merges them) at the end;
#  - serial: the same run with reconstruct(phi) (the cell velocity from the
#    face fluxes; field compared within the tolerance) and streamlinesPatch
#    seeded from a boundaryRandom set on the walls, tracking along
#    U=reconstruct(phi) (tracks byte for byte).
# Must-fail controls: direction (0.3 0.2 1.01) and cut normal (1 -1 0.301)
# in the VelaCFD copy.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference
# (MAKE_REFERENCE=raw: only the raw cut planes).
#
# Usage: tests/io/foundation_cut_layer_average_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_cut_layer_average_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_cut_layer_average_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationCutLayerAverage"
TOL=${VELA_CUT_LAYER_TOL:-1e-12}
PAR_TOL=${VELA_CUT_LAYER_PAR_TOL:-1e-9}
NP=3
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# name|-func call (the default direction is the slanted one)
SPECS=(
    "default|graphCutLayerAverage(name=default, direction=(0.3 0.2 1), nPoints=12, T, U)"
    "x5|graphCutLayerAverage(name=x5, direction=(1 0 0), nPoints=5, T)"
    "axisX|graphCutLayerAverage(name=axisX, direction=(0.3 0.2 1), nPoints=4, axis=x, T, U)"
    "axisDistance|graphCutLayerAverage(name=axisDistance, direction=(0.3 0.2 1), nPoints=4, axis=distance, T)"
    "axisXyz|graphCutLayerAverage(name=axisXyz, direction=(0.3 0.2 1), nPoints=4, axis=xyz, T)"
    "iter5|graphCutLayerAverage(name=iter5, direction=(0 1 0.2), nPoints=7, nOptimiseIter=5, U)"
)

# name|-func call of the cut planes
CUTS=(
    "c1|cutPlaneSurface(name=c1, U, T, point=(0.05 0.05 0.03), normal=(1 -1 0.3), interpolate=no)"
    "c2|cutPlaneSurface(name=c2, T, point=(0 0 0), normal=(1 -1 0), interpolate=no)"
    "c3|cutPlaneSurface(name=c3, U, point=(0 0 0.035), normal=(0 0 1), interpolate=no)"
    "c4|cutPlaneSurface(name=c4, T, point=(0.0111111111111111 0 0), normal=(1 0 0), interpolate=no)"
)
# name|-func call of cut planes written with OpenFOAM 13's raw surface
# writer (rawSetWriter on the face centres or points: <surface>.xy)
RAWCUTS=(
    "r1|cutPlaneSurface(name=r1, T, U, point=(0.05 0.05 0.03), normal=(1 -1 0.3), interpolate=no, surfaceFormat=raw)"
    "r2|cutPlaneSurface(name=r2, U, T, point=(0 0 0.035), normal=(0 0 1), interpolate=yes, surfaceFormat=raw)"
)

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir
    local c=$1
    rm -rf "${c:?}"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.1;
vertices
(
    (0 0 0) (1 0.05 0) (1.1 1 0.08) (0 0.9 0)
    (0.02 0 0.7) (1 0 0.75) (1.05 1.1 0.8) (0 1 0.72)
);
blocks (hex (0 1 2 3 4 5 6 7) (9 7 6) simpleGrading (2 1 0.5));
boundary
(
    walls
    {
        type wall;
        faces ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0) (0 3 2 1) (4 5 6 7));
    }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
solver incompressibleFluid;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 0.01;
deltaT 0.005;
writeControl timeStep;
writeInterval 2;
writeFormat ascii;
writePrecision 15;
timeFormat general;
timePrecision 6;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 500; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 500; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary decomposeParDict
      printf 'numberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s 1 1); }\n' "$NP" "$NP"
    } > "$c/system/decomposeParDict"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 0.01;\n'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/momentumTransport"
    { header volScalarField p
      printf 'dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField { walls { type zeroGradient; } }\n'
    } > "$c/0/p"
    gunzip -c "$REF/T.gz" > "$c/0/T"
    gunzip -c "$REF/U.gz" > "$c/0/U"
}

# The other plane forms, a cell zone and interpolate, from system/cutTests:
# name|compare (identical, or tol: within TOL of the field's largest value).
CUT_FILE=("e1|identical" "q1|identical" "z1|identical" "i1|tol" "z2|tol")
cutTests() {  # dir
    { header dictionary cutTests
      cat <<'EOF'
type surfaces;
libs ("libsampling.so");
writeControl writeTime;
surfaceFormat vtk;
interpolationScheme cellPoint;
fields (T U);
surfaces
{
    e1 { type cutPlane; interpolate no; planeType embeddedPoints;
         embeddedPointsDict { point1 (0.01 0 0); point2 (0.08 0.03 0.02); point3 (0.03 0.09 0.06); } }
    q1 { type cutPlane; interpolate no; planeType planeEquation; planeEquationDict { a 0.3; b 1; c -0.5; d -0.03; } }
    z1 { type cutPlane; interpolate no; planeType pointAndNormal; point (0.05 0.05 0.03); normal (1 -1 0.3); zone zA; }
    i1 { type cutPlane; interpolate yes; planeType pointAndNormal; point (0.05 0.05 0.03); normal (1 -1 0.3); }
    z2 { type cutPlane; interpolate yes; planeType pointAndNormal; point (0.05 0.05 0.03); normal (1 -1 0.3); zone zA; }
}
EOF
    } > "$1/system/cutTests"
    # Every third cell, listed backwards (the cut is still in cell order).
    python3 - "$1/constant/polyMesh/cellZones" <<'EOF'
import sys
cells = list(range(377, 0, -3))
open(sys.argv[1], "w").write(
    'FoamFile { version 2.0; format ascii; class regIOobject; location "constant/polyMesh"; object cellZones; }\n'
    "1\n(\nzA\n{\n    type cellZone;\n    cellLabels List<label> %d\n(\n%s\n)\n;\n}\n)\n"
    % (len(cells), "\n".join(map(str, cells))))
EOF
}

# The parallel run's function object.
parallelFunctions() {  # dir direction
    { header dictionary functions
      printf '#includeFunc graphCutLayerAverage(name=par, direction=(%s), nPoints=12, U, p)\n' "$2"
      printf '#includeFunc cutPlaneSurface(name=parCut, U, p, point=(0.05 0.05 0.03), normal=(1 -1 0.3), interpolate=no)\n'
      printf '#includeFunc cutPlaneSurface(name=parCutI, U, p, point=(0.05 0.05 0.03), normal=(1 -1 0.3), interpolate=yes)\n'
    } > "$1/system/functions"
}

serialFunctions() {  # dir
    { header dictionary functions
      printf '#includeFunc reconstruct(phi)\n'
      printf '#includeFunc streamlinesPatch(patch=walls, nPoints=12, U=reconstruct(phi), p)\n'
    } > "$1/system/functions"
}
SL='streamlinesPatch(p,patch=walls,nPoints=12,U=reconstruct(phi))'

rawReference() {  # case dir
    local c=$1 s
    for s in "${RAWCUTS[@]}"; do
        (cd "$c" && foamPostProcess -time 0 -func "${s#*|}" >> log.foamPostProcess 2>&1) ||
            { echo "OpenFOAM failed: ${s#*|}"; exit 1; }
        cp "$c/postProcessing/${s%%|*}/0/cutPlane.xy" "$REF/rawCut_${s%%|*}.xy"
    done
}
if [ "${MAKE_REFERENCE:-}" = raw ]; then  # the raw cut planes only
    c="$WORK/ref"
    setUp "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
    rawReference "$c"
    exit 0
fi
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    s="$WORK/refSerial"
    setUp "$s"
    serialFunctions "$s"
    (cd "$s" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (serial)"; exit 1; }
    gzip -9 -n -c "$s/0.01/reconstruct(phi)" > "$REF/reconstruct.gz"
    cp "$s/postProcessing/$SL/0.01/tracks.vtk" "$REF/tracksPatch.vtk"
    c="$WORK/ref"
    [ -f "$REF/T.gz" ] || { echo "store T.gz and U.gz in $REF first"; exit 1; }
    setUp "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
    for s in "${SPECS[@]}"; do
        (cd "$c" && foamPostProcess -time 0 -func "${s#*|}" >> log.foamPostProcess 2>&1) ||
            { echo "OpenFOAM failed: ${s#*|}"; exit 1; }
        cp "$c/postProcessing/${s%%|*}/0/cutLayerAverage.xy" "$REF/${s%%|*}.xy"
    done
    for s in "${CUTS[@]}"; do
        (cd "$c" && foamPostProcess -time 0 -func "${s#*|}" >> log.foamPostProcess 2>&1) ||
            { echo "OpenFOAM failed: ${s#*|}"; exit 1; }
        cp "$c/postProcessing/${s%%|*}/0/cutPlane.vtk" "$REF/cutPlane_${s%%|*}.vtk"
    done
    rawReference "$c"
    cutTests "$c"
    (cd "$c" && foamPostProcess -time 0 -func cutTests >> log.foamPostProcess 2>&1) || { echo "OpenFOAM failed: cutTests"; exit 1; }
    for s in "${CUT_FILE[@]}"; do cp "$c/postProcessing/cutTests/0/${s%%|*}.vtk" "$REF/cutPlane_${s%%|*}.vtk"; done
    rm "$c/constant/polyMesh/cellZones"
    parallelFunctions "$c" "0.3 0.2 1"
    (cd "$c" && decomposePar > log.decomposePar 2>&1 && $MPIRUN -np $NP foamRun -parallel > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed (parallel)"; exit 1; }
    cp "$c/postProcessing/par/0.01/cutLayerAverage.xy" "$REF/par.xy"
    cp "$c/postProcessing/parCut/0.01/cutPlane.vtk" "$REF/cutPlane_par.vtk"
    cp "$c/postProcessing/parCutI/0.01/cutPlane.vtk" "$REF/cutPlane_parI.vtk"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

# The graph: the same header and rows, values within the tolerance.
compareGraph() {  # file reference tol [floor of the reference magnitude]
    python3 - "$1" "$2" "$3" "${4:-1e-12}" <<'EOF'
import sys
try:
    a = open(sys.argv[1]).read().splitlines()
except OSError as e:
    sys.exit(f"  {e}")
b = open(sys.argv[2]).read().splitlines()
tol = float(sys.argv[3])
if len(a) != len(b) or a[0] != b[0]:
    sys.exit(f"  {sys.argv[1]}: {len(a)} lines, reference {len(b)}\n  {a[0] if a else ''}\n  {b[0]}")
worst = 0.0
for la, lb in zip(a[1:], b[1:]):
    x, y = la.split(), lb.split()
    if len(x) != len(y):
        sys.exit(f"  row differs:\n  {la}\n  {lb}")
    for u, v in zip(x, y):
        u, v = float(u), float(v)
        worst = max(worst, abs(u - v) / max(abs(v), float(sys.argv[4])))
print(f"  {sys.argv[1].split('/postProcessing/')[-1]}: max relative difference {worst:.3e} (tol {tol:g})")
sys.exit(0 if worst <= tol else 1)
EOF
}

fail=0
c="$WORK/case"
setUp "$c"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$c/log.blockMesh"; exit 1; }
for s in "${SPECS[@]}"; do
    n=${s%%|*}
    (cd "$c" && "$BUILD/vela" foamPostProcess -time 0 -func "${s#*|}" >> log.foamPostProcess 2>&1) ||
        { tail -n 20 "$c/log.foamPostProcess"; exit 1; }
    if compareGraph "$c/postProcessing/$n/0/cutLayerAverage.xy" "$REF/$n.xy" "$TOL"; then
        echo "PASS cutLayerAverage $n"
    else
        echo "FAIL cutLayerAverage $n"; fail=1
    fi
done

for s in "${RAWCUTS[@]}"; do
    n=${s%%|*}
    (cd "$c" && "$BUILD/vela" foamPostProcess -time 0 -func "${s#*|}" >> log.foamPostProcess 2>&1) ||
        { tail -n 20 "$c/log.foamPostProcess"; exit 1; }
    # (interpolated values at wall points: round-off of zero)
    if compareGraph "$c/postProcessing/$n/0/cutPlane.xy" "$REF/rawCut_$n.xy" 1e-12 1e-2; then
        echo "PASS raw cut plane $n"
    else
        echo "FAIL raw cut plane $n"; fail=1
    fi
done
for s in "${CUTS[@]}"; do
    n=${s%%|*}
    (cd "$c" && "$BUILD/vela" foamPostProcess -time 0 -func "${s#*|}" >> log.foamPostProcess 2>&1) ||
        { tail -n 20 "$c/log.foamPostProcess"; exit 1; }
    if cmp "$c/postProcessing/$n/0/cutPlane.vtk" "$REF/cutPlane_$n.vtk"; then
        echo "PASS cutPlane $n (identical)"
    else
        echo "FAIL cutPlane $n"; fail=1
    fi
done

# A cut-plane file: the same text, but numbers of the data sections within
# the tolerance of their field's largest magnitude (round-off of a solver
# run, or of the cellPoint weights with interpolate).
compareVtk() {  # file reference tol
    python3 - "$1" "$2" "$3" <<'EOF'
import sys
try:
    a = open(sys.argv[1]).read().split("\n")
except OSError as e:
    sys.exit(f"  {e}")
b = open(sys.argv[2]).read().split("\n")
tol = float(sys.argv[3])
if len(a) != len(b):
    sys.exit(f"  {len(a)} lines, reference {len(b)}")
data = False
blocks = []
for la, lb in zip(a, b):
    head = lb.split()
    if head and head[0] in ("CELL_DATA", "POINT_DATA"):
        data = True
    if data and len(head) == 4 and head[3] == "float":
        blocks.append([])
    elif data and blocks and la != lb:
        x, y = la.split(), lb.split()
        if len(x) == len(y):
            blocks[-1] += [(float(u), float(v)) for u, v in zip(x, y)]
            continue
    elif data and blocks:
        blocks[-1] += [(float(u), float(u)) for u in la.split()]
        continue
    if la != lb:
        sys.exit(f"  line differs:\n  {la}\n  {lb}")
worst = 0.0
for blk in blocks:
    scale = max((abs(v) for _, v in blk), default=0.0) or 1.0
    worst = max([worst] + [abs(u - v) / scale for u, v in blk])
print(f"  cutPlane.vtk: geometry identical, fields within {worst:.3e} of their largest value (tol {tol:g})")
sys.exit(0 if worst <= tol else 1)
EOF
}
cutTests "$c"
(cd "$c" && "$BUILD/vela" foamPostProcess -time 0 -func cutTests >> log.foamPostProcess 2>&1) ||
    { tail -n 20 "$c/log.foamPostProcess"; exit 1; }
for s in "${CUT_FILE[@]}"; do
    n=${s%%|*}
    if [ "${s#*|}" = identical ]; then
        cmp "$c/postProcessing/cutTests/0/$n.vtk" "$REF/cutPlane_$n.vtk" && echo "PASS cutPlane $n (identical)" ||
            { echo "FAIL cutPlane $n"; fail=1; }
    else
        compareVtk "$c/postProcessing/cutTests/0/$n.vtk" "$REF/cutPlane_$n.vtk" "$TOL" && echo "PASS cutPlane $n" ||
            { echo "FAIL cutPlane $n"; fail=1; }
    fi
done
rm "$c/constant/polyMesh/cellZones"

# The numbers of two field files (internal and boundary values) within tol.
compareFieldFile() {  # file reference.gz tol
    python3 - "$1" "$2" "$3" <<'EOF'
import gzip, re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def values(text):
    return [float(x) for x in num.findall(text[text.index("internalField"):])]
try:
    a = values(open(sys.argv[1]).read())
except (OSError, ValueError) as e:
    sys.exit(f"  {e}")
b = values(gzip.open(sys.argv[2], "rt").read())
if len(a) != len(b):
    sys.exit(f"  {len(a)} numbers, reference {len(b)}")
scale = max(abs(v) for v in b) or 1.0
worst = max(abs(u - v) for u, v in zip(a, b)) / scale
print(f"  max difference {worst:.3e} of the largest value (tol {float(sys.argv[3]):g})")
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
EOF
}
q="$WORK/serial"
setUp "$q"
serialFunctions "$q"
(cd "$q" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
    { tail -n 20 "$q"/log.*; exit 1; }
compareFieldFile "$q/0.01/reconstruct(phi)" "$REF/reconstruct.gz" "$TOL" && echo "PASS reconstruct(phi)" ||
    { echo "FAIL reconstruct(phi)"; fail=1; }
if cmp -s "$q/postProcessing/$SL/0.01/tracks.vtk" "$REF/tracksPatch.vtk"; then
    echo "PASS streamlinesPatch (boundaryRandom seeds, U=reconstruct(phi))"
else
    echo "FAIL streamlinesPatch"; diff "$q/postProcessing/$SL/0.01/tracks.vtk" "$REF/tracksPatch.vtk" | head -4 || true; fail=1
fi

runParallel() {  # dir direction
    parallelFunctions "$1" "$2"
    (cd "$1" && OMP_NUM_THREADS=1 "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np $NP "$BUILD/vela" -parallel -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}
p="$WORK/parallel"
setUp "$p"
(cd "$p" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
runParallel "$p" "0.3 0.2 1"
if compareGraph "$p/postProcessing/par/0.01/cutLayerAverage.xy" "$REF/par.xy" "$PAR_TOL"; then
    echo "PASS cutLayerAverage decomposed on $NP processors"
else
    echo "FAIL cutLayerAverage decomposed on $NP processors"; fail=1
fi
if compareVtk "$p/postProcessing/parCut/0.01/cutPlane.vtk" "$REF/cutPlane_par.vtk" "$PAR_TOL"; then
    echo "PASS cutPlane decomposed on $NP processors"
else
    echo "FAIL cutPlane decomposed on $NP processors"; fail=1
fi
if compareVtk "$p/postProcessing/parCutI/0.01/cutPlane.vtk" "$REF/cutPlane_parI.vtk" "$PAR_TOL"; then
    echo "PASS cutPlane interpolate decomposed on $NP processors"
else
    echo "FAIL cutPlane interpolate decomposed on $NP processors"; fail=1
fi

k="$WORK/control"
setUp "$k"
(cd "$k" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
(cd "$k" && "$BUILD/vela" foamPostProcess -time 0 \
    -func "graphCutLayerAverage(name=default, direction=(0.3 0.2 1.01), nPoints=12, T, U)" > log.foamPostProcess 2>&1)
if compareGraph "$k/postProcessing/default/0/cutLayerAverage.xy" "$REF/default.xy" "$TOL" > "$k/compare.log" 2>&1; then
    cat "$k/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the slab cuts"; fail=1
else
    echo "PASS must-fail control (direction (0.3 0.2 1.01))"
fi

(cd "$k" && "$BUILD/vela" foamPostProcess -time 0 \
    -func "cutPlaneSurface(name=c1, U, T, point=(0.05 0.05 0.03), normal=(1 -1 0.301), interpolate=no)" \
    >> log.foamPostProcess 2>&1)
if cmp -s "$k/postProcessing/c1/0/cutPlane.vtk" "$REF/cutPlane_c1.vtk"; then
    echo "must-fail control PASSED: the comparison cannot see the cut plane"; fail=1
else
    echo "PASS must-fail control (cut plane normal (1 -1 0.301))"
fi

[ "$fail" = 0 ] && echo "== foundation cutLayerAverage validation: PASS" ||
    { echo "== foundation cutLayerAverage validation: FAIL"; exit 1; }

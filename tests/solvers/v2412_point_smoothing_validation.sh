#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's displacementPointSmoothing motion
# solver (`vela moveDynamicMesh`) against stored OpenFOAM v2412 points:
# - badMove: the v2412 tutorial mesh/moveDynamicMesh/badMove (a 5 x 5 x 4
#   box whose corner edge, a meshPoint patch of constant/polyMesh/
#   pointMesh/boundary, is pulled into the box so that cells turn inside
#   out): laplacian smoother, 10 passes, relaxationFactors with the
#   meshQuality checks (the points of failing faces step back towards the
#   previous step's points), slip walls; 10 steps.
# - zoneBlock: the v2412 tutorial mesh/moveDynamicMesh/faceZoneBlock on a
#   coarser mesh (10 x 10 x 10, y grading 10): the points of a faceZone (a
#   meshPoint patch) move with a table, geometricElementTransform smoother
#   (transformationParameter 0.667), 10 passes; 6 steps.
# - pipe: the v2412 tutorial mesh/blockMesh/pipe (a bent pipe meshed by
#   blockMesh onto a curve): every patch slides on the mesh's own surface
#   (surfaceSlipDisplacement, nearest, an OBJ of quads) and the feature
#   edges (meshPoint patches) on its edgeMesh (edgeSlipDisplacement),
#   geometricElementTransform, 1 pass; 10 steps.
# - pipeClip: the same with the laplacian smoother, 3 passes, and the edge
#   moves clipped by a small edgeSlipDisplacement velocity; 3 steps.
# - sphere7: the v2412 tutorial mesh/blockMesh/sphere7 (a sphere meshed by
#   blockMesh onto box222.obj, one cell layer refined by refineHexMesh):
#   multiDisplacement, displacementLaplacian (uniform diffusivity, the cell
#   displacement solved to round-off with PCG) then the laplacian point
#   smoother (10 passes), the patches sliding on box222.obj, the feature
#   edges on its edgeMesh (edgeSlipDisplacement) and the corners pulled to
#   its nearest points (pointAttraction, both meshPoint patches); 5 steps.
# The meshes, their point patches and the pipe's and sphere7's surfaces
# and edgeMeshes are stored as v2412 wrote them (v2412's blockMesh, topoSet,
# surfaceMeshExtract -featureAngle, surfaceFeatureExtract); Vela and v2412
# agree to the last bit; tolerance 1e-12.
# (meshQuality holds v2412's etc/caseDicts/meshQualityDict values.)
# Must-fail controls: badMove with the second relaxation factor 0.7, zoneBlock
# with transformationParameter 0.6, pipeClip with a 10% larger velocity,
# sphere7 with 5 smoother passes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412's environment (WM_PROJECT_DIR)
# rewrites the stored meshes and points.
#
# Usage: tests/solvers/v2412_point_smoothing_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_point_smoothing_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_point_smoothing_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412PointSmoothing"
TOL=${VELA_POINT_SMOOTHING_TOL:-1e-12}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
MESHFILES="points faces owner neighbour boundary faceZones pointMesh/boundary"

header() {  # class object [location]
    printf '/*--------------------------------*- C++ -*----------------------------------*\\\n'
    printf '| =========                 |                                                 |\n'
    printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
    printf '|  \\\\    /   O peration     | Version:  v2412                                 |\n'
    printf '|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n'
    printf '|    \\\\/     M anipulation  |                                                 |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

controlDict() {  # dir endTime
    { header dictionary controlDict
      cat <<EOF2
application moveDynamicMesh;
startFrom startTime; startTime 0; stopAt endTime; endTime $2; deltaT 1;
writeControl timeStep; writeInterval 1; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF2
    } > "$1/system/controlDict"
    { header dictionary fvSchemes
      printf 'ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n'
      printf 'divSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\n'
      printf 'interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n'
    } > "$1/system/fvSchemes"
    { header dictionary fvSolution; printf 'PIMPLE {}\n'; } > "$1/system/fvSolution"
}

slipWalls() {
    for p in minX maxX minY maxY minZ maxZ; do printf '    %s { type slip; }\n' "$p"; done
}

setUpBadMove() {  # dir [relaxationFactors]
    local c=$1 relax=${2:-"1.0 0.8 0.6 0.4 0.2 0.0"}
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant/polyMesh" "$c/system"
    controlDict "$c" 10
    { header dictionary dynamicMeshDict
      cat <<EOF2
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver displacementPointSmoothing;
displacementPointSmoothingCoeffs
{
    pointSmoother laplacian;
    nPointSmootherIter 10;
    relaxationFactors ($relax);
    meshQuality
    {
        maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-13;
        minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05;
        minVolRatio 0.01; minTriangleTwist -1; minEdgeLength -1;
    }
}
EOF2
    } > "$c/constant/dynamicMeshDict"
    { header pointVectorField pointDisplacement
      printf 'dimensions [0 1 0 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      slipWalls
      printf '    boundaryEdges { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (1 -1 0))); }\n}\n'
    } > "$c/0/pointDisplacement"
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices ((-2 -2 -2) (2 -2 -2) (2 2 -2) (-2 2 -2) (-2 -2 2) (2 -2 2) (2 2 2) (-2 2 2));
blocks (hex (0 1 2 3 4 5 6 7) (5 5 4) simpleGrading (1 1 1));
boundary
(
    minX { type patch; faces ((0 4 7 3)); }
    maxX { type patch; faces ((1 2 6 5)); }
    minY { type patch; faces ((0 1 5 4)); }
    maxY { type patch; faces ((3 7 6 2)); }
    minZ { type patch; faces ((0 3 2 1)); }
    maxZ { type patch; faces ((4 5 6 7)); }
);
EOF2
    } > "$c/system/blockMeshDict"
}

setUpZoneBlock() {  # dir [transformationParameter]
    local c=$1 tp=${2:-0.667}
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant/polyMesh" "$c/system"
    controlDict "$c" 6
    { header dictionary dynamicMeshDict
      cat <<EOF2
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver displacementPointSmoothing;
displacementPointSmoothingCoeffs
{
    pointSmoother geometricElementTransform;
    transformationParameter $tp;
    nPointSmootherIter 10;
}
EOF2
    } > "$c/constant/dynamicMeshDict"
    { header pointVectorField pointDisplacement
      printf 'dimensions [0 1 0 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      printf '    movingZone { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (3 (0.2 0 0)) (6 (0 0 0))); }\n'
      printf '    movingZoneEdges { $movingZone; }\n'
      slipWalls
      printf '}\n'
    } > "$c/0/pointDisplacement"
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices ((-2 -2 -2) (2 -2 -2) (2 2 -2) (-2 2 -2) (-2 -2 2) (2 -2 2) (2 2 2) (-2 2 2));
blocks (hex (0 1 2 3 4 5 6 7) (10 10 10) simpleGrading (1 10 1));
boundary
(
    minX { type patch; faces ((0 4 7 3)); }
    maxX { type patch; faces ((1 2 6 5)); }
    minY { type patch; faces ((0 1 5 4)); }
    maxY { type patch; faces ((3 7 6 2)); }
    minZ { type patch; faces ((0 3 2 1)); }
    maxZ { type patch; faces ((4 5 6 7)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary topoSetDict
      cat <<'EOF2'
actions
(
    { name c0; type cellSet; action new; source boxToCell; box (-1 -1 -1) (1 1 1); }
    { name movingZoneFaces; type faceSet; action new; source cellToFace; set c0; option outside; }
    { name movingZone; type faceZoneSet; action new; source setToFaceZone; faceSet movingZoneFaces; }
);
EOF2
    } > "$c/system/topoSetDict"
}

setUpPipe() {  # dir [smoother passes edge-velocity endTime]
    local c=$1 smoother=${2:-geometricElementTransform} passes=${3:-1} vel=${4:-1} end=${5:-10}
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant/polyMesh" "$c/system"
    controlDict "$c" "$end"
    { header dictionary dynamicMeshDict
      cat <<EOF2
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver displacementPointSmoothing;
displacementPointSmoothingCoeffs
{
    pointSmoother $smoother;
    transformationParameter 0.667;
    nPointSmootherIter $passes;
}
EOF2
    } > "$c/constant/dynamicMeshDict"
    { header pointVectorField pointDisplacement
      cat <<EOF2
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    wallsEdges { type edgeSlipDisplacement; file "blockMesh.eMesh"; velocity ($vel $vel $vel); }
    boundaryEdges { \$wallsEdges; }
    sideEdges { \$wallsEdges; }
    ".*"
    {
        type surfaceSlipDisplacement; value uniform (0 0 0); projectMode nearest;
        geometry { box { type triSurfaceMesh; file blockMesh.obj; } }
    }
}
EOF2
    } > "$c/0/pointDisplacement"
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        local t="$WM_PROJECT_DIR/tutorials/mesh/blockMesh/pipe"
        cp "$t/system/blockMeshDict" "$t/system/surfaceFeatureExtractDict" "$c/system/"
        mkdir -p "$c/constant/geometry"
        cp "$WM_PROJECT_DIR/tutorials/resources/geometry/curve2.vtk.gz" "$c/constant/geometry/"
    fi
}

setUpSphere7() {  # dir [passes]
    local c=$1 passes=${2:-10}
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant/polyMesh" "$c/system"
    controlDict "$c" 5
    { header dictionary fvSolution
      printf 'solvers { "cellDisplacement.*" { solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 2000; } }\nPIMPLE {}\n'
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict
      cat <<EOF2
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver multiDisplacement;
solvers
{
    displacementLaplacian { motionSolver displacementLaplacian; diffusivity uniform; }
    displacementPointSmoothing
    {
        motionSolver displacementPointSmoothing;
        pointSmoother laplacian;
        nPointSmootherIter $passes;
    }
}
EOF2
    } > "$c/constant/dynamicMeshDict"
    { header pointVectorField pointDisplacement
      cat <<EOF2
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    "(min|max)(X|Y|Z)"
    {
        type surfaceSlipDisplacement; value uniform (0 0 0); velocity (0.1 0.1 0.1); projectMode nearest;
        geometry { box { type triSurfaceMesh; file box222.obj; } }
    }
    boundaryEdges { type edgeSlipDisplacement; file "box222.eMesh"; velocity (0.1 0.1 0.1); }
    boundaryPoints { type pointAttraction; file "box222.eMesh"; velocity (0.1 0.1 0.1); }
}
EOF2
    } > "$c/0/pointDisplacement"
    { header volVectorField cellDisplacement
      cat <<EOF2
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { "(min|max)(X|Y|Z)" { type cellMotion; value uniform (0 0 0); } }
EOF2
    } > "$c/0/cellDisplacement"
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        local t="$WM_PROJECT_DIR/tutorials/mesh/blockMesh/sphere7"
        cp "$t/system/blockMeshDict" "$t/system/topoSetDict" "$t/system/surfaceFeatureExtractDict" "$c/system/"
        mkdir -p "$c/constant/triSurface"
        cp "$t/constant/triSurface/box222.obj" "$c/constant/triSurface/"
    fi
}

# The v2412 mesh (and its point patches): made by v2412 for the reference,
# otherwise copied from the stored files.
makeMesh() {  # dir case
    local c=$1 name=$2
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1)
        [ "$name" = zoneBlock ] && (cd "$c" && topoSet > log.topoSet 2>&1)
        mkdir -p "$c/constant/triSurface"
        if [ "$name" = sphere7 ]; then
            # refineHexMesh rewrites the fields of 0 (without the point patches).
            (cd "$c" && mv 0 0.keep && topoSet > log.topoSet 2>&1 &&
                refineHexMesh c0 -overwrite > log.refineHexMesh 2>&1 && rm -rf 0 && mv 0.keep 0)
            (cd "$c" && surfaceMeshExtract -featureAngle 45 constant/triSurface/blockMesh.obj \
                > log.surfaceMeshExtract 2>&1)
            (cd "$c" && surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1)
            mkdir -p "$REF/$name"
            for f in box222.obj box222.eMesh; do gzip -9nc "$c/constant/triSurface/$f" > "$REF/$name/$f.gz"; done
        elif [ "$name" = pipe ]; then
            mkdir -p "$REF/$name/pointMesh"
            (cd "$c" && surfaceMeshExtract -featureAngle 50 constant/triSurface/blockMesh.obj \
                > log.surfaceMeshExtract 2>&1)
            (cd "$c" && surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1)
            for f in blockMesh.obj blockMesh.eMesh; do gzip -9nc "$c/constant/triSurface/$f" > "$REF/$name/$f.gz"; done
        elif [ "$name" = badMove ]; then
            (cd "$c" && surfaceMeshExtract -featureAngle 45 -patches '(minX maxY)' constant/triSurface/blockMesh.obj \
                > log.surfaceMeshExtract 2>&1)
        else
            (cd "$c" && surfaceMeshExtract -featureAngle 45 -patches '(ZZZZZZ)' -faceZones '(movingZone)' \
                -extractZonePoints constant/triSurface/blockMesh.obj > log.surfaceMeshExtract 2>&1)
        fi
        mkdir -p "$REF/$name/pointMesh"
        for f in $MESHFILES; do
            [ -f "$c/constant/polyMesh/$f" ] && gzip -9nc "$c/constant/polyMesh/$f" > "$REF/$name/$f.gz"
        done
    else
        mkdir -p "$c/constant/polyMesh/pointMesh"
        for f in $MESHFILES; do
            [ -f "$REF/$name/$f.gz" ] && gunzip -c "$REF/$name/$f.gz" > "$c/constant/polyMesh/$f"
        done
        if [ "$name" = pipe ]; then
            mkdir -p "$c/constant/triSurface"
            for f in blockMesh.obj blockMesh.eMesh; do gunzip -c "$REF/$name/$f.gz" > "$c/constant/triSurface/$f"; done
        elif [ "$name" = sphere7 ]; then
            mkdir -p "$c/constant/triSurface"
            for f in box222.obj box222.eMesh; do gunzip -c "$REF/$name/$f.gz" > "$c/constant/triSurface/$f"; done
        fi
    fi
    rm -f "$c/system/blockMeshDict" "$c/system/topoSetDict" "$c/system/surfaceFeatureExtractDict"
}

run() {  # dir
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$1" && moveDynamicMesh > log.run 2>&1)
    else
        (cd "$1" && "$BUILD/vela" > log.run 2>&1)
    fi
}

compare() {  # dir case times... -> prints the largest difference
    local c=$1 name=$2; shift 2
    python3 - "$c" "$REF/$name" "$@" <<'EOF2'
import gzip, re, sys
def read(text):
    body = text[text.index('}', text.index('FoamFile')) + 1:]
    m = re.search(r'(\d+)\s*\(', body)
    n = int(m.group(1))
    vals = re.findall(r'\(([^()]*)\)', body[m.end() - 1:])[:n]
    return [list(map(float, v.split())) for v in vals]
c, ref = sys.argv[1], sys.argv[2]
worst = 0.0
for t in sys.argv[3:]:
    a = read(open(f'{c}/{t}/polyMesh/points').read())
    b = read(gzip.open(f'{ref}/points.{t}.gz', 'rt').read())
    if len(a) != len(b):
        print(f'{t}: {len(a)} points, reference {len(b)}'); sys.exit(1)
    d = max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q))
    worst = max(worst, d)
print(f'{worst:.3e}')
EOF2
}

fail=0
check() {  # name setup times...  (setup: a command, \$c the case)
    local name=$1 setup=$2; shift 2
    local c="$WORK/$name" mesh=$name
    [ "$name" = pipeClip ] && mesh=pipe
    eval "$setup"
    makeMesh "$c" "$mesh"
    run "$c" || { echo "FAIL $name: the run failed"; tail -5 "$c/log.run"; fail=1; return; }
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        mkdir -p "$REF/$name"
        for t in "$@"; do gzip -9nc "$c/$t/polyMesh/points" > "$REF/$name/points.$t.gz"; done
        echo "wrote $REF/$name"
        return
    fi
    local d
    d=$(compare "$c" "$name" "$@")
    if python3 -c "import sys; sys.exit(0 if float('$d') <= $TOL else 1)"; then
        echo "ok   $name: points within $d of OpenFOAM v2412"
    else
        echo "FAIL $name: points differ by $d (tolerance $TOL)"; fail=1
    fi
}

mustFail() {  # name setup-command times...
    local name=$1 setup=$2; shift 2
    local c="$WORK/$name" mesh=${name%%-*}
    [ "$mesh" = pipeClip ] && mesh=pipe
    eval "$setup"
    makeMesh "$c" "$mesh"
    run "$c" || { echo "ok   $name: the control run fails"; return; }
    local d
    d=$(compare "$c" "${name%%-*}" "$@")
    if python3 -c "import sys; sys.exit(0 if float('$d') > $TOL else 1)"; then
        echo "ok   $name: the control differs by $d"
    else
        echo "FAIL $name: the control matches the reference ($d)"; fail=1
    fi
}

check badMove 'setUpBadMove "$c"' 1 2 5 10
check zoneBlock 'setUpZoneBlock "$c"' 1 3 6
check pipe 'setUpPipe "$c"' 1 10
check pipeClip 'setUpPipe "$c" laplacian 3 0.002 3' 1 3
check sphere7 'setUpSphere7 "$c"' 1 5

# sphere7 decomposed (the tutorial's own run): Vela's decomposePar (the
# point patches split per processor), 2 and 3 ranks, each processor's
# points against the serial v2412 reference (v2412's decomposed run equals
# its serial one to round-off).
checkParallel() {  # name np times...
    local name=$1 np=$2; shift 2
    local c="$WORK/$name"
    setUpSphere7 "$c"
    makeMesh "$c" sphere7
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n' \
        > "$c/system/decomposeParDict"
    printf 'numberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s 1 1); }\n' "$np" "$np" \
        >> "$c/system/decomposeParDict"
    (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) ||
        { echo "FAIL $name: decomposePar failed"; tail -5 "$c/log.decomposePar"; fail=1; return; }
    (cd "$c" && OMP_NUM_THREADS=1 $MPIRUN -np "$np" "$BUILD/vela" -parallel -strict > log.run 2>&1) ||
        { echo "FAIL $name: the run failed"; tail -5 "$c/log.run"; fail=1; return; }
    local d
    d=$(python3 - "$c" "$REF/sphere7" "$np" "$@" <<'EOF2'
import gzip, re, sys
def read(text):
    body = text[text.index('}', text.index('FoamFile')) + 1:]
    m = re.search(r'(\d+)\s*\(', body)
    n = int(m.group(1))
    vals = re.findall(r'\(([^()]*)\)', body[m.end() - 1:])[:n]
    return [list(map(float, v.split())) for v in vals]
def labels(text):
    body = text[text.index('}', text.index('FoamFile')) + 1:]
    m = re.search(r'(\d+)\s*\(', body)
    return list(map(int, body[m.end():body.index(')', m.end())].split()))
c, ref, np = sys.argv[1], sys.argv[2], int(sys.argv[3])
worst = 0.0
for t in sys.argv[4:]:
    b = read(gzip.open(f'{ref}/points.{t}.gz', 'rt').read())
    for p in range(np):
        a = read(open(f'{c}/processor{p}/{t}/polyMesh/points').read())
        addr = labels(open(f'{c}/processor{p}/constant/polyMesh/pointProcAddressing').read())
        d = max(abs(x - y) for i, q in zip(addr, a) for x, y in zip(q, b[i]))
        worst = max(worst, d)
print(f'{worst:.3e}')
EOF2
)
    if python3 -c "import sys; sys.exit(0 if float('$d') <= $TOL else 1)"; then
        echo "ok   $name: processor points within $d of OpenFOAM v2412"
    else
        echo "FAIL $name: processor points differ by $d (tolerance $TOL)"; fail=1
    fi
}
if [ -z "${MAKE_REFERENCE:-}" ] && [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun >/dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    checkParallel sphere7-np2 2 1 5
    checkParallel sphere7-np3 3 1 5
elif [ -z "${MAKE_REFERENCE:-}" ]; then
    echo "== decomposed sphere7 skipped (no mpirun or VELA_SKIP_PARALLEL=1)"
fi
if [ -z "${MAKE_REFERENCE:-}" ]; then
    mustFail badMove-relax "setUpBadMove \"\$c\" '1.0 0.7 0.6 0.4 0.2 0.0'" 1 2 5 10
    mustFail zoneBlock-tp "setUpZoneBlock \"\$c\" 0.6" 1 3 6
    mustFail pipeClip-velocity 'setUpPipe "$c" laplacian 3 0.0022 3' 1 3
    mustFail sphere7-passes 'setUpSphere7 "$c" 5' 1 5
fi
[ $fail = 0 ] && echo "== displacementPointSmoothing matches OpenFOAM v2412"
exit $fail

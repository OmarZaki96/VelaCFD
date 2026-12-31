#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `mpirun vela snappyHexMesh -parallel` castellating per rank, as OpenFOAM
# v2412's parallel snappyHexMesh does: each rank refines its own processor
# mesh (processor faces split from both sides, regions and face-cell waves
# across the processors), the mesh is rebalanced during refinement when
# maxLoadUnbalance asks for it (weights 1 + 7 per cell to refine, before
# the refinement once a rank holds maxLocalCells) and at the end ("Doing
# final balancing"), with fvMeshDistribute's numbering. Synthetic case: a
# 2 m box (10 cells a side) around a sphere "ball" refined to level 2,
# castellatedMesh only. Cases (processors, method, settings):
#   nb     2, hierarchical (2 1 1), maxLoadUnbalance 10: final balancing only
#   bal    2, hierarchical (2 1 1), maxLoadUnbalance 0.10: one rebalance
#   h4     4, hierarchical (2 2 1), defaults (rebalance every iteration)
#   s3     3, simple (3 1 1), defaults
#   local  4, hierarchical (1 2 2), maxLocalCells 1500 (balance, then refine)
#   fsb    4, hierarchical (2 2 1), 12 cells a side: a free-standing baffle
#          merged (its edge counts and the counts summed over the processors)
#   gap    4, hierarchical (2 2 1), ONE cell: two turned boxes (triSurface)
#          0.1 m apart in a gap shell (gapLevel (4 0 5), gapMode outside):
#          processors without cells, gap rays across processor faces (from
#          the lower rank's cell), small-gap refinement, then the refined
#          patch faces and straight-edge points merged over the processors
#   blk    4, hierarchical (2 2 1): the same boxes at level 2 with
#          blockLevel 0 (v2412 gap blocking): the wallPoints walk across
#          processor faces, the cells between the boxes removed over the
#          processor cuts and their exposed faces patched
#   zone   4, hierarchical (2 2 1): the ball a faceZone and a cellZone
#          (inside), zoned across processor faces, final balancing keeping
#          the zoned faces' cells together
#   fsz    3, hierarchical (1 3 1): the ball and a box overlapping it both
#          faceZones without cellZones: free-standing zone faces split into
#          regions and oriented across the processors
#   snap   4, hierarchical (2 2 1): the ball castellated and snapped
#          (displacement smoothing and the scaling back across the
#          processors, processor patch points free to move)
#   sfeat  3, simple (3 1 1): a box (searchableBox) snapped with implicit
#          feature snapping (the faces' normals of a point gathered over the
#          processors, feature edges by their lowest rank)
#   szb    4, hierarchical (2 2 1): the box, and a smaller ball as a
#          faceZone of faceType boundary cutting it: zone baffles made,
#          duplicated non-manifold points and merged back over the
#          processors, implicit feature snapping
#   feat   4, hierarchical (2 2 1): the box as a triangulated surface with its
#          12 edges as explicit features at level 3, castellatedMesh only:
#          the feature particles tracked across the processor faces
#   fsnap  3, simple (3 1 1): "feat" at level 2, snapped with explicit and
#          multi-region feature snapping (feature attractors per processor,
#          baffle edges and reverse attraction over the processors)
#   layers 4, hierarchical (2 2 1): "snap" with 3 layers on the ball and 2 on
#          the outer walls (layers truncated where they meet), the final
#          balancing after the layers
#   ltrunc 4, hierarchical (2 2 1): "layers" with thicker layers and
#          maxNonOrtho 20: extrusion removed at faces in error over several
#          layer iterations (stopping at processor boundaries), errorReduction
#          0, the final check across the processor faces
#   lpart  6, hierarchical (6 1 1): "snap" with a smaller ball near +x and 3
#          layers on it only, so a processor holds no layer faces (it still
#          takes part in the layer addition: the counts are over all
#          processors)
#   lout   "lpart" in two outer layer iterations (nOuterIter 2): the layers
#          to add and the layers added counted over all processors
#   hitlv  4, hierarchical (2 2 1), 8 cells a side: the ball at levels 1-3
#          and a box at 1-2 with its edges at level 2. A ray that hits the
#          box before the ball (sorted by hit position) gets the box's level
#          for both hits, as OpenFOAM's in-place reorder of the levels gives:
#          one cell next to the box is not refined for curvature
#   fsbx   4, hierarchical (2 2 1), 13 cells a side, snapped: a box
#          (searchableBox) beside the zoned ball and a refinement box: the
#          free-standing baffles' planarity test takes the box's face normals
# The log from "Create time" on (timings masked) and every polyMesh file of
# every processor (from the FoamFile line) must be identical to OpenFOAM
# v2412's (tests/utilities/data/snappyHexMeshParallelRank2412).
# Must-fail controls: "bal", "blk", "zone", "snap" and "layers" meshed by the serial approximation
# (VELA_SNAPPY_PARALLEL_SERIAL=1: the serial mesher, decomposed again) must
# FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference (with
# SCOTCH_PTHREAD_NUMBER=1: OpenFOAM's Scotch on several threads splits
# differently each run; sc4 and scl balance with scotch).
#
# Usage: tests/utilities/snappy_hex_mesh_parallel_rank_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "snappy_hex_mesh_parallel_rank_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: snappy_hex_mesh_parallel_rank_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
VELA=$BUILD/vela
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
HERE=$(cd "$(dirname "$0")" && pwd)
REF=$HERE/data/snappyHexMeshParallelRank2412
export VELA_SOLVER_SELECTION=exact
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
# topo: useTopologicalSnapDetection false, so a trial snap decides the
# problem cells; its checks count across processors, processor faces are
# marked too, and a processor point moved on one side only is synced
# (topocontrol: the per-processor form, must not match). mwalk: layers
# with nMedialAxisIter 2; the walk's points are synced after its last
# step (mwcontrol without that sync). rgap: a region entry without
# gapLevel keeps the surface's gapLevel and gapMode, as from v2212
# (rgcontrol resets it, as v1912-v2206).
CASES="nb bal h4 s3 local fsb gap blk zone fsz snap sfeat szb feat fsnap layers ltrunc lpart lout leak sc4 scl hitlv fsbx topo mwalk rgap"
# v2606 cases (v2606 headers; their references from OpenFOAM v2606 with
# MAKE_REFERENCE=2606): l26 is ltrunc, where v2606 combines the processor
# copies of the displacement differently (setDisplacement's GREAT and
# minMagSqrEqOp after the other patches' conditions, scaleMesh's
# maxMagSqrEqOp on whole vectors).
CASES26="l26"
HDRV=v2412

header() {  # object
    printf '%s\n' '/*--------------------------------*- C++ -*----------------------------------*\' \
        "|  \\\\    /   O peration     | Version:  $HDRV                                 |" \
        '\*---------------------------------------------------------------------------*/'
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object %s;\n}\n' "$1"
}

make_case() {  # dir, processors, method, n, castellation settings [, cells a side]
    local d=$1
    rm -rf "$d" && mkdir -p "$d/system" "$d/constant"
    { header controlDict; cat << 'E'
application snappyHexMesh; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 12; timeFormat general; timePrecision 6;
E
    } > "$d/system/controlDict"
    { header fvSchemes; cat << 'E'
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }
E
    } > "$d/system/fvSchemes"
    { header fvSolution; } > "$d/system/fvSolution"
    { header decomposeParDict; echo "numberOfSubdomains $2; method $3; coeffs { n ($4); }"; } > "$d/system/decomposeParDict"
    local n=${6:-10}
    { header blockMeshDict; cat << E
vertices ((-1 -1 -1) (1 -1 -1) (1 1 -1) (-1 1 -1) (-1 -1 1) (1 -1 1) (1 1 1) (-1 1 1));
blocks (hex (0 1 2 3 4 5 6 7) ($n $n $n) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
E
    } > "$d/system/blockMeshDict"
    { header snappyHexMeshDict; cat << E
castellatedMesh true; snap ${SNAP:-false}; addLayers false;
geometry { ball { type sphere; centre (0.13 0.07 0.05); radius 0.55; } }
castellatedMeshControls
{
    $5
    nCellsBetweenLevels 2; features ();
    refinementSurfaces { ball { level (2 2); } }
    resolveFeatureAngle 30; refinementRegions { }
    locationInMesh (0.91 0.93 0.97); allowFreeStandingZoneFaces true;
}
snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 30; nRelaxIter 5; }
addLayersControls { relativeSizes true; layers { } expansionRatio 1.0; finalLayerThickness 0.3; minThickness 0.1; nGrow 0;
    featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10;
    maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90; nBufferCellsNoExtrude 0;
    nLayerIter 50; }
meshQualityControls { maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-13;
    minTetQuality 1e-30; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.02; minVolRatio 0.01;
    minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; }
mergeTolerance 1e-6;
E
    } > "$d/system/snappyHexMeshDict"
}

gap_case() {  # dir: the two boxes and the gap shell
    mkdir -p "$1/constant/triSurface"
    python3 - "$1" << 'PY'
import math, re, sys
d = sys.argv[1]
ca, sa, cb, sb = math.cos(math.radians(30)), math.sin(math.radians(30)), math.cos(math.radians(20)), math.sin(math.radians(20))
def place(x, y, z):  # turned 30 degrees about z, then 20 about y, and moved
    x, y = x * ca - y * sa, x * sa + y * ca
    x, z = x * cb - z * sb, x * sb + z * cb
    return (x + 0.013, y + 0.021, z + 0.017)
v, f = [], []
for x0, x1 in ((-0.6, -0.05), (0.05, 0.6)):
    b = len(v)
    for z in (-0.5, 0.5):
        for y in (-0.5, 0.5):
            for x in (x0, x1):
                v.append(place(x, y, z))
    for q in ((0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)):
        f.append((b + q[0], b + q[1], b + q[2]))
        f.append((b + q[0], b + q[2], b + q[3]))
with open(d + '/constant/triSurface/boxes.obj', 'w') as o:
    for p in v:
        o.write('v %.6f %.6f %.6f\n' % p)
    for t in f:
        o.write('f %d %d %d\n' % (t[0] + 1, t[1] + 1, t[2] + 1))
p = d + '/system/snappyHexMeshDict'
s = open(p).read()
s = re.sub(r'geometry \{[^\n]*\}\n', 'geometry { boxes.obj { type triSurfaceMesh; } all { type box; min (-5 -5 -5); max (5 5 5); } }\n', s)
s = s.replace('nCellsBetweenLevels 2;', 'nCellsBetweenLevels 1;')
s = s.replace('refinementSurfaces { ball { level (2 2); } }', 'refinementSurfaces { boxes.obj { level (0 0); } }')
s = s.replace('refinementRegions { }', 'refinementRegions { all { mode inside; levels ((10000 0)); gapLevel (4 0 5); gapMode outside; } }')
open(p, 'w').write(s)
PY
}
leak_case() {  # dir: a turned box with a square hole, a location outside it, hole closure
    mkdir -p "$1/constant/triSurface"
    python3 - "$1" << 'PY'
import math, re, sys
d = sys.argv[1]
c, s_ = math.cos(math.radians(17)), math.sin(math.radians(17))
def place(x, y, z):  # turned 17 degrees about z and moved
    return (x * c - y * s_ + 0.031, x * s_ + y * c + 0.017, z + 0.023)
n, h = 4, 0.55
v, f = {}, []
def vid(p):
    k = tuple(round(x, 9) for x in p)
    if k not in v:
        v[k] = len(v)
    return v[k]
for ax in range(3):
    for side in (-1, 1):
        for i in range(n):
            for j in range(n):
                if ax == 0 and side == 1 and i == 1 and j == 2:
                    continue  # the hole
                q = []
                for a, b in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)):
                    u, w = -h + 2 * h * a / n, -h + 2 * h * b / n
                    pt = [0.0, 0.0, 0.0]
                    pt[ax], pt[(ax + 1) % 3], pt[(ax + 2) % 3] = side * h, u, w
                    q.append(vid(tuple(pt)))
                if side < 0:
                    q.reverse()
                f.append((q[0], q[1], q[2]))
                f.append((q[0], q[2], q[3]))
with open(d + '/constant/triSurface/vessel.obj', 'w') as o:
    for p in sorted(v, key=v.get):
        o.write('v %.6f %.6f %.6f\n' % place(*p))
    for t in f:
        o.write('f %d %d %d\n' % (t[0] + 1, t[1] + 1, t[2] + 1))
p = d + '/system/snappyHexMeshDict'
s = open(p).read()
s = re.sub(r'geometry \{[^\n]*\}\n', 'geometry { vessel.obj { type triSurfaceMesh; } }\n', s)
s = s.replace('refinementSurfaces { ball { level (2 2); } }', 'refinementSurfaces { vessel.obj { level (2 2); } }')
s = s.replace('locationInMesh (0.91 0.93 0.97);', 'locationInMesh (-0.11 0.13 0.07); locationsOutsideMesh ((0.91 -0.93 0.97)); useLeakClosure true;')
s = s.replace('mergeTolerance 1e-6;', 'mergeTolerance 1e-6;\nsetFormat ensight;')
open(p, 'w').write(s)
PY
}
zone_case() {  # case dir, extra geometry, extra surface: zoned surfaces
    python3 - "$1/system/snappyHexMeshDict" "$2" "$3" "$4" << 'PY'
import sys
p, geo, ball, extra = sys.argv[1:]
s = open(p).read()
s = s.replace('geometry { ball', 'geometry { %s ball' % geo)
s = s.replace('refinementSurfaces { ball { level (2 2); } }', 'refinementSurfaces { ball { level (2 2); %s } %s }' % (ball, extra))
open(p, 'w').write(s)
PY
}
LIMITS="maxLocalCells 100000; maxGlobalCells 2000000; minRefinementCells 0;"
setup() {  # case -> its directory, made
    local d=$WORK/$1
    case $1 in *26) HDRV=v2606 ;; *) HDRV=v2412 ;; esac
    case $1 in
        nb) make_case "$d" 2 hierarchical "2 1 1" "$LIMITS maxLoadUnbalance 10;" ;;
        bal | control) make_case "$d" 2 hierarchical "2 1 1" "$LIMITS maxLoadUnbalance 0.10;" ;;
        h4) make_case "$d" 4 hierarchical "2 2 1" "$LIMITS" ;;
        sc4 | sccontrol) make_case "$d" 4 scotch "2 2 1" "$LIMITS" ;;
        topo | topocontrol)  # useTopologicalSnapDetection false: a trial snap, checked across processors
            SNAP=true make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            sed -i -e 's/allowFreeStandingZoneFaces true;/allowFreeStandingZoneFaces true; useTopologicalSnapDetection false;/' \
                -e 's/minDeterminant 0.001;/minDeterminant 0.6;/' "$d/system/snappyHexMeshDict"
            ;;
        mwalk | mwcontrol)  # layers with the medial-axis walk limited (nMedialAxisIter)
            SNAP=true make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            sed -i -e 's/addLayers false;/addLayers true;/' \
                -e 's/layers { }/layers { ball { nSurfaceLayers 2; } }/' \
                -e 's/minMedialAxisAngle 90;/minMedialAxisAngle 90; nMedialAxisIter 2;/' "$d/system/snappyHexMeshDict"
            ;;
        rgap | rgcontrol)  # a region entry without gapLevel keeps the surface's (v2212+)
            make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            sed -i 's/ball { level (2 2); }/ball { level (2 2); gapLevel (4 0 3); gapMode outside; regions { region0 { level (2 2); } } }/' \
                "$d/system/snappyHexMeshDict"
            ;;
        scl)
            SNAP=true make_case "$d" 4 scotch "2 2 1" "$LIMITS"
            sed -i -e 's/addLayers false;/addLayers true;/' \
                -e 's/layers { }/layers { ball { nSurfaceLayers 3; } "walls.*" { nSurfaceLayers 2; } }/' \
                "$d/system/snappyHexMeshDict"
            ;;
        s3) make_case "$d" 3 simple "3 1 1" "$LIMITS" ;;
        fsb) make_case "$d" 4 hierarchical "2 2 1" "$LIMITS" 12 ;;
        local) make_case "$d" 4 hierarchical "1 2 2" "maxLocalCells 1500; maxGlobalCells 2000000; minRefinementCells 0;" ;;
        gap)
            make_case "$d" 4 hierarchical "2 2 1" "$LIMITS" 1
            gap_case "$d"
            ;;
        blk | bcontrol)
            make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            gap_case "$d"
            sed -i -e "s/boxes.obj { level (0 0); }/boxes.obj { level (2 2); blockLevel ${BLK:-0}; }/" \
                -e 's/refinementRegions { all .*} } }/refinementRegions { }/' "$d/system/snappyHexMeshDict"
            ;;
        leak | lkcontrol)
            make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            leak_case "$d"
            ;;
        zone | zcontrol)
            make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            zone_case "$d" "" "faceZone ballZone; cellZone ballCells; cellZoneInside inside;" ""
            ;;
        fsz)
            make_case "$d" 3 hierarchical "1 3 1" "$LIMITS"
            zone_case "$d" "bx { type searchableBox; min (-0.3 -0.2 -0.1); max (0.35 0.3 0.4); }" \
                "faceZone ballZone;" "bx { level (1 1); faceZone bxZone; }"
            ;;
        feat)
            make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            feature_case "$d"
            ;;
        fsnap)
            SNAP=true make_case "$d" 3 simple "3 1 1" "$LIMITS"
            feature_case "$d" 2
            ;;
        snap | scontrol) SNAP=true make_case "$d" 4 hierarchical "2 2 1" "$LIMITS" ;;
        lpart | lout)
            SNAP=true make_case "$d" 6 hierarchical "6 1 1" "$LIMITS"
            [ "$1" = lout ] && sed -i 's/nLayerIter 50;/nLayerIter 50; nOuterIter 2;/' "$d/system/snappyHexMeshDict"
            sed -i -e 's/addLayers false;/addLayers true;/' \
                -e 's/layers { }/layers { ball { nSurfaceLayers 3; } }/' \
                -e 's/centre (0.13 0.07 0.05); radius 0.55;/centre (0.62 0.07 0.05); radius 0.3;/' \
                "$d/system/snappyHexMeshDict"
            ;;
        layers | lcontrol)
            SNAP=true make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            sed -i -e 's/addLayers false;/addLayers true;/' \
                -e 's/layers { }/layers { ball { nSurfaceLayers 3; } "walls.*" { nSurfaceLayers 2; } }/' \
                "$d/system/snappyHexMeshDict"
            ;;
        ltrunc | l26)
            SNAP=true make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            sed -i -e 's/addLayers false;/addLayers true;/' \
                -e 's/layers { }/layers { ball { nSurfaceLayers 3; } "walls.*" { nSurfaceLayers 2; } }/' \
                -e 's/maxNonOrtho 65;/maxNonOrtho 20;/' -e 's/finalLayerThickness 0.3;/finalLayerThickness 0.5;/' \
                "$d/system/snappyHexMeshDict"
            ;;
        fsbx)
            SNAP=true make_case "$d" 4 hierarchical "2 2 1" "$LIMITS" 13
            python3 - "$d/system/snappyHexMeshDict" << 'PY'
import sys
p = sys.argv[1]
s = open(p).read()
s = s.replace('radius 0.55; } }', 'radius 0.55; } bx { type searchableBox; min (-0.83 -0.71 -0.67); max (-0.31 0.29 0.42); } '
              'ireg { type searchableBox; min (0.2 -0.3 -0.4); max (0.7 0.5 0.3); } }')
s = s.replace('refinementSurfaces { ball { level (2 2); } }', 'refinementSurfaces { ball { level (2 2); faceZone ballZone; '
              'cellZone ballCells; cellZoneInside inside; } bx { level (1 1); } }')
s = s.replace('refinementRegions { }', 'refinementRegions { ireg { mode inside; levels ((1e15 2)); } }')
open(p, 'w').write(s)
PY
            ;;
        hitlv)
            make_case "$d" 4 hierarchical "2 2 1" "$LIMITS" 8
            hitlv_case "$d"
            ;;
        sfeat)
            SNAP=true make_case "$d" 3 simple "3 1 1" "$LIMITS"
            box_case "$d" ""
            ;;
        szb)
            SNAP=true make_case "$d" 4 hierarchical "2 2 1" "$LIMITS"
            box_case "$d" "faceZone ballZone; faceType boundary;"
            ;;
    esac
}
box_case() {  # case dir, ball surface entries ("" for no ball): the box, implicit features
    python3 - "$1/system/snappyHexMeshDict" "$2" << 'PY'
import sys
p, ball = sys.argv[1:]
s = open(p).read()
s = s.replace('geometry { ball', 'geometry { bx { type searchableBox; min (-0.43 -0.37 -0.41); max (0.47 0.39 0.45); } ball')
if ball:
    s = s.replace('ball { type sphere; centre (0.13 0.07 0.05); radius 0.55; }', 'ball { type sphere; centre (0.53 0.47 0.45); radius 0.3; }')
    surf = 'bx { level (2 2); } ball { level (2 2); %s }' % ball
else:
    surf = 'bx { level (2 2); }'
s = s.replace('refinementSurfaces { ball { level (2 2); } }', 'refinementSurfaces { %s }' % surf)
s = s.replace('nRelaxIter 5; }', 'nRelaxIter 5; nFeatureSnapIter 10; implicitFeatureSnap true; explicitFeatureSnap false; }')
open(p, 'w').write(s)
PY
}
feature_case() {  # case dir [level]: box.stl and its edges (box.eMesh) at level 3
    mkdir -p "$1/constant/triSurface"
    python3 - "$1" "${2:-3}" << 'PY'
import sys
d, level = sys.argv[1:]
x0, x1, y0, y1, z0, z1 = -0.43, 0.47, -0.37, 0.39, -0.41, 0.45
P = {'a': (x0, y0, z0), 'b': (x0, y1, z0), 'c': (x1, y1, z0), 'd': (x1, y0, z0),
     'e': (x0, y0, z1), 'f': (x1, y0, z1), 'g': (x1, y1, z1), 'h': (x0, y1, z1)}
tris = [('0 0 -0.684', 'abc'), ('0 0 -0.684', 'acd'), ('0 0 0.684', 'efg'), ('0 0 0.684', 'egh'),
        ('0 -0.774 0', 'adf'), ('0 -0.774 0', 'afe'), ('0 0.774 0', 'bhg'), ('0 0.774 0', 'bgc'),
        ('-0.6536 0 0', 'aeh'), ('-0.6536 0 0', 'ahb'), ('0.6536 0 0', 'dcg'), ('0.6536 0 0', 'dgf')]
with open(d + '/constant/triSurface/box.stl', 'w') as o:
    o.write('solid box\n')
    for n, t in tris:
        o.write(' facet normal %s\n  outer loop\n' % n)
        for v in t:
            o.write('   vertex %.6f %.6f %.6f\n' % P[v])
        o.write('  endloop\n endfacet\n')
    o.write('endsolid box\n')
pts = [P[v] for v in 'abcdefgh']
edges = [(1, 2), (0, 1), (3, 0), (2, 3), (4, 5), (5, 6), (6, 7), (7, 4), (3, 5), (4, 0), (1, 7), (6, 2)]
with open(d + '/constant/triSurface/box.eMesh', 'w') as o:
    o.write('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       featureEdgeMesh;\n'
            '    location    "constant/triSurface";\n    object      box.eMesh;\n}\n\n')
    o.write('%d(%s)\n\n' % (len(pts), ' '.join('(%g %g %g)' % q for q in pts)))
    o.write('%d\n(\n%s)\n' % (len(edges), ''.join('(%d %d)\n' % e for e in edges)))
p = d + '/system/snappyHexMeshDict'
s = open(p).read()
s = s.replace('geometry { ball', 'geometry { box.stl { type triSurfaceMesh; name bx; } ball')
s = s.replace('refinementSurfaces { ball { level (2 2); } }', 'refinementSurfaces { bx { level (2 2); } }')
s = s.replace('features ();', 'features ( { file "box.eMesh"; level %s; } );' % level)
s = s.replace('nRelaxIter 5; }', 'nRelaxIter 5; nFeatureSnapIter 10; implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap true; }')
open(p, 'w').write(s)
PY
}
hitlv_case() {  # case dir: the ball at levels 1-3 and a box (fb.stl) at 1-2 with its edges at level 2
    mkdir -p "$1/constant/triSurface"
    python3 - "$1" << 'PY'
import sys
d = sys.argv[1]
x0, x1, y0, y1, z0, z1 = 0.11, 0.73, -0.69, -0.13, -0.41, 0.37
P = {'a': (x0, y0, z0), 'b': (x0, y1, z0), 'c': (x1, y1, z0), 'd': (x1, y0, z0),
     'e': (x0, y0, z1), 'f': (x1, y0, z1), 'g': (x1, y1, z1), 'h': (x0, y1, z1)}
tris = ['abc', 'acd', 'efg', 'egh', 'adf', 'afe', 'bhg', 'bgc', 'aeh', 'ahb', 'dcg', 'dgf']
with open(d + '/constant/triSurface/fb.stl', 'w') as o:
    o.write('solid fb\n')
    for t in tris:
        A, B, C = (P[v] for v in t)
        u = [B[i] - A[i] for i in range(3)]
        v = [C[i] - A[i] for i in range(3)]
        n = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
        o.write(' facet normal %g %g %g\n  outer loop\n' % n)
        for q in (A, B, C):
            o.write('   vertex %.6f %.6f %.6f\n' % q)
        o.write('  endloop\n endfacet\n')
    o.write('endsolid fb\n')
pts = [P[v] for v in 'abcdefgh']
edges = [(1, 2), (0, 1), (3, 0), (2, 3), (4, 5), (5, 6), (6, 7), (7, 4), (3, 5), (4, 0), (1, 7), (6, 2)]
with open(d + '/constant/triSurface/fb.eMesh', 'w') as o:
    o.write('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       featureEdgeMesh;\n'
            '    location    "constant/triSurface";\n    object      fb.eMesh;\n}\n\n')
    o.write('%d(%s)\n\n' % (len(pts), ' '.join('(%g %g %g)' % q for q in pts)))
    o.write('%d\n(\n%s)\n' % (len(edges), ''.join('(%d %d)\n' % e for e in edges)))
p = d + '/system/snappyHexMeshDict'
s = open(p).read()
s = s.replace('geometry { ball { type sphere; centre (0.13 0.07 0.05); radius 0.55; } }',
              'geometry { ball { type sphere; centre (0.13 0.07 0.05); radius 0.55; } fb.stl { type triSurfaceMesh; name fb; } }')
s = s.replace('refinementSurfaces { ball { level (2 2); } }', 'refinementSurfaces { ball { level (1 3); } fb { level (1 2); } }')
s = s.replace('features ();', 'features ( { file "fb.eMesh"; level 2; } );')
open(p, 'w').write(s)
PY
}
nprocs() { sed -n 's/^numberOfSubdomains \([0-9]*\);.*/\1/p' "$1/system/decomposeParDict"; }

logpart() {  # log -> from "Create time", timings and the case path masked
    local dir
    dir=$(cd "$(dirname "$1")" && pwd)
    sed -n '/^Create time/,$p' "$1" | sed "s|$dir|CASE|g" |
        sed -E 's/ in = [0-9.e+-]+ s(\.?)$/ in = T s\1/; s/^(ExecutionTime|ClockTime|TotalTime) = .*/\1 = T/' |
        grep -v '^Memory per-node'  # (v2606; Vela leaves it out)
}
outputs() {  # case dir -> the processor polyMesh files and the leak/closure output (relative)
    (cd "$1" && find processor*/constant/polyMesh -type f | sort && if [ -d postProcessing ]; then find postProcessing -type f | sort; fi)
}
body() { case $1 in */postProcessing/*) cat "$1" ;; *) sed -n '/^FoamFile/,$p' "$1" ;; esac; }
run() {  # tools prefix ("" for OpenFOAM), case dir
    (cd "$2" && ${1}blockMesh > log.blockMesh 2>&1 && ${1}decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np "$(nprocs "$2")" ${1}snappyHexMesh -parallel -overwrite > log.snappyHexMesh 2>&1)
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v snappyHexMesh > /dev/null || { echo "OpenFOAM is not sourced"; exit 1; }
    mkdir -p "$REF"
    [ "$MAKE_REFERENCE" = 2606 ] && list=$CASES26 || list=$CASES
    for c in $list; do
        rm -rf "${REF:?}/$c"
        setup "$c"
        d=$WORK/$c R=$REF/$c
        mkdir -p "$R"
        run "" "$d" || { echo "OpenFOAM failed"; tail -5 "$d/log.snappyHexMesh"; exit 1; }
        logpart "$d/log.snappyHexMesh" | gzip -9n > "$R/log.gz"
        outputs "$d" > "$R/files"
        while read -r f; do
            mkdir -p "$R/$(dirname "$f")"
            body "$d/$f" | gzip -9n > "$R/$f.gz"
        done < "$R/files"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir, reference case
    local r=0 f R=$REF/$2
    cmp -s <(gunzip -c "$R/log.gz") <(logpart "$1/log.snappyHexMesh") ||
        { echo "  log differs:"; diff <(gunzip -c "$R/log.gz") <(logpart "$1/log.snappyHexMesh") | head -6; r=1; }
    cmp -s "$R/files" <(outputs "$1") || { echo "  written files differ"; r=1; }
    while read -r f; do
        cmp -s <(gunzip -c "$R/$f.gz") <(body "$1/$f" 2> /dev/null) || { echo "  $f differs"; r=1; }
    done < "$R/files"
    return $r
}

V="$BUILD/vela "
fail=0
for c in $CASES $CASES26; do
    setup "$c"
    if run "$V" "$WORK/$c" && compare "$WORK/$c" "$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -3 "$WORK/$c/log.snappyHexMesh"; fail=1
    fi
done
setup control
if VELA_SNAPPY_PARALLEL_SERIAL=1 run "$V" "$WORK/control" && compare "$WORK/control" bal > /dev/null; then
    echo "FAIL control (the serial approximation) matched"; fail=1
else
    echo "control (the serial approximation) FAILED as expected"
fi
setup zcontrol
if VELA_SNAPPY_PARALLEL_SERIAL=1 run "$V" "$WORK/zcontrol" && compare "$WORK/zcontrol" zone > /dev/null; then
    echo "FAIL zcontrol (the serial approximation, zoned) matched"; fail=1
else
    echo "zcontrol (the serial approximation, zoned) FAILED as expected"
fi
setup scontrol
if VELA_SNAPPY_PARALLEL_SERIAL=1 run "$V" "$WORK/scontrol" && compare "$WORK/scontrol" snap > /dev/null; then
    echo "FAIL scontrol (the serial approximation, snapped) matched"; fail=1
else
    echo "scontrol (the serial approximation, snapped) FAILED as expected"
fi
setup bcontrol
if VELA_SNAPPY_PARALLEL_SERIAL=1 run "$V" "$WORK/bcontrol" && compare "$WORK/bcontrol" blk > /dev/null; then
    echo "FAIL bcontrol (the serial approximation, gap blocking) matched"; fail=1
else
    echo "bcontrol (the serial approximation, gap blocking) FAILED as expected"
fi
setup sccontrol
if VELA_SNAPPY_PARALLEL_SERIAL=1 run "$V" "$WORK/sccontrol" && compare "$WORK/sccontrol" sc4 > /dev/null; then
    echo "FAIL sccontrol (the serial approximation, scotch) matched"; fail=1
else
    echo "sccontrol (the serial approximation, scotch) FAILED as expected"
fi
setup lkcontrol
if VELA_SNAPPY_PARALLEL_SERIAL=1 run "$V" "$WORK/lkcontrol" && compare "$WORK/lkcontrol" leak > /dev/null; then
    echo "FAIL lkcontrol (the serial approximation, hole closure) matched"; fail=1
else
    echo "lkcontrol (the serial approximation, hole closure) FAILED as expected"
fi
setup lcontrol
if VELA_SNAPPY_PARALLEL_SERIAL=1 run "$V" "$WORK/lcontrol" && compare "$WORK/lcontrol" layers > /dev/null; then
    echo "FAIL lcontrol (the serial approximation, with layers) matched"; fail=1
else
    echo "lcontrol (the serial approximation, with layers) FAILED as expected"
fi
setup topocontrol
if VELA_SNAPPY_GEOMETRIC_LOCAL=1 run "$V" "$WORK/topocontrol" && compare "$WORK/topocontrol" topo > /dev/null; then
    echo "FAIL topocontrol (the trial snap checked per processor) matched"; fail=1
else
    echo "topocontrol (the trial snap checked per processor) FAILED as expected"
fi
setup mwcontrol
if VELA_SNAPPY_WAVE_NO_FINAL_SYNC=1 run "$V" "$WORK/mwcontrol" && compare "$WORK/mwcontrol" mwalk > /dev/null; then
    echo "FAIL mwcontrol (no point sync after the last walk step) matched"; fail=1
else
    echo "mwcontrol (no point sync after the last walk step) FAILED as expected"
fi
setup rgcontrol
if VELA_SNAPPY_REGION_GAP_RESET=1 run "$V" "$WORK/rgcontrol" && compare "$WORK/rgcontrol" rgap > /dev/null; then
    echo "FAIL rgcontrol (region entries without the surface's gapLevel) matched"; fail=1
else
    echo "rgcontrol (region entries without the surface's gapLevel) FAILED as expected"
fi
# (v2412's combination of the copies, the ltrunc run, is not v2606's)
if compare "$WORK/ltrunc" l26 > /dev/null; then
    echo "FAIL l26control (v2412's ltrunc mesh) matched v2606's"; fail=1
else
    echo "l26control (v2412's ltrunc mesh against v2606's) FAILED as expected"
fi
# v19: h4 as a v1912 case. v1912's decomposed snappyHexMesh is not ported,
# so it must take the serial mesher, decomposed again, with its notice.
setup h4
d=$WORK/v19
rm -rf "$d" && cp -r "$WORK/h4" "$d" && rm -rf "$d"/processor* "$d"/log.*
sed -i 's/Version:  v2412/Version:  v1912/' "$d"/system/*
if (cd "$d" && ${V}blockMesh > log.blockMesh 2>&1 && ${V}decomposePar > log.decomposePar 2>&1 &&
    $MPIRUN -np "$(nprocs "$d")" ${V}snappyHexMesh -parallel -overwrite > log.snappyHexMesh 2>&1) &&
    grep -q "serial mesh, decomposed again" "$d/log.snappyHexMesh"; then
    echo "PASS v19 (v1912 case meshed by the serial mesher, with its notice)"
else
    echo "FAIL v19: a v1912 case was meshed on each processor (or failed)"; tail -3 "$d/log.snappyHexMesh"; fail=1
fi
# gz: h4 with writeCompression on. decomposePar writes compressed
# *ProcAddressing.gz files; snappyHexMesh must remove them with the old mesh
# (stale addressing would reconstruct wrongly).
setup h4
d=$WORK/gz
rm -rf "$d" && cp -r "$WORK/h4" "$d" && rm -rf "$d"/processor* "$d"/log.*
sed -i 's/writePrecision 12;/writePrecision 12; writeCompression on;/' "$d/system/controlDict"
if (cd "$d" && ${V}blockMesh > log.blockMesh 2>&1 && ${V}decomposePar > log.decomposePar 2>&1); then
    nGz=$(ls "$d"/processor*/constant/polyMesh/*ProcAddressing.gz 2> /dev/null | wc -l)
    if [ "$nGz" -eq 0 ]; then
        echo "FAIL gz: decomposePar wrote no compressed addressing (the check would test nothing)"; fail=1
    elif (cd "$d" && $MPIRUN -np "$(nprocs "$d")" ${V}snappyHexMesh -parallel -overwrite > log.snappyHexMesh 2>&1) &&
        [ "$(ls "$d"/processor*/constant/polyMesh/*ProcAddressing* 2> /dev/null | wc -l)" -eq 0 ]; then
        echo "PASS gz ($nGz compressed addressing files removed)"
    else
        echo "FAIL gz: addressing files left beside the new mesh"; ls "$d"/processor0/constant/polyMesh; fail=1
    fi
else
    echo "FAIL gz: blockMesh or decomposePar failed"; fail=1
fi
[ $fail = 0 ] && echo "snappyHexMeshParallelRank2412 validation PASSED" ||
    { echo "snappyHexMeshParallelRank2412 validation FAILED"; exit 1; }

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela snappyHexMesh -parallel` and the per-processor `-parallel` of
# topoSet, checkMesh and patchSummary on an OpenFOAM v2412 case. VelaCFD
# meshes a decomposed case serially and decomposes the result again with
# the case's decomposeParDict, so the processor meshes must be identical
# (every polyMesh file, addressing and level field, from the FoamFile line)
# to the ones of the serial route on the case's own mesh: snappyHexMesh
# -overwrite, decomposePar -force; and the undecomposed case must hold the
# serial mesh. (OpenFOAM v2412 builds its reference for
# the tutorials the same way; its own decomposed snappyHexMesh balances and
# meshes each processor and gives a slightly different mesh.) Synthetic
# case: a 1.6 m box (12 cells a side) around a searchableSphere "ball"
# refined to level 2, castellated and snapped, 4 processors (hierarchical
# 2 2 1), also with -fileHandler collated (processors4/, compared block by
# block). topoSet -parallel (a boxToCell cellSet) runs once per rank, as
# mpirun would start it; each processor's set must hold exactly the
# processor cells of the serial set (the serial route's cellProcAddressing). checkMesh and
# patchSummary must run. redistributePar -reconstruct -constant must keep
# the serial mesh and refuse processors whose addressing no longer fits.
# Must-fail control: the ball's radius 0.43 instead
# of 0.42 must FAIL the mesh comparison.
#
# Usage: tests/utilities/snappy_hex_mesh_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "snappy_hex_mesh_parallel_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: snappy_hex_mesh_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
VELA=$BUILD/vela
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export VELA_SOLVER_SELECTION=exact
NP=4

header() {  # object
    printf '%s\n' '/*--------------------------------*- C++ -*----------------------------------*\' \
        '|  \\    /   O peration     | Version:  v2412                                 |' \
        '\*---------------------------------------------------------------------------*/'
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object %s;\n}\n' "$1"
}

make_case() {  # dir, ball radius
    local d=$1
    rm -rf "$d" && mkdir -p "$d/system" "$d/constant"
    { header controlDict; cat << 'E'
application snappyHexMesh; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 10; writeCompression off;
timeFormat general; timePrecision 6;
E
    } > "$d/system/controlDict"
    { header fvSchemes; cat << 'E'
ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
E
    } > "$d/system/fvSchemes"
    { header fvSolution; } > "$d/system/fvSolution"
    { header decomposeParDict; echo "numberOfSubdomains $NP; method hierarchical; coeffs { n (2 2 1); }"; } \
        > "$d/system/decomposeParDict"
    { header blockMeshDict; cat << 'E'
vertices ((-0.8 -0.8 -0.8) (0.8 -0.8 -0.8) (0.8 0.8 -0.8) (-0.8 0.8 -0.8)
          (-0.8 -0.8 0.8) (0.8 -0.8 0.8) (0.8 0.8 0.8) (-0.8 0.8 0.8));
blocks (hex (0 1 2 3 4 5 6 7) (12 12 12) simpleGrading (1 1 1));
edges ();
boundary (box { type patch; faces ((0 3 2 1) (4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); });
E
    } > "$d/system/blockMeshDict"
    { header topoSetDict; echo 'actions ( { name c0; type cellSet; action new; source boxToCell; box (-0.5 -0.6 -0.4) (0.45 0.3 0.6); } );'; } \
        > "$d/system/topoSetDict"
    { header snappyHexMeshDict; cat << E
castellatedMesh true;
snap true;
addLayers false;
geometry { ball { type searchableSphere; centre (0.03 0.02 0.01); radius $2; } }
castellatedMeshControls
{
    maxLocalCells 100000; maxGlobalCells 2000000; minRefinementCells 0; nCellsBetweenLevels 2;
    features (); refinementSurfaces { ball { level (2 2); patchInfo { type wall; } } }
    resolveFeatureAngle 30; refinementRegions {}; locationInMesh (0.57 0.57 0.57); allowFreeStandingZoneFaces true;
}
snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 30; nRelaxIter 5; nFeatureSnapIter 10;
    implicitFeatureSnap false; explicitFeatureSnap false; multiRegionFeatureSnap false; }
addLayersControls { relativeSizes true; layers {} expansionRatio 1.0; finalLayerThickness 0.3; minThickness 0.1;
    nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10;
    maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90; nBufferCellsNoExtrude 0;
    nLayerIter 50; }
meshQualityControls { maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80;
    minVol 1e-13; minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05;
    minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; }
mergeTolerance 1e-6;
E
    } > "$d/system/snappyHexMeshDict"
    (cd "$d" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" decomposePar > log.decomposePar 2>&1)
}

serialRoute() {  # case
    (cd "$1" && "$VELA" snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 &&
        "$VELA" decomposePar -force > log.decomposePar2 2>&1)
}

parallelRoute() {  # case
    (cd "$1" && "$VELA" snappyHexMesh -parallel -overwrite > log.snappyHexMesh 2> log.snappyHexMesh.err)
    grep -q "approximated.*-parallel: the mesh is snappyHexMesh's serial mesh" "$1/log.snappyHexMesh.err"
}

sameMeshes() {  # case a, case b -> 0 when every processor mesh file matches
    local r=0 p f
    for ((p = 0; p < NP; p++)); do
        for f in "$1/processor$p/constant/polyMesh"/* "$1/processor$p/0"/*; do
            [ -f "$f" ] || continue
            local g=${f/#$1/$2}
            if ! cmp -s <(sed -n '/^FoamFile/,$p' "$f") <(sed -n '/^FoamFile/,$p' "$g" 2> /dev/null); then
                echo "  ${f#"$1"/} differs"
                r=1
            fi
        done
    done
    for f in "$1/constant/polyMesh"/*; do
        [ -f "$f" ] || continue
        local g=${f/#$1/$2}
        if ! cmp -s <(sed -n '/^FoamFile/,$p' "$f") <(sed -n '/^FoamFile/,$p' "$g" 2> /dev/null); then
            echo "  ${f#"$1"/} differs"
            r=1
        fi
    done
    return $r
}

sameCollated() {  # case a, case b -> 0 when every collated mesh file matches
    local r=0 f n=processors$NP
    for f in "$1/$n/constant/polyMesh"/*; do
        [ -f "$f" ] || continue
        local g=${f/#$1/$2}
        if ! cmp -s <(sed -n '/^\/\/ processor0/,$p' "$f") <(sed -n '/^\/\/ processor0/,$p' "$g" 2> /dev/null); then
            echo "  ${f#"$1"/} differs"
            r=1
        fi
    done
    [ -d "$1/$n" ] || r=1
    return $r
}

fail=0
make_case "$WORK/serial" 0.42
serialRoute "$WORK/serial"
make_case "$WORK/parallel" 0.42
parallelRoute "$WORK/parallel"
if sameMeshes "$WORK/serial" "$WORK/parallel"; then echo "PASS snappyHexMesh -parallel = serial route"; else
    echo "FAIL snappyHexMesh -parallel"
    fail=1
fi

echo "== -fileHandler collated (processors$NP/)"
make_case "$WORK/serialC" 0.42
(cd "$WORK/serialC" && rm -rf processor* && "$VELA" decomposePar -fileHandler collated > log.dpC 2>&1 &&
    "$VELA" snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 && rm -rf "processors$NP" &&
    "$VELA" decomposePar -fileHandler collated > log.dp2 2>&1)
make_case "$WORK/parallelC" 0.42
(cd "$WORK/parallelC" && rm -rf processor* && "$VELA" decomposePar -fileHandler collated > log.dpC 2>&1 &&
    "$VELA" snappyHexMesh -parallel -overwrite -fileHandler collated -opt-switch maxThreadFileBufferSize=-1E9 \
        > log.snappyHexMesh 2>&1)
# (hexRef8's level0Edge is a global object: one plain file, as v2412 writes it)
if [ -f "$WORK/parallelC/processors$NP/constant/polyMesh/level0Edge" ] &&
    grep -q decomposedBlockData "$WORK/parallelC/processors$NP/constant/polyMesh/level0Edge"; then
    echo "FAIL collated level0Edge written as blocks"
    fail=1
fi
if sameCollated "$WORK/serialC" "$WORK/parallelC"; then echo "PASS snappyHexMesh -parallel collated = serial route"; else
    echo "FAIL snappyHexMesh -parallel collated"
    fail=1
fi

echo "== redistributePar -reconstruct -constant after snappyHexMesh -parallel"
# (The processors are the serial mesh's decomposition: the undecomposed
# mesh stays, as OpenFOAM keeps it when the addressing fits.)
cp -r "$WORK/parallel" "$WORK/reconP"
if (cd "$WORK/reconP" && "$VELA" redistributePar -reconstruct -constant -overwrite > log.rd 2>&1) &&
    (cd "$WORK/parallelC" && "$VELA" redistributePar -reconstruct -constant -fileHandler collated > log.rd 2>&1) &&
    sameMeshes "$WORK/serial" "$WORK/reconP"; then
    echo "PASS redistributePar -reconstruct"
else
    echo "FAIL redistributePar -reconstruct"
    fail=1
fi
# Processor meshes whose addressing no longer fits (OpenFOAM's decomposed
# snappyHexMesh leaves the old files): refused, not reconstructed onto the
# old undecomposed mesh.
make_case "$WORK/stale" 0.42
for ((p = 0; p < NP; p++)); do
    for f in "$WORK/parallel/processor$p/constant/polyMesh"/*; do
        case $f in *ProcAddressing) ;; *) cp "$f" "$WORK/stale/processor$p/constant/polyMesh/" ;; esac
    done
done
if (cd "$WORK/stale" && "$VELA" redistributePar -reconstruct -constant > log.rd 2>&1); then
    echo "FAIL stale addressing was not refused"
    fail=1
elif grep -q "faceProcAddressing does not fit" "$WORK/stale/log.rd"; then
    echo "PASS stale addressing refused"
else
    echo "FAIL stale addressing: unexpected error"
    fail=1
fi

echo "== per-processor topoSet, checkMesh, patchSummary"
for ((r = 0; r < NP; r++)); do
    (cd "$WORK/parallel" && OMPI_COMM_WORLD_RANK=$r OMPI_COMM_WORLD_SIZE=$NP "$VELA" topoSet -parallel \
        > "log.topoSet.$r" 2>&1)
    (cd "$WORK/parallel" && OMPI_COMM_WORLD_RANK=$r OMPI_COMM_WORLD_SIZE=$NP "$VELA" checkMesh -parallel \
        -writeFields '(nonOrthoAngle)' > "log.checkMesh.$r" 2>&1)
    (cd "$WORK/parallel" && OMPI_COMM_WORLD_RANK=$r OMPI_COMM_WORLD_SIZE=$NP "$VELA" patchSummary -parallel \
        > "log.patchSummary.$r" 2>&1)
done
# (The serial mesh is the one cellProcAddressing refers to.)
(cd "$WORK/serial" && "$VELA" topoSet > log.topoSet 2>&1)
if python3 - "$WORK/serial" "$WORK/parallel" "$NP" << 'PY'
import re, sys
def labels(path):
    s = open(path).read()
    s = s[s.index('FoamFile'):]
    s = s[s.index('}') + 1:]
    m = re.search(r'(\d+)\s*\(([^)]*)\)', s)
    if m:
        return [int(x) for x in m.group(2).split()]
    m = re.search(r'(\d+)\s*\{\s*(\d+)\s*\}', s)
    return [int(m.group(2))] * int(m.group(1)) if m else []
serial, par, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
want = set(labels(serial + '/constant/polyMesh/sets/c0'))
got = set()
for p in range(n):
    # (the serial route's addressing: the processor meshes are the same)
    addr = labels(f'{serial}/processor{p}/constant/polyMesh/cellProcAddressing')
    got |= {addr[c] for c in labels(f'{par}/processor{p}/constant/polyMesh/sets/c0')}
print(f'  serial set {len(want)} cells, processor sets {len(got)} cells')
sys.exit(0 if want == got and want else 1)
PY
then echo "PASS topoSet -parallel"; else
    echo "FAIL topoSet -parallel"
    fail=1
fi
for t in checkMesh patchSummary; do
    if grep -q "^End" "$WORK/parallel/log.$t.0"; then echo "PASS $t -parallel"; else
        echo "FAIL $t -parallel"
        tail -n 3 "$WORK/parallel/log.$t.0"
        fail=1
    fi
done

echo "== must-fail control (ball radius 0.43)"
make_case "$WORK/control" 0.43
parallelRoute "$WORK/control"
if sameMeshes "$WORK/serial" "$WORK/control" > /dev/null; then
    echo "must-fail control PASSED: the comparison cannot see the radius"
    fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== snappyHexMeshParallel validation: PASS"; else
    echo "== snappyHexMeshParallel validation: FAIL"
    exit 1
fi

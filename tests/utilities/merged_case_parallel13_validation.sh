#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `-parallel` for createBaffles, splitBaffles and splitMeshRegions on an
# OpenFOAM 13 case (the meshing steps of OpenFOAM 13's
# shellAndTubeHeatExchanger Allmesh). VelaCFD merges the processor meshes,
# runs the serial utility and decomposes each mesh it writes again with
# every cell on its parent cell's processor. Synthetic case: a 2 m box (12
# cells a side, hierarchical 2 2 1 on 4 processors) with a searchableBox
# "core" that snappyHexMesh -parallel castellates and snaps as a cellZone
# with a faceZone; createBaffles -parallel turns the faceZone into a pair of
# mappedWall patches, splitBaffles -parallel splits them, snappyHexMesh
# -parallel adds one layer on the outer side and splitMeshRegions
# -cellZones -defaultRegionName outer -parallel makes the regions.
# Checks: (1) after the baffle steps and after the regions the undecomposed
# case holds exactly the mesh of the same serial steps (every polyMesh file
# from the FoamFile line; the regions' cellProc, written by the
# decomposition, aside);
# (2) createBaffles and splitBaffles keep every processor's cells
# (cellProcAddressing unchanged); (3) every cell of a region processor mesh
# comes from a cell of the same processor (the region's
# cellRegionAddressing and the processors' addressing before the split);
# (4) a decomposed field of the mesh is refused. Must-fail control: the
# core box 0.05 m wider in the serial route must FAIL check (1).
#
# Usage: tests/utilities/merged_case_parallel13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "merged_case_parallel13_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: merged_case_parallel13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
VELA=$BUILD/vela
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export VELA_SOLVER_SELECTION=exact
NP=4

header() {  # object
    printf '%s\n' '/*--------------------------------*- C++ -*----------------------------------*\' \
        '  =========                 |' \
        '  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox' \
        '   \\    /   O peration     | Website:  https://openfoam.org' \
        '    \\  /    A nd           | Version:  13' \
        '     \\/     M anipulation  |' \
        '\*---------------------------------------------------------------------------*/'
    printf 'FoamFile\n{\n    format ascii;\n    class dictionary;\n    object %s;\n}\n' "$1"
}

snappyDict() {  # dir, core max x, castellate+snap (on/off), layers (on/off)
    { header snappyHexMeshDict; cat << E
castellatedMesh $3;
snap $3;
addLayers $4;
geometry { core { type searchableBox; min (-0.45 -0.4 0.5); max ($2 0.45 1.5); } }
castellatedMeshControls
{
    maxLocalCells 100000; maxGlobalCells 2000000; minRefinementCells 0; nCellsBetweenLevels 2;
    features ();
    refinementSurfaces { core { level (1 1); faceZone core_to_outer; cellZone core; mode inside; } }
    resolveFeatureAngle 30; refinementRegions {}; insidePoint (0.83 0.81 0.22); allowFreeStandingZoneFaces true;
}
snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 30; nRelaxIter 5; nFeatureSnapIter 10;
    implicitFeatureSnap false; explicitFeatureSnap false; multiRegionFeatureSnap false; }
addLayersControls { relativeSizes true; layers { outer_to_core { nSurfaceLayers 1; } } expansionRatio 1.0;
    finalLayerThickness 0.3; minThickness 0.1; nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1;
    nSmoothNormals 3; nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3;
    minMedialAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50; }
meshQualityControls { maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80;
    minVol 1e-13; minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05;
    minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; }
mergeTolerance 1e-6;
E
    } > "$1/system/snappyHexMeshDict"
}

make_case() {  # dir, core max x
    local d=$1
    rm -rf "$d" && mkdir -p "$d/system" "$d/constant"
    { header controlDict; cat << 'E'
application foamRun; solver fluid; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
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
    { header decomposeParDict; echo "numberOfSubdomains $NP; method hierarchical; hierarchicalCoeffs { n (2 2 1); order xyz; }"; } \
        > "$d/system/decomposeParDict"
    { header blockMeshDict; cat << 'E'
vertices ((-1 -1 0) (1 -1 0) (1 1 0) (-1 1 0) (-1 -1 2) (1 -1 2) (1 1 2) (-1 1 2));
blocks (hex (0 1 2 3 4 5 6 7) (12 12 12) simpleGrading (1 1 1));
boundary (walls { type wall; faces ((0 3 2 1) (4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); });
E
    } > "$d/system/blockMeshDict"
    { header createBafflesDict; cat << 'E'
internalFacesOnly true;
baffles
{
    core
    {
        type faceZone;
        zoneName core_to_outer;
        owner { name outer_to_core; type mappedWall; neighbourRegion core; neighbourPatch core_to_outer; }
        neighbour { name core_to_outer; type mappedWall; neighbourRegion outer; neighbourPatch outer_to_core; }
    }
}
E
    } > "$d/system/createBafflesDict"
    snappyDict "$d" "$2" true false
    (cd "$d" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" decomposePar > log.decomposePar 2>&1)
}

# The Allmesh steps; $2 = "-parallel" or empty. Serial snappyHexMesh steps
# are followed by decomposePar -force, as the parallel route decomposes.
steps() {  # case, mode, core max x, stop after (baffles|layers|regions), [resume: start after the baffles]
    local d=$1 par=$2
    if [ "${5:-}" != resume ]; then
        (cd "$d" && "$VELA" snappyHexMesh $par > log.snappy1 2> log.snappy1.err)
        [ -z "$par" ] && (cd "$d" && "$VELA" decomposePar -force > log.decompose1 2>&1)
        local p
        mkdir -p "$d/addr0"
        for ((p = 0; p < NP; p++)); do cp "$d/processor$p/constant/polyMesh/cellProcAddressing" "$d/addr0/$p"; done
        (cd "$d" && "$VELA" createBaffles $par > log.createBaffles 2> log.createBaffles.err)
        (cd "$d" && "$VELA" splitBaffles $par > log.splitBaffles 2> log.splitBaffles.err)
        [ "$4" = baffles ] && return 0
    fi
    rm -f "$d"/processor*/constant/polyMesh/pointLevel
    [ -z "$par" ] && rm -f "$d/constant/polyMesh/pointLevel"
    snappyDict "$d" "$3" false true
    (cd "$d" && "$VELA" snappyHexMesh $par > log.snappy2 2> log.snappy2.err)
    [ -z "$par" ] && (cd "$d" && "$VELA" decomposePar -force > log.decompose2 2>&1)
    [ "$4" = layers ] && return 0
    (cd "$d" && "$VELA" splitMeshRegions -cellZones -defaultRegionName outer $par > log.split 2> log.split.err)
}

sameRoot() {  # case a, case b, mesh dirs... -> 0 when every file matches
    local a=$1 b=$2 r=0 m f
    shift 2
    for m in "$@"; do
        for f in "$a/$m"/*; do
            [ -f "$f" ] || continue
            [ -n "$SKIP" ] && [ "${f##*/}" = "$SKIP" ] && continue
            if ! cmp -s <(sed -n '/^FoamFile/,$p' "$f") <(sed -n '/^FoamFile/,$p' "${f/#$a/$b}" 2> /dev/null); then
                echo "  ${f#"$a"/} differs"
                r=1
            fi
        done
    done
    return $r
}

fail=0
# --- createBaffles and splitBaffles: cells kept on their processors
P=$WORK/par
S=$WORK/ser
make_case "$P" 0.4
steps "$P" -parallel 0.4 baffles
grep -q "approximated.*-parallel: createBaffles ran on the processor meshes merged" "$P/log.createBaffles.err" ||
    { echo "FAIL createBaffles -parallel notice"; fail=1; }
mkdir -p "$WORK/addr"
for ((p = 0; p < NP; p++)); do cp "$P/processor$p/constant/polyMesh/cellProcAddressing" "$WORK/addr/$p"; done
make_case "$S" 0.4
steps "$S" "" 0.4 baffles
if sameRoot "$P" "$S" constant/polyMesh; then echo "PASS baffles: the serial mesh"; else echo "FAIL baffles: the serial mesh"; fail=1; fi
grep -q "outer_to_core" "$P/processor0/constant/polyMesh/boundary" || { echo "FAIL processor0 has no baffle patch"; fail=1; }
kept=0
for ((p = 0; p < NP; p++)); do
    cmp -s <(sed -n '/^FoamFile/,$p' "$P/addr0/$p") <(sed -n '/^FoamFile/,$p' "$WORK/addr/$p") || kept=1
done
if [ $kept -eq 0 ]; then echo "PASS baffles: every processor keeps its cells"; else echo "FAIL baffles: processor cells changed"; fail=1; fi

# --- the layer step and the regions (the decomposed case goes on from its
# baffles, the serial route runs again from the start)
steps "$P" -parallel 0.4 layers resume ||
    { echo "FAIL the layer step"; cat "$P/log.snappy2.err"; fail=1; }
for ((p = 0; p < NP; p++)); do cp "$P/processor$p/constant/polyMesh/cellProcAddressing" "$WORK/addr/$p"; done
# (the layer step decomposes again: the addressing before the split)
(cd "$P" && "$VELA" splitMeshRegions -cellZones -defaultRegionName outer -parallel > log.split 2> log.split.err)
make_case "$S" 0.4
steps "$S" "" 0.4 regions
# (the serial route does not decompose the regions: no cellProc there)
if SKIP=cellProc sameRoot "$P" "$S" constant/core/polyMesh constant/outer/polyMesh; then
    echo "PASS regions: the serial meshes"
else
    echo "FAIL regions: the serial meshes"
    fail=1
fi
if python3 - "$P" "$NP" "$WORK/addr" << 'PY'; then echo "PASS regions: every cell on its parent's processor"; else echo "FAIL regions: processors"; fail=1; fi
import re, sys
case, n, addr = sys.argv[1], int(sys.argv[2]), sys.argv[3]
def labels(p):
    t = open(p).read()
    t = t[t.index('FoamFile'):]
    t = t[t.index('}') + 1:]
    m = re.search(r'(\d+)\s*\(([^)]*)\)', t)
    return [int(x) for x in m.group(2).split()]
proc = {}
for p in range(n):
    for c in labels(f'{addr}/{p}'):
        proc[c] = p
ok = True
for r in ('core', 'outer'):
    parent = labels(f'{case}/constant/{r}/polyMesh/cellRegionAddressing')
    total = 0
    for p in range(n):
        ca = labels(f'{case}/processor{p}/constant/{r}/polyMesh/cellProcAddressing')
        total += len(ca)
        bad = [c for c in ca if proc[parent[c]] != p]
        if bad:
            print(f'  {r} processor{p}: {len(bad)} cells from other processors')
            ok = False
    if total != len(parent):
        print(f'  {r}: {total} processor cells for {len(parent)}')
        ok = False
sys.exit(0 if ok else 1)
PY

# --- a decomposed field is refused
D=$WORK/fields
make_case "$D" 0.4
mkdir -p "$D/0" "$D/processor0/0"
printf 'FoamFile { format ascii; class volScalarField; object T; }\ndimensions [0 0 0 1 0 0 0];\ninternalField uniform 1;\nboundaryField { walls { type zeroGradient; } }\n' > "$D/0/T"
sed 's/uniform 1/uniform 2/' "$D/0/T" > "$D/processor0/0/T"
if (cd "$D" && "$VELA" createBaffles -parallel > log.createBaffles 2>&1); then
    echo "FAIL decomposed field: createBaffles -parallel ran"
    fail=1
elif grep -q "unsupported \[createBaffles\]: -parallel with decomposed fields" "$D/log.createBaffles"; then
    echo "PASS decomposed field refused"
else
    echo "FAIL decomposed field: wrong error"
    cat "$D/log.createBaffles"
    fail=1
fi

# --- must-fail control: a wider core in the serial route
C=$WORK/control
make_case "$C" 0.45
steps "$C" "" 0.45 baffles
make_case "$P" 0.4
steps "$P" -parallel 0.4 baffles
if sameRoot "$P" "$C" constant/polyMesh > /dev/null; then
    echo "FAIL control: the wider core was not detected"
    fail=1
else
    echo "PASS control: the wider core differs"
fi

[ $fail -eq 0 ] && echo "merged_case_parallel13_validation: PASS" || { echo "merged_case_parallel13_validation: FAIL"; exit 1; }

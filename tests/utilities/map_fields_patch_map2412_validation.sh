#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela mapFields` without -consistent and with a mapFieldsDict patchMap,
# against what OpenFOAM v2412's mapFields wrote for the same synthetic
# cases, stored gzipped in tests/utilities/data/mapFieldsPatchMap2412 (CI
# has no v2412).
# Source: a 10x10 2-D block, a nonuniform U on its moving wall and
# nonuniform cell values. Target: a smaller 7x5 block whose faces do not
# line up with the source's; patchMap maps its lid from the source's
# moving wall (fixedValue U, and p from a zeroGradient patch), its walls
# from the source's walls, and names one source patch that does not exist.
# The source case is given relative to the working directory.
# Must-fail control: the same case with an empty patchMap must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/map_fields_patch_map2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "map_fields_patch_map2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: map_fields_patch_map2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/mapFieldsPatchMap2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'

header() {  # class, location, object
    printf '%s\nFoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n' "$BANNER" "$1"
    printf '    location    "%s";\n    object      %s;\n}\n\n' "$2" "$3"
}

system_files() {  # dir, blockMesh body
    local d=$1
    mkdir -p "$d/system" "$d/constant"
    { header dictionary system controlDict
      printf '%s\n' 'application icoFoam;' 'startFrom startTime;' 'startTime 0.5;' 'stopAt endTime;' \
          'endTime 1;' 'deltaT 0.005;' 'writeControl timeStep;' 'writeInterval 20;' 'writeFormat ascii;' \
          'writePrecision 6;' 'timeFormat general;' 'timePrecision 6;'; } > "$d/system/controlDict"
    { header dictionary system fvSchemes
      printf '%s\n' 'ddtSchemes { default Euler; }' 'gradSchemes { default Gauss linear; }' \
          'divSchemes { default none; div(phi,U) Gauss linear; }' 'laplacianSchemes { default Gauss linear corrected; }' \
          'interpolationSchemes { default linear; }' 'snGradSchemes { default corrected; }'; } > "$d/system/fvSchemes"
    { header dictionary system fvSolution; echo 'solvers { } PISO { nCorrectors 2; }'; } > "$d/system/fvSolution"
    { header dictionary constant transportProperties; echo 'nu 0.01;'; } > "$d/constant/transportProperties"
    { header dictionary system blockMeshDict; printf '%s\n' "$2"; } > "$d/system/blockMeshDict"
}

field() {  # file, class, object, dimensions, internal, boundary
    { header "$2" 0.5 "$3"
      printf 'dimensions      %s;\n\ninternalField   %s;\n\nboundaryField\n{\n%s\n}\n' "$4" "$5" "$6"; } > "$1"
}

make_source() {
    local d=$1
    system_files "$d" 'vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (10 10 1) simpleGrading (1 1 1));
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);'
    "$BUILD/vela" blockMesh -case "$d" > "$d/log.blockMesh"
    mkdir -p "$d/0.5"
    local u p mw fw
    u=$(awk 'BEGIN{printf "nonuniform List<vector> 100("; for(j=0;j<10;j++)for(i=0;i<10;i++)printf " (%g %g 0)", 0.1*i+0.01*j, 0.05*j-0.02*i; printf ")"}')
    p=$(awk 'BEGIN{printf "nonuniform List<scalar> 100("; for(j=0;j<10;j++)for(i=0;i<10;i++)printf " %g", i*i*0.01-0.3*j; printf ")"}')
    mw=$(awk 'BEGIN{printf "nonuniform List<vector> 10("; for(i=0;i<10;i++)printf " (%g 0 0)", 1+0.1*i; printf ")"}')
    fw=$(awk 'BEGIN{printf "nonuniform List<vector> 30("; for(i=0;i<30;i++)printf " (0 %g 0)", 0.01*i; printf ")"}')
    field "$d/0.5/U" volVectorField U '[0 1 -1 0 0 0 0]' "$u" "    movingWall { type fixedValue; value $mw; }
    fixedWalls { type fixedValue; value $fw; }
    frontAndBack { type empty; }"
    field "$d/0.5/p" volScalarField p '[0 2 -2 0 0 0 0]' "$p" "    movingWall { type zeroGradient; }
    fixedWalls { type fixedValue; value uniform 2; }
    frontAndBack { type empty; }"
}

make_target() {  # dir, patchMap list
    local d=$1
    system_files "$d" 'vertices ((0.05 0.07 0) (0.67 0.07 0) (0.67 0.47 0) (0.05 0.47 0) (0.05 0.07 0.1) (0.67 0.07 0.1) (0.67 0.47 0.1) (0.05 0.47 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (7 5 1) simpleGrading (1 1 1));
boundary
(
    lid { type wall; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1)); }
    floor { type wall; faces ((1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);'
    "$BUILD/vela" blockMesh -case "$d" > "$d/log.blockMesh"
    mkdir -p "$d/0.5"
    field "$d/0.5/U" volVectorField U '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' "    lid { type fixedValue; value uniform (0 0 0); }
    walls { type fixedValue; value uniform (0 0 0); }
    floor { type fixedValue; value uniform (7 7 7); }
    frontAndBack { type empty; }"
    field "$d/0.5/p" volScalarField p '[0 2 -2 0 0 0 0]' 'uniform 0' "    lid { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
    floor { type fixedValue; value uniform 5; }
    frontAndBack { type empty; }"
    { header dictionary system mapFieldsDict; printf 'patchMap (%s);\ncuttingPatches ();\n' "$2"; } > "$d/system/mapFieldsDict"
}

run_map() {  # target dir name (in $WORK)
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        (cd "$WORK" && mapFields source -case "$1" -sourceTime latestTime > "$1/log.mapFields" 2>&1)
    else
        (cd "$WORK" && "$BUILD/vela" mapFields source -case "$1" -sourceTime latestTime > "$1/log.mapFields" 2>&1)
    fi
}

# The written form after the FoamFile header, and the log from "Create
# databases" on, with the work directory taken out.
body() { sed -n '/^FoamFile/,$p' "$1"; }
logbody() { sed -n '/^Source:/,$p' "$1" | sed "s|$WORK|WORK|g" | grep -v '^ExecutionTime\|^Time   :\|^Date   :'; }

rm -rf "$WORK/source" "$WORK/target" "$WORK/control"
make_source "$WORK/source"
make_target "$WORK/target" 'lid movingWall walls fixedWalls floor noSuchPatch'
make_target "$WORK/control" ''
run_map target
run_map control

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    mkdir -p "$REF"
    for f in U p; do body "$WORK/target/0.5/$f" | gzip -9n > "$REF/$f.gz"; done
    logbody "$WORK/target/log.mapFields" | gzip -9n > "$REF/log.gz"
    echo "reference written to $REF"
    exit 0
fi

fail=0
for f in U p; do
    if ! cmp -s <(body "$WORK/target/0.5/$f") <(zcat "$REF/$f.gz"); then
        echo "FAIL: 0.5/$f differs from v2412's"; diff <(body "$WORK/target/0.5/$f") <(zcat "$REF/$f.gz") | head -20; fail=1
    fi
done
if ! cmp -s <(logbody "$WORK/target/log.mapFields") <(zcat "$REF/log.gz"); then
    echo "FAIL: the log differs from v2412's"; diff <(logbody "$WORK/target/log.mapFields") <(zcat "$REF/log.gz") | head -20; fail=1
fi
[ $fail = 0 ] || exit 1
echo "patchMap case matches v2412"

# Must-fail control: an empty patchMap leaves the patches as they were.
same=1
for f in U p; do cmp -s <(body "$WORK/control/0.5/$f") <(zcat "$REF/$f.gz") || same=0; done
if [ $same = 1 ]; then echo "FAIL: the control (empty patchMap) matched the reference"; exit 1; fi
echo "control (empty patchMap) differs, as it must"
echo "map_fields_patch_map2412_validation.sh: PASS"

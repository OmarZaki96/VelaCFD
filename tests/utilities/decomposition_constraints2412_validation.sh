#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela decomposePar` with v2412 decomposition constraints (geometric with
# grow, preserveBaffles) and `-dry-run`, against what v2412's decomposePar
# wrote for the same synthetic case, stored gzipped in
# tests/utilities/data/decompositionConstraints2412 (CI has no v2412).
# v2412 was run with SCOTCH_PTHREAD_NUMBER=1 (see
# decompose_par_scotch2412_validation.sh).
# The case: a 20x16x12 block, scotch on 8 domains; geometric selections
# (a closed OBJ surface, a box, two spheres, and a disk that v2412 ignores
# with a warning), grow true; preserveBaffles (no baffles). No time
# directories.
#   dry      decomposePar -dry-run -cellDist: log and cellDist.vtu; then
#            foamToVTK -no-boundary ('constant' selected): its VTK files
#   full     decomposePar -cellDist: log, constant/cellDecomposition,
#            0/cellDist and the processor directory listing
# Must-fail control: the box selection's max moved from 4 to 4.3 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/decomposition_constraints2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "decomposition_constraints2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: decomposition_constraints2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/decompositionConstraints2412"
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

make_case() {  # dir, box max
    local d=$1
    mkdir -p "$d/system" "$d/constant/triSurface"
    { header dictionary system controlDict
      printf '%s\n' 'application simpleFoam;' 'startFrom startTime;' 'startTime 0;' 'stopAt endTime;' \
          'endTime 1;' 'deltaT 1;' 'writeControl timeStep;' 'writeInterval 1;' 'writeFormat ascii;' \
          'writePrecision 6;' 'timeFormat general;' 'timePrecision 6;'; } > "$d/system/controlDict"
    { header dictionary system fvSchemes
      printf '%s\n' 'ddtSchemes { default steadyState; }' 'gradSchemes { default Gauss linear; }' \
          'divSchemes { default none; }' 'laplacianSchemes { default Gauss linear corrected; }' \
          'interpolationSchemes { default linear; }' 'snGradSchemes { default corrected; }'; } > "$d/system/fvSchemes"
    { header dictionary system fvSolution; echo 'solvers { }'; } > "$d/system/fvSolution"
    { header dictionary system blockMeshDict
      cat << 'B'
vertices ((0 0 0) (10 0 0) (10 8 0) (0 8 0) (0 0 6) (10 0 6) (10 8 6) (0 8 6));
blocks (hex (0 1 2 3 4 5 6 7) (20 16 12) simpleGrading (1 1 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
B
    } > "$d/system/blockMeshDict"
    { header dictionary system decomposeParDict
      cat << B
numberOfSubdomains 8;
method scotch;
constraints
{
    geometric
    {
        type geometric;
        grow true;
        selection
        {
            blob { source surface; surfaceType triSurfaceMesh; surfaceName blob.obj; }
            box1 { source box; min (-1 -1 -1); max (2.5 3 $2); }
            ball { source sphere; origin (7 6 3); radius 1.4; }
            edge { source sphere; origin (10 0 0); radius 1.1; }
            disk { source surface; surface disk; origin (5 4 3); normal (0 0 1); radius 2; }
        }
    }
    baffles { type preserveBaffles; }
}
B
    } > "$d/system/decomposeParDict"
    # A closed octahedron around (6 3 2.5), slightly skewed.
    cat > "$d/constant/triSurface/blob.obj" << 'B'
v 7.9 3.1 2.5
v 4.2 2.9 2.5
v 6.05 4.7 2.45
v 5.95 1.35 2.55
v 6.1 3.05 4.3
v 5.9 2.95 0.8
f 1 3 5
f 3 2 5
f 2 4 5
f 4 1 5
f 3 1 6
f 2 3 6
f 4 2 6
f 1 4 6
B
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    BLOCK=(blockMesh); DECOMPOSE=(decomposePar); TOVTK=(foamToVTK)
    export SCOTCH_PTHREAD_NUMBER=1
else
    BLOCK=("$BUILD/vela" blockMesh); DECOMPOSE=("$BUILD/vela" decomposePar); TOVTK=("$BUILD/vela" foamToVTK)
fi

run() {  # case dir, mode (dry|full)
    (cd "$1" && "${BLOCK[@]}" > log.blockMesh 2>&1 &&
        if [ "$2" = dry ]; then
            "${DECOMPOSE[@]}" -dry-run -cellDist > log.decomposePar 2>&1 &&
                "${TOVTK[@]}" -no-boundary > log.foamToVTK 2>&1
        else
            "${DECOMPOSE[@]}" -cellDist > log.decomposePar 2>&1
        fi)
}
# The log from "Create time" on, timings masked.
logBody() {  # case dir
    sed -n '/^Create time/,$p' "$1/log.decomposePar" |
        sed -e 's/^\(Finished decomposition.*\) in .* s$/\1 in T s/'
}
files() {  # case dir, mode
    (cd "$1" && if [ "$2" = dry ]; then
        for f in cellDist.vtu VTK/c.vtm.series VTK/c_0.vtm VTK/c_0/internal.vtu; do echo "=== $f"; cat "$f"; done
    else
        for f in constant/cellDecomposition 0/cellDist; do echo "=== $f"; sed -n '/^FoamFile/,$p' "$f"; done
        echo "=== processor*/"; find processor* | LC_ALL=C sort
    fi)
}

MODES="dry full"
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v decomposePar >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for m in $MODES; do
        d="$WORK/$m/c"; rm -rf "$WORK/$m"; make_case "$d" 4
        run "$d" "$m" || { echo "OpenFOAM failed for $m"; tail -5 "$d"/log.*; exit 1; }
        mkdir -p "$REF/$m"
        logBody "$d" | gzip -9n > "$REF/$m/log.gz"
        files "$d" "$m" | gzip -9n > "$REF/$m/files.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # mode, case dir
    local r=0
    if ! cmp -s <(gunzip -c "$REF/$1/files.gz") <(files "$2" "$1"); then
        echo "  files differ:"
        cmp <(gunzip -c "$REF/$1/files.gz") <(files "$2" "$1") | head -2 || true
        r=1
    fi
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody "$2"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody "$2") | head -8 || true
        r=1
    fi
    return $r
}

fail=0
for m in $MODES; do
    d="$WORK/$m/c"; rm -rf "$WORK/$m"; make_case "$d" 4
    if run "$d" "$m" && compare "$m" "$d"; then
        echo "PASS $m"
    else
        echo "FAIL $m"; tail -n 3 "$d"/log.*; fail=1
    fi
done

d="$WORK/control/c"; rm -rf "$WORK/control"; make_case "$d" 4.3
if run "$d" full && compare full "$d" > /dev/null; then
    echo "control (moved box) unexpectedly PASSED"; fail=1
else
    echo "control (moved box) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "decompositionConstraints2412 validation PASSED"; else echo "decompositionConstraints2412 validation FAILED"; exit 1; fi

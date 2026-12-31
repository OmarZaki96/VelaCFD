#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's collapseEdges, mergeOrSplitBaffles and
# extrudeToRegionMesh (v2412 layouts: labelIOLists and points after a blank
# line, sets as v2412's HashSet writes them, retired points in the order of
# a 128-bucket hash set, the extrudeModel coefficients in the log, mapped
# walls with a uniform offset and in the wall group only) against the
# files and logs v2412 wrote for the same synthetic cases (stored gzipped in
# tests/utilities/data/meshTidy2412; CI has no v2412). Each case is a box
# meshed by `vela blockMesh`, with sets, zones and baffles from `vela
# topoSet` and `vela createBaffles`:
#   collapse  collapseEdges -overwrite (a degenerate edge, sets renumbered)
#   split     mergeOrSplitBaffles -split -overwrite (baffles of a faceZone)
#   merge     mergeOrSplitBaffles -overwrite
#   extrude   extrudeToRegionMesh -overwrite (two boundary face zones into
#             a film region, the main mesh coupled to it)
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: the cases with one
# vertex of the box moved by 0.01 must FAIL. MAKE_REFERENCE=1 with v2412
# sourced rewrites the reference. MESH_TIDY_ESI=2212 or 2406 runs the
# extrude step with that release's banner against
# tests/utilities/data/meshTidyEsi/<release> (MAKE_REFERENCE=1 with that
# release sourced).
#
# Usage: tests/utilities/mesh_tidy2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "mesh_tidy2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: mesh_tidy2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/meshTidy2412"
ESI=${MESH_TIDY_ESI:-}
case $ESI in
    "") ;;
    2212 | 2406) REF="$HERE/data/meshTidyEsi/$ESI" ;;
    *) echo "MESH_TIDY_ESI must be 2212 or 2406"; exit 1 ;;
esac
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

VELA=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && VELA=()

STEPS="collapse split merge extrude"
[ -n "$ESI" ] && STEPS="extrude"

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'
[ -n "$ESI" ] && BANNER=${BANNER/v2412/v$ESI}

dict() {  # case object -> header of a dictionary (stdin: the body)
    printf '%s\nFoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       dictionary;\n    object      %s;\n}\n\n' \
        "$BANNER" "$2" > "$1/system/$2"
    cat >> "$1/system/$2"
}

prepare() {  # case dir, step, x of the moved vertex
    local c=$1 s=$2 x=$3
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant" "$c/0"
    dict "$c" controlDict << 'EOF'
application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
EOF
    # (v2412 reads system/fvSchemes in full.)
    dict "$c" fvSchemes << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    dict "$c" fvSolution << 'EOF'
SIMPLE { }
EOF
    if [ "$s" = collapse ]; then
        dict "$c" blockMeshDict << EOF
vertices (($x 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1e-8));
blocks (hex (0 1 2 3 4 5 6 7) (4 4 4) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5)); }
 sides { type patch; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
EOF
        dict "$c" topoSetDict << 'EOF'
actions (
 { name c0; type cellSet; action new; source boxToCell; box (0 0.5 0) (0.6 1 1); }
 { name f0; type faceSet; action new; source boxToFace; box (0 0.5 0) (0.6 1 1); }
 { name p0; type pointSet; action new; source boxToPoint; box (0 0.5 0) (0.6 1 1); }
 { name indirectPatchFaces; type faceSet; action new; source patchToFace; patch walls; }
);
EOF
        dict "$c" collapseDict << 'EOF'
collapseEdgesCoeffs { minimumEdgeLength 0.2; maximumMergeAngle 10; }
EOF
    else
        dict "$c" blockMeshDict << EOF
vertices (($x 0 0) (3 0 0) (3 2 0) (0 2 0) (0 0 1) (3 0 1) (3 2 1) (0 2 1));
blocks (hex (0 1 2 3 4 5 6 7) (6 4 3) simpleGrading (1 1 1));
boundary ( floor { type wall; faces ((0 1 5 4)); }
 top { type wall; faces ((3 7 6 2)); }
 ends { type patch; faces ((0 4 7 3) (1 2 6 5)); }
 sides { type patch; faces ((0 3 2 1) (4 5 6 7)); } );
EOF
        dict "$c" topoSetDict << 'EOF'
actions (
 { name fb; type faceSet; action new; source boxToFace; box (1.49 -1 -1) (1.51 1.6 2); }
 { name fzb; type faceZoneSet; action new; source setToFaceZone; faceSet fb; }
 { name ff; type faceSet; action new; source patchToFace; patch floor; }
 { name ff; type faceSet; action subset; source boxToFace; box (-1 -1 -1) (2.1 1 2); }
 { name fzFloor; type faceZoneSet; action new; source setToFaceZone; faceSet ff; }
 { name ft; type faceSet; action new; source patchToFace; patch top; }
 { name fzTop; type faceZoneSet; action new; source setToFaceZone; faceSet ft; }
);
EOF
        dict "$c" createBafflesDict << 'EOF'
internalFacesOnly true;
baffles
{
    b { type faceZone; zoneName fzb;
        patches { master { name bm; type wall; } slave { name bs; type wall; } } }
}
EOF
        dict "$c" extrudeToRegionMeshDict << 'EOF'
region          film;
faceZones       (fzFloor fzTop);
oneD            false;
sampleMode      nearestPatchFace;
extrudeModel    linearNormal;
nLayers         2;
expansionRatio  1;
adaptMesh       true;
linearNormalCoeffs { thickness 0.05; }
EOF
    fi
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    if [ "$s" = split ] || [ "$s" = merge ]; then
        (cd "$c" && "$BUILD/vela" createBaffles -overwrite > log.createBaffles 2>&1)
    fi
    rm -f "$c"/log.*
}

logBody() {  # log -> the log from "Create time" on, the case path masked
    sed -n '/^Create time/,$p' "$1" | sed "s|$2|<case>|g"
}

run() {  # out dir, x of the moved vertex
    local o=$1 x=$2 s c cmd
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$c" "$s" "$x"
        case $s in
            collapse) cmd=(collapseEdges -overwrite) ;;
            split) cmd=(mergeOrSplitBaffles -split -overwrite) ;;
            merge) cmd=(mergeOrSplitBaffles -overwrite) ;;
            extrude) cmd=(extrudeToRegionMesh -overwrite) ;;
        esac
        (cd "$c" && "${VELA[@]}" "${cmd[@]}" > log.run 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.run" "$(cd "$c" && pwd -P)" | grep -v '^ExecutionTime' > "$o/$s.log"
    done
}

rm -rf "$WORK/out" "$WORK/out-control"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v collapseEdges > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/out" 0
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for s in $STEPS; do
        gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"
        gzip -9n -c "$WORK/out/$s.log" > "$REF/$s.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s x
    for s in $STEPS; do
        for x in "$s" "$s.log"; do
            if [ -f "$1/$x" ] && cmp -s <(gunzip -c "$REF/$x.gz") "$1/$x"; then
                echo "  $x identical"
            else
                echo "  $x differs from v${ESI:-2412}'s"; r=1
            fi
        done
    done
    return $r
}

fail=0
run "$WORK/out" 0 || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.run; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of the box moved by 0.01)"
run "$WORK/out-control" 0.01 > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== meshTidy${ESI:-2412} validation: PASS"; else echo "== meshTidy${ESI:-2412} validation: FAIL"; exit 1; fi

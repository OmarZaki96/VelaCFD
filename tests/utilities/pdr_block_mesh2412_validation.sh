#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela PDRblockMesh` on OpenFOAM v2412 cases against the log and polyMesh
# v2412's PDRblockMesh wrote, stored in tests/utilities/data/PDRblockMesh2412
# (CI has no v2412). Synthetic dictionaries: "plain" (graded x/y/z, four
# patches, two of them empty, no outer entry) and "outer" (an outer sphere
# region, meshed with -no-outer: v2412 reports the outer controls and makes
# the inner mesh only), "sphere" (the same region on the ground with a ratio
# expansion, meshed: v2412 generates a blockMeshDict and meshes it) and
# "box" (an outer box off the ground, uniform spacing, meshed).
#
# The log from "Creating PDRblockMesh" to "End" and every polyMesh file (from
# the FoamFile line) must be identical.
# Must-fail control: "plain" with its last x point moved must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
# PDR_ESI=2212 or 2406 runs the cases with that release's banner (v2412's
# rules from v2012) against tests/utilities/data/PDRblockMeshEsi/<release>
# (MAKE_REFERENCE=1 with that release sourced).
#
# Usage: tests/utilities/pdr_block_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "pdr_block_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: pdr_block_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/PDRblockMesh2412"
ESI=${PDR_ESI:-}
case $ESI in
    "") ;;
    2212 | 2406) REF="$HERE/data/PDRblockMeshEsi/$ESI" ;;
    *) echo "PDR_ESI must be 2212 or 2406"; exit 1 ;;
esac
CASES="plain outer sphere box"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'
[ -n "$ESI" ] && BANNER=${BANNER/v2412/v$ESI}

make_case() {  # dir, kind (plain | outer), last x point
    local d=$1
    mkdir -p "$d/system"
    printf '%s\nFoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object controlDict;\n}\n' \
        "$BANNER" > "$d/system/controlDict"
    printf '%s\n' 'application PDRFoam;' 'startFrom startTime;' 'startTime 0;' 'stopAt endTime;' 'endTime 1;' \
        'deltaT 1;' 'writeControl timeStep;' 'writeInterval 1;' 'writeFormat ascii;' 'writePrecision 8;' \
        'timeFormat general;' 'timePrecision 6;' >> "$d/system/controlDict"
    {
        printf '%s\nFoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object PDRblockMeshDict;\n}\n' \
            "$BANNER"
        printf '%s\n' 'expansion relative;' \
            "x { points (-3.5 0 1.25 $3); nCells (5 4 6); ratios (0.25 1 3.5); }" \
            'y { points (-2 0 1.5 4); nCells (4 3 5); ratios (0.4 1 2.5); }' \
            'z { points (0 0.75 3.25); nCells (3 5); ratios (1 4); }' \
            'defaultPatch { name defaultFaces; type wall; }' \
            'boundary (' '    outer { type patch; faces (0 1 2 3 5); }' '    merged { type wall; faces (); }' \
            '    blocked { type wall; faces (); }' '    ground { type wall; faces (4); }' ');'
        case $2 in
        outer) printf '%s\n' 'outer' '{' '    type sphere;' '    onGround true;' '    expansion relative;' \
            '    ratios 1.1;' '    size 3;' '    nCells 10;' '}' ;;
        sphere) printf '%s\n' 'outer' '{' '    type sphere;' '    onGround true;' '    expansion ratio;' \
            '    ratios 1.1;' '    size (3 4);' '    nCells (6 8);' '}' ;;
        box) printf '%s\n' 'outer' '{' '    type box;' '    onGround false;' '    size 2.5;' '    nCells 5;' '}' ;;
        esac
    } > "$d/system/PDRblockMeshDict"
    [ "$2" = outer ] && echo "-no-outer" > "$d/args"
    return 0
}

run() {  # command, case dir
    local args=()
    [ -f "$2/args" ] && read -r -a args < "$2/args"
    (cd "$2" && $1 "${args[@]}" > log.PDRblockMesh 2>&1)
}
logpart() { sed -n '/^Creating PDRblockMesh/,/^End/p' "$1/log.PDRblockMesh"; }
body() { sed -n '/^FoamFile/,$p' "$1"; }

rm -rf "$WORK/cases" "$WORK/control"
for c in $CASES; do make_case "$WORK/cases/$c" "$c" 6.5; done
make_case "$WORK/control/plain" plain 6.75

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v PDRblockMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        run PDRblockMesh "$WORK/cases/$c" || { echo "OpenFOAM failed for $c"; tail -5 "$WORK/cases/$c/log.PDRblockMesh"; exit 1; }
        mkdir -p "$REF/$c"
        logpart "$WORK/cases/$c" > "$REF/$c/log.PDRblockMesh"
        for f in "$WORK/cases/$c"/constant/polyMesh/*; do body "$f" > "$REF/$c/$(basename "$f")"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir
    local r=0 f
    cmp -s "$REF/$1/log.PDRblockMesh" <(logpart "$2") ||
        { echo "  log differs:"; diff "$REF/$1/log.PDRblockMesh" <(logpart "$2") | head -6; r=1; }
    for f in "$REF/$1"/*; do
        [ "$(basename "$f")" = log.PDRblockMesh ] && continue
        cmp -s "$f" <(body "$2/constant/polyMesh/$(basename "$f")" 2>/dev/null) ||
            { echo "  $(basename "$f") differs"; r=1; }
    done
    return $r
}

fail=0
for c in $CASES; do
    if run "$BUILD/vela PDRblockMesh" "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -3 "$WORK/cases/$c/log.PDRblockMesh"; fail=1
    fi
done
if run "$BUILD/vela PDRblockMesh" "$WORK/control/plain" && compare plain "$WORK/control/plain" > /dev/null; then
    echo "FAIL control (moved x point) matched"; fail=1
else
    echo "control (moved x point) FAILED as expected"
fi
[ $fail = 0 ] && echo "PDRblockMesh${ESI:-2412} validation PASSED" || { echo "PDRblockMesh${ESI:-2412} validation FAILED"; exit 1; }

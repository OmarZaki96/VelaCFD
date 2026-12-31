#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of `vela PDRsetFields` in the OpenFOAM v2412 dialect, on a
# mesh with a PDRblockMesh outer region (the preProcessing/PDRsetFields/
# simplePipeCage tutorial's setup). OpenFOAM v1912 (CI's) has no outer region
# and other output forms, so the results are compared with what OpenFOAM
# v2412 wrote for the same case, stored in tests/utilities/data/
# PDRsetFields2412. It covers:
#   - cells outside the i-j-k block (the outer region) take the default
#     values, and faces between two of them are skipped,
#   - v2412's patchNames (ground, outer; v1912 writes seaGround),
#   - v2412 writes U and nut (v1912: Ubet and mut).
#
# The case (authored for this gate): an 8 x 8 x 6 cell PDR grid, 2 x 2 x 1.5
# m, a spherical outer region on the ground (4 cells, relative expansion),
# boxes, a porous box and a cylinder in two obstacle groups. The mesh is the
# one OpenFOAM v2412's PDRblockMesh wrote (stored), so the gate does not
# depend on VelaCFD's PDRblockMesh.
# Every written field, the cell and face sets, system/PDRMeshDict and
# panelList must equal OpenFOAM's text below the FoamFile header.
# The same case with a v2106 banner must give the same output (OpenFOAM
# v2106 and v2306 do: PDRsetFields has had these forms since ESI v2012).
# Must-fail control: the same case without the v2412 banner (v1912 forms).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/utilities/pdr_set_fields2412_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "pdr_set_fields2412_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: pdr_set_fields2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/PDRsetFields2412"
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }

hdr() {  # <banner: 0 (none) or the release> <object>
    [ "$1" != 0 ] && printf '/*---*\\\n| Version:  v%s |\n\\*---*/\n' "$1"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n' "$2"
}
makeCase() {  # <dir> <banner 0 or release>
    local c=$1 b=$2
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/geometry/groups" "$c/0"
    { hdr "$b" controlDict; cat <<'X'
application PDRFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.1; deltaT 1e-4;
writeControl timeStep; writeInterval 100; writeFormat ascii; writePrecision 8; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
X
    } > "$c/system/controlDict"
    { hdr "$b" PDRblockMeshDict; cat <<'X'
scale 1;
x { points (-0.5 0 1 2.5); nCells (2 4 2); ratios (0.5 1 1.5); }
y { points (-0.5 0 1 2.5); nCells (2 4 2); ratios (0.5 1 1.5); }
z { points (0 0.5 1.5); nCells (2 4); ratios (1 1.2); }
defaultPatch { name defaultFaces; type wall; }
boundary
(
    outer { type patch; faces (0 1 2 3 5); }
    mergingFaces { type wall; faces (); }
    blockedFaces { type wall; faces (); }
    wallFaces { type wall; faces (4); }
);
outer { type sphere; onGround true; expansion relative; ratios 1.1; size 3; nCells 4; }
X
    } > "$c/system/PDRblockMeshDict"
    { hdr "$b" PDRsetFieldsDict; cat <<'X'
obsFileDir "<case>/geometry";
obsFileNames (obstaclesDict);
cellWidth 0.25;
cellWidthFactor 1.0;
patchNames { ground groundPlane; }
X
    } > "$c/system/PDRsetFieldsDict"
    { hdr "$b" obstaclesDict; cat <<'X'
scale 1.0;
verbose 0;
#include "groups/groupA"
#include "groups/groupB"
X
    } > "$c/geometry/obstaclesDict"
    { hdr "$b" obstaclesDict; cat <<'X'
_A
{
    groupId 1;
    obstacles
    (
        box { point (0.1 0.1 0); size (0.08 0.08 1.2); }
        box { point (0.8 0.1 0); size (0.08 0.08 1.2); }
        box { point (0.1 0.7 0.3); size (0.9 0.06 0.05); }
        box { point (0.4 0.4 0.6); size (0.3 0.2 0.25); porosity 0.4; }
    );
}
X
    } > "$c/geometry/groups/groupA"
    { hdr "$b" obstaclesDict; cat <<'X'
_B
{
    groupId 2;
    obstacles
    (
        cyl { point (0.2 0.5 0.45); length 0.7; diameter 0.05; direction x; }
        cyl { point (0.6 0.15 0.05); length 0.9; diameter 0.04; direction z; }
    );
}
X
    } > "$c/geometry/groups/groupB"
}
OUTS="system/PDRMeshDict panelList"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of="$WORK/ref"
    makeCase "$of" 2412
    (cd "$of" && PDRblockMesh > log.PDRblockMesh 2>&1 && PDRsetFields > log.PDRsetFields 2>&1) ||
        { tail -20 "$of"/log.*; exit 1; }
    grep -q "Version: *2412" "$of/log.PDRsetFields" || { echo "not OpenFOAM v2412"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/polyMesh" "$REF/0" "$REF/sets" "$REF/system"
    for f in points faces owner neighbour boundary; do cp "$of/constant/polyMesh/$f" "$REF/polyMesh/"; done
    cp "$of"/0/* "$REF/0/"
    cp "$of"/constant/polyMesh/sets/* "$REF/sets/"
    cp "$of/system/PDRMeshDict" "$REF/system/"
    cp "$of/panelList" "$REF/"
    echo "references written to $REF"
    exit 0
fi

body() { sed '1,/^}/d' "$1"; }
run() {  # <dir> <banner>
    makeCase "$1" "$2"
    mkdir -p "$1/constant/polyMesh"
    cp "$REF"/polyMesh/* "$1/constant/polyMesh/"
    (cd "$1" && "$BUILD/vela" PDRsetFields > log.PDRsetFields 2>&1) || { tail -20 "$1/log.PDRsetFields"; exit 1; }
}
compare() {  # <dir>: prints mismatches, returns 1 on any
    local c=$1 bad=0 f
    for f in "$REF"/0/*; do
        n=$(basename "$f")
        if [ ! -f "$c/0/$n" ] || ! cmp -s <(body "$f") <(body "$c/0/$n"); then echo "  0/$n differs"; bad=1; fi
    done
    for f in "$c"/0/*; do [ -f "$REF/0/$(basename "$f")" ] || { echo "  0/$(basename "$f") not written by OpenFOAM"; bad=1; }; done
    for f in "$REF"/sets/*; do
        n=$(basename "$f")
        cmp -s <(body "$f") <(body "$c/constant/polyMesh/sets/$n") || { echo "  sets/$n differs"; bad=1; }
    done
    cmp -s <(body "$REF/system/PDRMeshDict") <(body "$c/system/PDRMeshDict") || { echo "  system/PDRMeshDict differs"; bad=1; }
    cmp -s <(body "$REF/panelList") <(body "$c/panelList") || { echo "  panelList differs"; bad=1; }
    return $bad
}

fail=0
echo "== PDRsetFields (v2412) with an outer region against the stored v2412 output"
run "$WORK/v2412" 2412
if compare "$WORK/v2412"; then echo "  $(ls "$REF/0" | wc -l) fields, sets, PDRMeshDict and panelList identical"; else fail=1; fi

# (OpenFOAM v2106 and v2306 write the same output as v2412 for this case:
# PDRsetFields has had these forms since ESI v2012.)
echo "== the same case with a v2106 banner against the stored v2412 output"
run "$WORK/v2106" 2106
if compare "$WORK/v2106"; then echo "  identical"; else fail=1; fi

echo "== control: the same case in the v1912 dialect (must fail)"
run "$WORK/v1912" 0
if compare "$WORK/v1912" > "$WORK/control.log"; then
    echo "control passed: the comparison cannot tell the dialects apart"
    fail=1
else
    echo "  control fails as it should"
fi

[ $fail = 0 ] && echo "PDRsetFields v2412 validation: PASS" || { echo "PDRsetFields v2412 validation: FAILED"; exit 1; }

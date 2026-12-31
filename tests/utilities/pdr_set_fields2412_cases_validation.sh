#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela PDRsetFields` on OpenFOAM v2412 cases against v2412's PDRsetFields
# (CI has no v2412): the log and SHA-256 sums of every file it writes,
# stored in tests/utilities/data/PDRsetFields2412Cases. The cases are v1912's
# preProcessing/PDRsetFields/simplePipeCage tutorial (from CI's v1912
# tutorials) turned into v2412 cases (banners): "outer" adds an outer
# sphere region on the ground (four outer cells), as v2412's own tutorial
# does, so the mesh has cells outside the PDRblock; "inner" has no outer
# region. "panels" is make_pdr_case.py's synthetic case with rectangular
# patches and louvres (blow-off panels), with v2412 banners. Each is meshed
# and set up with the case's own steps (PDRblockMesh, 0.orig copied to 0,
# topoSet, PDRsetFields), by v2412 for the reference and by `vela` here. v2412 writes U (v1912: Ubet), nut (v1912: mut), the
# ground patch "ground" (v1912: seaGround), panel thresholds and
# PDRMeshDict's wallPatch/cyclicMasterPatch, reports the outer region and
# classifies the cells outside the block.
#
# The log from "Create time" on (case path masked) and every written file
# (0/, constant/polyMesh/sets, system/PDRMeshDict, panelList, VTK) must be
# identical.
# Must-fail control: "outer" with five outer cells must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/pdr_set_fields2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "pdr_set_fields2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: pdr_set_fields2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/PDRsetFields2412Cases"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS_V1912:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples \
    /usr/share/openfoam/tutorials /opt/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/preProcessing/PDRsetFields/simplePipeCage" ]; then
        TUT=$d/preProcessing/PDRsetFields/simplePipeCage
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 tutorials not found (set FOAM_TUTORIALS_V1912)"; exit 1; }
echo "== tutorial: $TUT, work dir: $WORK"

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'

make_case() {  # dir, outer cells (0: no outer region)
    local d=$1
    rm -rf "$d"
    cp -r "$TUT" "$d"
    chmod -R u+w "$d"
    find "$d" -type f -exec sed -i 's/Version:  v1912 /Version:  v2412 /' {} +
    if [ "$2" -gt 0 ]; then
        sed -i '/^boundary/i outer\n{\n    type sphere;\n    onGround true;\n    expansion relative;\n    ratios 1.1;\n    size 3;\n    nCells '"$2"';\n}\n' \
            "$d/system/PDRblockMeshDict"
    fi
}

make_panels() {  # dir
    rm -rf "$1"
    python3 "$HERE/make_pdr_case.py" "$1" patches
    local f
    for f in $(grep -rl '^FoamFile' "$1"); do
        { printf '%s\n' "$BANNER"; cat "$f"; } > "$f.tmp" && mv "$f.tmp" "$f"
    done
}

run() {  # tool prefix ("" for OpenFOAM, "vela" for Vela), case dir
    (
        cd "$2"
        $1 PDRblockMesh > log.PDRblockMesh 2>&1
        if [ -d 0.orig ]; then rm -rf 0 && cp -r 0.orig 0; fi
        if [ -f system/topoSetDict ]; then $1 topoSet > log.topoSet 2>&1; fi
        $1 PDRsetFields > log.PDRsetFields 2>&1
    )
}
logpart() {  # case dir -> the PDRsetFields log from "Create time", path masked
    sed -n '/^Create time/,$p' "$1/log.PDRsetFields" | sed "s|$1|CASE|g" |
        sed -E '/^(ExecutionTime|ClockTime) = /d'
}
sums() {  # case dir -> SHA-256 of each written file's body (from the FoamFile line)
    (
        cd "$1"
        for f in $(find 0 constant/polyMesh/sets system/PDRMeshDict panelList VTK -type f 2>/dev/null | sort); do
            if grep -q '^FoamFile' "$f"; then
                printf '%s  %s\n' "$(sed -n '/^FoamFile/,$p' "$f" | sha256sum | cut -c1-64)" "$f"
            else
                printf '%s  %s\n' "$(sha256sum < "$f" | cut -c1-64)" "$f"
            fi
        done
    )
}

CASES="outer inner panels"
make_case "$WORK/outer" 4
make_case "$WORK/inner" 0
make_panels "$WORK/panels"
make_case "$WORK/control" 5

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v PDRsetFields > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "$REF" && mkdir -p "$REF"
    for c in $CASES; do
        run "" "$WORK/$c"
        grep -q '^End' "$WORK/$c/log.PDRsetFields" || { echo "OpenFOAM failed on $c"; exit 1; }
        mkdir -p "$REF/$c"
        logpart "$WORK/$c" > "$REF/$c/log.PDRsetFields"
        sums "$WORK/$c" > "$REF/$c/sha256"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir, reference name
    local r=0
    cmp -s "$REF/$2/log.PDRsetFields" <(logpart "$1") ||
        { echo "  log differs:"; diff "$REF/$2/log.PDRsetFields" <(logpart "$1") | head -6; r=1; }
    cmp -s "$REF/$2/sha256" <(sums "$1") ||
        { echo "  written files differ:"; diff "$REF/$2/sha256" <(sums "$1") | head -10; r=1; }
    return $r
}

fail=0
for c in $CASES; do
    if run "$BUILD/vela" "$WORK/$c" && compare "$WORK/$c" "$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -3 "$WORK/$c/log.PDRsetFields"; fail=1
    fi
done
if run "$BUILD/vela" "$WORK/control" && compare "$WORK/control" outer > /dev/null; then
    echo "FAIL control (five outer cells) matched"; fail=1
else
    echo "control (five outer cells) FAILED as expected"
fi
[ $fail = 0 ] && echo "PDRsetFields2412Cases validation PASSED" || { echo "PDRsetFields2412Cases validation FAILED"; exit 1; }

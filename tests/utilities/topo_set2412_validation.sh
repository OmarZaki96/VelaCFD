#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela topoSet` on an OpenFOAM v2412 case against the zones, sets and log
# v2412's topoSet wrote for it, stored in tests/utilities/data/topoSet2412
# (CI has no v2412). The case comes from make_topo_set2412_cases.py: two
# disconnected blocks and v2412's planeToFaceZone (all faces, the closest
# region, a subtract that re-orients the faces it keeps) plus
# setAndNormalToFaceZone; and "sources": most cell, face, point and zone
# sources and actions on one block, for v2412's wording of every message;
# "more": the block with cyclic ends and writePrecision 12 for the sources
# added later (haloToCell, targetVolumeToCell, cellToFaceZone, ...).
#
# The faceZones file (and cellZones / pointZones) must be identical from its FoamFile line on; the sets
# are compared with compare_topo_set.py and then byte for byte (v2412
# writes them in its hash-table order); the log must match from "mesh not changed." to the last action.
# Must-fail control: the planes moved to z = 0.33 (and the first box of
# "sources" widened) must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/topo_set2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "topo_set2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: topo_set2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REFS="$HERE/data/topoSet2412"
CASES="planes sources more"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_topo_set2412_cases.py" "$WORK/cases"
python3 "$HERE/make_topo_set2412_cases.py" "$WORK/control" 0.33

body() { sed -n '/^FoamFile/,$p'; }

ZONES="cellZones faceZones pointZones"
# Warnings: OpenFOAM's "From"/"in file" lines dropped, the header unified.
actions() {
    sed -n '/mesh not changed\./,$p' | grep -v '^End$' | grep -v '^Removing file' |
        grep -v '^    From \|^    in file ' | sed -e '/^$/d' -e 's/^--> FOAM Warning : *$/--> VelaCFD Warning:/'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v topoSet >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REFS:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
        (cd "$d" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1) ||
            { echo "OpenFOAM failed for $c"; tail -5 "$d/log.topoSet"; exit 1; }
        mkdir -p "$REFS/$c/sets"
        for z in $ZONES; do
            [ -f "$d/constant/polyMesh/$z" ] && body < "$d/constant/polyMesh/$z" > "$REFS/$c/$z"
        done
        for f in "$d"/constant/polyMesh/sets/*; do cp "$f" "$REFS/$c/sets/"; done
        actions < "$d/log.topoSet" > "$REFS/$c/log.topoSet"
    done
    echo "reference written to $REFS"
    exit 0
fi

run() { (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1); }
compare() {  # reference case, case dir -> 0 when zones, sets and log match
    local r=0 z ref="$REFS/$1"
    for z in $ZONES; do
        [ -f "$ref/$z" ] || continue
        cmp -s "$ref/$z" <(body < "$2/constant/polyMesh/$z") || { echo "  $z differ"; r=1; }
    done
    rm -rf "$2/ref" && mkdir -p "$2/ref"
    for z in $ZONES; do [ -f "$ref/$z" ] && cp "$ref/$z" "$2/ref/$z"; done
    cp -r "$ref/sets" "$2/ref/sets"
    python3 "$HERE/compare_topo_set.py" "$2/ref" "$2/constant/polyMesh" > /dev/null || { echo "  sets differ"; r=1; }
    # v2412 writes a set in its hash-table order: the files must be identical
    # (zone sets, named in a zones file, are left to compare_topo_set.py).
    local f
    for f in "$ref"/sets/*; do
        [ -f "$f" ] || continue
        cat "$ref"/*Zones 2>/dev/null | grep -qE "^\(?$(basename "$f")$" && continue
        cmp -s <(body < "$f") <(body < "$2/constant/polyMesh/sets/$(basename "$f")") ||
            { echo "  set $(basename "$f") order differs"; r=1; }
    done
    cmp -s "$ref/log.topoSet" <(actions < "$2/log.topoSet") || { echo "  log differs"; r=1; }
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -5 "$WORK/cases/$c/log.topoSet"; fail=1
    fi
done
for c in $CASES; do
    if run "$WORK/control/$c" && compare "$c" "$WORK/control/$c" > /dev/null; then
        echo "control $c unexpectedly PASSED"; fail=1
    else
        echo "control $c FAILED as expected"
    fi
done

if [ $fail = 0 ]; then echo "topoSet2412 validation PASSED"; else echo "topoSet2412 validation FAILED"; exit 1; fi

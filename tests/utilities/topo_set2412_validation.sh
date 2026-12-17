#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela topoSet` on an OpenFOAM v2412 case against the zones, sets and log
# v2412's topoSet wrote for it, stored in tests/utilities/data/topoSet2412
# (CI has no v2412). The case comes from make_topo_set2412_cases.py: two
# disconnected blocks and v2412's planeToFaceZone (all faces, the closest
# region, a subtract that re-orients the faces it keeps) plus
# setAndNormalToFaceZone.
#
# The faceZones file must be identical from its FoamFile line on; the sets
# are compared with compare_topo_set.py (OpenFOAM writes them in hash
# order); the log must match from "mesh not changed." to the last action.
# Must-fail control: the planes moved to z = 0.33 must FAIL.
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
REF="$HERE/data/topoSet2412/planes"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_topo_set2412_cases.py" "$WORK/cases"
python3 "$HERE/make_topo_set2412_cases.py" "$WORK/control" 0.33

body() { sed -n '/^FoamFile/,$p'; }
actions() { sed -n '/mesh not changed\./,$p' | grep -v '^End$' | sed -e '/^$/d'; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v topoSet >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    d="$WORK/cases/planes"
    (cd "$d" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1) ||
        { echo "OpenFOAM failed"; tail -5 "$d/log.topoSet"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/sets"
    body < "$d/constant/polyMesh/faceZones" > "$REF/faceZones"
    for f in "$d"/constant/polyMesh/sets/*; do cp "$f" "$REF/sets/"; done
    actions < "$d/log.topoSet" > "$REF/log.topoSet"
    echo "reference written to $REF"
    exit 0
fi

run() { (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1); }
compare() {  # case dir -> 0 when zones, sets and log match
    local r=0
    cmp -s "$REF/faceZones" <(body < "$1/constant/polyMesh/faceZones") || { echo "  faceZones differ"; r=1; }
    mkdir -p "$1/ref"
    cp "$REF/faceZones" "$1/ref/faceZones"
    cp -r "$REF/sets" "$1/ref/sets"
    python3 "$HERE/compare_topo_set.py" "$1/ref" "$1/constant/polyMesh" > /dev/null || { echo "  sets differ"; r=1; }
    cmp -s "$REF/log.topoSet" <(actions < "$1/log.topoSet") || { echo "  log differs"; r=1; }
    return $r
}

fail=0
if run "$WORK/cases/planes" && compare "$WORK/cases/planes"; then
    echo "PASS planes"
else
    echo "FAIL planes"; tail -5 "$WORK/cases/planes/log.topoSet"; fail=1
fi
if run "$WORK/control/planes" && compare "$WORK/control/planes" > /dev/null; then
    echo "control (moved planes) unexpectedly PASSED"; fail=1
else
    echo "control (moved planes) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "topoSet2412 validation PASSED"; else echo "topoSet2412 validation FAILED"; exit 1; fi

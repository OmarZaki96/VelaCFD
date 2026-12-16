#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela extrudeMesh` on OpenFOAM 13 (Foundation) cases against the log and
# mesh OpenFOAM 13's extrudeMesh wrote, stored gzipped in
# tests/utilities/data/extrudeMesh13 (CI has no OpenFOAM 13). Cases from
# make_extrude_mesh13_cases.py (meshed with vela blockMesh, gated by
# blockMesh13): a wedge touching its axis (edge collapse), the older
# `extrudeModel plane;` form from -dict with flipped normals,
# constructFrom mesh with a graded linearNormal (cellSet addedCells), and
# linearDirection from two patches, and the path model along a gzipped
# OBJ polyline (constructFrom mesh).
#
# The mesh files from their FoamFile line on and the log from "Create
# time" on (the case path replaced by CASE) must be identical. Must-fail
# controls: the wedge with angle 5.0001 and the path with one curve point
# moved by 1e-6 must FAIL against their references. MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/extrude_mesh13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "extrude_mesh13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: extrude_mesh13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/extrudeMesh13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="wedge plane mesh direction path"
FILES="points faces owner neighbour boundary sets/addedCells"
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p' | sed "s|$1|CASE|g"; }
CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
run() {  # case dir
    (cd "$1" && "${CMD[@]}" blockMesh > log.blockMesh 2>&1 &&
        xargs -0 -a args "${CMD[@]}" extrudeMesh > log.extrudeMesh 2>&1)
}

rm -rf "$WORK/gen"
python3 "$HERE/make_extrude_mesh13_cases.py" "$WORK/gen"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v extrudeMesh >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        run "$WORK/gen/$c" || { echo "OpenFOAM failed for $c"; exit 1; }
        mkdir -p "$REF/$c"
        logBody "$WORK/gen/$c" < "$WORK/gen/$c/log.extrudeMesh" | gzip -9n > "$REF/$c/log.gz"
        for f in $FILES; do
            p="$WORK/gen/$c/constant/polyMesh/$f"
            [ -f "$p" ] && body < "$p" | gzip -9n > "$REF/$c/$(basename "$f").gz"
        done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case name, case dir -> 0 when log and mesh match
    local r=0 f p
    cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody "$2" < "$2/log.extrudeMesh") || { echo "  log differs"; r=1; }
    for f in $FILES; do
        p="$2/constant/polyMesh/$f"
        if [ -f "$REF/$1/$(basename "$f").gz" ]; then
            cmp -s <(gunzip -c "$REF/$1/$(basename "$f").gz") <(body < "$p" 2>/dev/null) || { echo "  $f differs"; r=1; }
        elif [ -f "$p" ]; then
            echo "  $f written but OpenFOAM 13 wrote none"; r=1
        fi
    done
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/gen/$c" && compare "$c" "$WORK/gen/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -5 "$WORK/gen/$c/log.extrudeMesh" || true; fail=1
    fi
done

rm -rf "$WORK/control"
python3 "$HERE/make_extrude_mesh13_cases.py" "$WORK/control" 5.0001 1e-6
if run "$WORK/control/wedge" && compare wedge "$WORK/control/wedge" > /dev/null; then
    echo "control (wedge angle 5.0001) unexpectedly PASSED"; fail=1
else
    echo "control (wedge angle 5.0001) FAILED as expected"
fi
if run "$WORK/control/path" && compare path "$WORK/control/path" > /dev/null; then
    echo "control (path point moved 1e-6) unexpectedly PASSED"; fail=1
else
    echo "control (path point moved 1e-6) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "extrudeMesh13 validation PASSED"; else echo "extrudeMesh13 validation FAILED"; exit 1; fi

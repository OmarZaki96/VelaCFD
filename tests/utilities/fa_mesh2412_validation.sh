#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela makeFaMesh` on OpenFOAM v2412 cases against the log and area mesh
# v2412's makeFaMesh wrote for the same synthetic cases, stored gzipped in
# tests/utilities/data/makeFaMesh2412 (CI has no v2412). The cases come
# from make_fa_mesh2412_cases.py (system/finite-area and system/
# definitions, regex polyMeshPatches, owner/neighbour matching and its
# neighbour-only fallback, an unused definition, emptyPatch and
# -empty-patch, a named defaultPatch, ASCII and binary); the meshes are
# made by `vela blockMesh`.
#
# The log from "Create time" on and constant/finite-area/faMesh/faceLabels
# and faBoundary (from the FoamFile line) must be identical.
# Must-fail control: one vertex of "plain" moved by 0.01 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/fa_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "fa_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: fa_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/makeFaMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="plain binary"
FILES="faceLabels faBoundary"
FA=constant/finite-area/faMesh
rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_fa_mesh2412_cases.py" "$WORK/cases"
python3 "$HERE/make_fa_mesh2412_cases.py" "$WORK/control" 3.01

body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    BLOCK=(blockMesh); MAKE=(makeFaMesh)
else
    BLOCK=("$BUILD/vela" blockMesh); MAKE=("$BUILD/vela" makeFaMesh)
fi
run() {  # case dir
    local args
    read -r -a args < "$1/args" || true
    (cd "$1" && "${BLOCK[@]}" > log.blockMesh 2>&1 && "${MAKE[@]}" "${args[@]}" > log.makeFaMesh 2>&1)
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v makeFaMesh >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
        mkdir -p "$REF/$c"
        run "$d" || { echo "OpenFOAM failed for $c"; tail -5 "$d"/log.*; exit 1; }
        logBody < "$d/log.makeFaMesh" | gzip -9n > "$REF/$c/log.gz"
        for f in $FILES; do body < "$d/$FA/$f" | gzip -9n > "$REF/$c/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the log and area mesh match
    local r=0 f
    for f in $FILES; do
        if [ ! -f "$2/$FA/$f" ]; then echo "  $f missing"; r=1; continue; fi
        cmp -s <(gunzip -c "$REF/$1/$f.gz") <(body < "$2/$FA/$f") || { echo "  $f differs"; r=1; }
    done
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.makeFaMesh"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.makeFaMesh") | head -6 || true
        r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -n 3 "$WORK/cases/$c"/log.*; fail=1
    fi
done

if run "$WORK/control/plain" && compare plain "$WORK/control/plain" > /dev/null; then
    echo "control (moved vertex) unexpectedly PASSED"; fail=1
else
    echo "control (moved vertex) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "makeFaMesh2412 validation PASSED"; else echo "makeFaMesh2412 validation FAILED"; exit 1; fi

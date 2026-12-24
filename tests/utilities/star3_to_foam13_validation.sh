#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela star3ToFoam` (OpenFOAM 13's star3ToFoam) against the mesh and log
# OpenFOAM 13 wrote for the synthetic pro-STAR v3 mesh of
# make_star3_case.py (hexes and prisms as degenerate hexes, gapped and
# shuffled labels, an unused vertex, a gzipped cell file, triangle
# boundary faces, faces in no region), converted with -scale 2; stored
# gzipped in tests/utilities/data/star3ToFoam13 (CI has no OpenFOAM 13).
#
# The log from "Create time" on and every polyMesh file from its FoamFile
# line on must be identical. Must-fail control: one vertex moved by 1e-4
# must FAIL. MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the
# reference.
#
# Usage: tests/utilities/star3_to_foam13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "star3_to_foam13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: star3_to_foam13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/star3ToFoam13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

FILES="boundary faces neighbour owner points"
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }

CMD=("$BUILD/vela" star3ToFoam)
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=(star3ToFoam)
run() {  # case dir [dx]
    rm -rf "$1"
    python3 "$HERE/make_star3_case.py" "$1" ${2:+"$2"}
    (cd "$1" && "${CMD[@]}" -scale 2 star/block > log 2>&1)
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v star3ToFoam >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    run "$WORK/case" || { echo "OpenFOAM failed"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    logBody < "$WORK/case/log" | gzip -9n > "$REF/log.gz"
    for f in $FILES; do body < "$WORK/case/constant/polyMesh/$f" | gzip -9n > "$REF/$f.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir -> 0 when the log and the mesh match
    local r=0 f
    if ! cmp -s <(gunzip -c "$REF/log.gz") <(logBody < "$1/log"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/log.gz") <(logBody < "$1/log") | head -6 || true; r=1
    fi
    for f in $FILES; do
        if [ ! -f "$1/constant/polyMesh/$f" ] || ! cmp -s <(gunzip -c "$REF/$f.gz") <(body < "$1/constant/polyMesh/$f"); then
            echo "  $f differs"; r=1
        fi
    done
    return $r
}

fail=0
if run "$WORK/case" && compare "$WORK/case"; then echo "PASS block"; else echo "FAIL block"; tail -5 "$WORK/case/log"; fail=1; fi

if run "$WORK/control" 1e-4 && compare "$WORK/control" > /dev/null; then
    echo "control (vertex moved) unexpectedly PASSED"; fail=1
else
    echo "control (vertex moved) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "star3ToFoam13 validation PASSED"; else echo "star3ToFoam13 validation FAILED"; exit 1; fi

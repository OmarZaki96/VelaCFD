#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela subsetMesh -noFields` on OpenFOAM 13 (Foundation) cases against
# the log and mesh OpenFOAM 13's subsetMesh wrote, stored gzipped in
# tests/utilities/data/subsetMesh13 (CI has no OpenFOAM 13). Cases from
# make_subset_mesh13_cases.py (meshed with vela blockMesh, gated by
# blockMesh13): system/subsetMeshDict with a box zone generator and its
# own `patch`, -cellZone with the deprecated -overwrite, and -cellSet
# with -patch and -noOverwrite.
#
# The mesh files from their FoamFile line on and the log from "Create
# time" on must be identical. Must-fail control: the dict case with its
# box 0.2 wider must FAIL. MAKE_REFERENCE=1 with OpenFOAM 13 sourced
# rewrites the reference.
#
# Usage: tests/utilities/subset_mesh13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "subset_mesh13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: subset_mesh13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/subsetMesh13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="dict zone set"
FILES="points faces owner neighbour boundary cellZones"
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }
CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
run() {  # case dir
    (cd "$1" && "${CMD[@]}" blockMesh > log.blockMesh 2>&1 &&
        { [ ! -f keep ] || { mkdir -p constant/polyMesh/sets && cp keep constant/polyMesh/sets/; }; } &&
        xargs -0 -a args "${CMD[@]}" subsetMesh > log.subsetMesh 2>&1)
}
meshDir() { if [ -d "$1/0.5/polyMesh" ]; then echo "$1/0.5/polyMesh"; else echo "$1/constant/polyMesh"; fi; }

rm -rf "$WORK/gen"
python3 "$HERE/make_subset_mesh13_cases.py" "$WORK/gen"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v subsetMesh >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        run "$WORK/gen/$c" || { echo "OpenFOAM failed for $c"; exit 1; }
        mkdir -p "$REF/$c"
        logBody < "$WORK/gen/$c/log.subsetMesh" | gzip -9n > "$REF/$c/log.gz"
        m=$(meshDir "$WORK/gen/$c")
        for f in $FILES; do
            [ -f "$m/$f" ] && body < "$m/$f" | gzip -9n > "$REF/$c/$f.gz"
        done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case name, case dir -> 0 when log and mesh match
    local r=0 f m
    m=$(meshDir "$2")
    cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.subsetMesh") || { echo "  log differs"; r=1; }
    for f in $FILES; do
        if [ -f "$REF/$1/$f.gz" ]; then
            cmp -s <(gunzip -c "$REF/$1/$f.gz") <(body < "$m/$f" 2>/dev/null) || { echo "  $f differs"; r=1; }
        elif [ -f "$m/$f" ]; then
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
        echo "FAIL $c"; tail -5 "$WORK/gen/$c/log.subsetMesh" || true; fail=1
    fi
done

rm -rf "$WORK/control"
python3 "$HERE/make_subset_mesh13_cases.py" "$WORK/control" 0.9
if run "$WORK/control/dict" && compare dict "$WORK/control/dict" > /dev/null; then
    echo "control (box 0.2 wider) unexpectedly PASSED"; fail=1
else
    echo "control (box 0.2 wider) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "subsetMesh13 validation PASSED"; else echo "subsetMesh13 validation FAILED"; exit 1; fi

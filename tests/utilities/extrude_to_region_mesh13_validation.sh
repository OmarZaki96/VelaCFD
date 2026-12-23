#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela extrudeToRegionMesh` on OpenFOAM 13 (Foundation) cases against the
# log and meshes OpenFOAM 13's extrudeToRegionMesh wrote, stored gzipped in
# tests/utilities/data/extrudeToRegionMesh13 (CI has no OpenFOAM 13).
# Cases from make_extrude_to_region_mesh13_cases.py (meshed with vela
# blockMesh and createZones, gated by blockMesh13 and createZones): a film
# extruded into the domain from a patch, an internal faceZone with the mesh
# adapted, a boundary patch with default coupling names and -noOverwrite,
# and 1-D columns.
#
# Every file under a polyMesh directory (sets aside) from its FoamFile line
# on and the log from "Create time" on must be identical, and the same
# files must exist. Must-fail control: the film 0.001 thicker must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/extrude_to_region_mesh13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "extrude_to_region_mesh13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: extrude_to_region_mesh13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/extrudeToRegionMesh13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="film baffle wall oneD"
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }
CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
run() {  # case dir
    (cd "$1" && "${CMD[@]}" blockMesh > log.blockMesh 2>&1 &&
        { [ ! -f system/createZonesDict ] || "${CMD[@]}" createZones > log.createZones 2>&1; } &&
        xargs -0 -a args "${CMD[@]}" extrudeToRegionMesh > log.extrudeToRegionMesh 2>&1)
}
# The mesh files of a case, relative to it, sorted.
meshFiles() { (cd "$1" && find . -path '*/polyMesh/*' -type f ! -path '*/sets/*' | sed 's|^\./||' | sort); }
key() { echo "$1" | tr '/' '%'; }

rm -rf "$WORK/gen"
python3 "$HERE/make_extrude_to_region_mesh13_cases.py" "$WORK/gen"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v extrudeToRegionMesh >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        run "$WORK/gen/$c" || { echo "OpenFOAM failed for $c"; exit 1; }
        mkdir -p "$REF/$c"
        logBody < "$WORK/gen/$c/log.extrudeToRegionMesh" | gzip -9n > "$REF/$c/log.gz"
        meshFiles "$WORK/gen/$c" > "$REF/$c/files"
        while read -r f; do
            body < "$WORK/gen/$c/$f" | gzip -9n > "$REF/$c/$(key "$f").gz"
        done < "$REF/$c/files"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case name, case dir -> 0 when log and meshes match
    local r=0 f
    cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.extrudeToRegionMesh") || { echo "  log differs"; r=1; }
    cmp -s "$REF/$1/files" <(meshFiles "$2") || { echo "  mesh file lists differ"; r=1; }
    while read -r f; do
        cmp -s <(gunzip -c "$REF/$1/$(key "$f").gz") <(body < "$2/$f" 2>/dev/null) || { echo "  $f differs"; r=1; }
    done < "$REF/$1/files"
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/gen/$c" && compare "$c" "$WORK/gen/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -5 "$WORK/gen/$c/log.extrudeToRegionMesh" || true; fail=1
    fi
done

rm -rf "$WORK/control"
python3 "$HERE/make_extrude_to_region_mesh13_cases.py" "$WORK/control" 0.021
if run "$WORK/control/film" && compare film "$WORK/control/film" > /dev/null; then
    echo "control (film 0.001 thicker) unexpectedly PASSED"; fail=1
else
    echo "control (film 0.001 thicker) FAILED as expected"
fi

if [ $fail = 0 ]; then
    echo "extrudeToRegionMesh13 validation PASSED"
else
    echo "extrudeToRegionMesh13 validation FAILED"; exit 1
fi

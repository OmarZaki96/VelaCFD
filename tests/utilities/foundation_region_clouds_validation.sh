#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 14's reconstructPar -allRegions -latestTime on a decomposed
# multi-region case with a cloud in a region, against the files and log
# OpenFOAM 14 wrote for the same processor directories (stored in
# tests/utilities/data/foundationRegionClouds; CI has no OpenFOAM 14).
# The case is OpenFOAM 14's multiRegion/film/cylinderVoF coarsened (blocks
# 3 to 5 cells, 2 layers), its three injectors moved off the x = 0 plane
# (-0.013, 0.013, 0.013), decomposed simple (2 1 1) and run 5 steps on 2
# processors by OpenFOAM 14: 19 parcels in region VoF on both processors,
# the time's uniform/ and VoF/uniform/lagrangian/cloud/ files.
# OpenFOAM 14 reconstructs each region's fields and the region's cloud
# (VoF/lagrangian/cloud), then copies processor0's uniform/ and each
# region's uniform/ ("Collecting uniform files" after the regions).
#
# The written files (from their FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: processor 0's
# cloud removed (its 7 parcels missing from the reconstructed cloud).
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the reference from the
# stored case.
#
# Usage: tests/utilities/foundation_region_clouds_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_region_clouds_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_region_clouds_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationRegionClouds"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

unpack() {  # dir
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar xzf "$REF/case.tgz" -C "$1"
}

run() {  # case dir, out dir
    (cd "$1" && "${V[@]}" reconstructPar -allRegions -latestTime > log.reconstructPar 2>&1) || return 1
    mkdir -p "$2"
    python3 "$HERE/case_bundle.py" "$1" "$2/reconstruct" 0.05
    sed -n '/^Create time/,$p' "$1/log.reconstructPar" | sed "s|$1|CASE|g" > "$2/log"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v reconstructPar >/dev/null || { echo "OpenFOAM 14 is not sourced"; exit 1; }
    unpack "$WORK/case"
    run "$WORK/case" "$WORK/out"
    for s in reconstruct log; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when the files and the log match
    local r=0 s
    for s in reconstruct log; do
        if cmp -s <(gunzip -c "$REF/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from OpenFOAM 14's"
            diff <(gunzip -c "$REF/$s.gz") "$1/$s" | head -n 10 || true
            r=1
        fi
    done
    return $r
}

fail=0
unpack "$WORK/case"
run "$WORK/case" "$WORK/out" || { echo "vela reconstructPar failed"; tail -5 "$WORK/case/log.reconstructPar"; exit 1; }
if compare "$WORK/out"; then echo "PASS case"; else echo "FAIL case"; fail=1; fi

echo "== must-fail control (processor 0's cloud removed)"
unpack "$WORK/control"
rm -r "$WORK/control/processor0/0.05/VoF/lagrangian"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log" 2>&1; then
    echo "must-fail control PASSED: the comparison cannot see the missing parcels"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== foundationRegionClouds validation: PASS"; else echo "== foundationRegionClouds validation: FAIL"; exit 1; fi

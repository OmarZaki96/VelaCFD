#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's reconstructPar rebuilding the complete mesh from the
# processor meshes (domainDecomposition::reconstruct: tree merge through
# the procBoundary patches, processor patches removed, the complete mesh,
# cellProc and the processor addressing written), against the files and
# logs OpenFOAM 13 wrote for the same synthetic case (stored gzipped in
# tests/utilities/data/foundationParRebuild; CI has no OpenFOAM 13). Case
# from make_foundation_par_region_cases.py (a fluid and a heater region,
# ASCII at writePrecision 8, so the rebuilt points show the 10-digit
# minimum): decomposePar -allRegions, a copied later time, then with the
# fluid's complete mesh deleted and the heater's processor addressing
# deleted, reconstructPar -allRegions (both regions rebuilt); finally with
# the heater's complete mesh deleted, reconstructPar -region heater
# -latestTime.
#
# After each step the case's files (from their FoamFile line on) and the
# log from "Create time" on must be identical. Must-fail control: the
# heater mesh with one cell column more must FAIL. MAKE_REFERENCE=1 with
# OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation_par_rebuild_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_par_rebuild_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_par_rebuild_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationParRebuild"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

logBody() {  # case dir, log -> the log from "Create time" on, comparable
    sed -n '/^Create time/,$p' "$1/$2" | grep -v 'Finished decomposition in ' | sed "s|$1|CASE|g"
}

steps() {  # case dir, out dir
    local c=$1 o=$2 p
    mkdir -p "$o"
    (cd "$c" && "${V[@]}" blockMesh -region fluid > log.blockMesh.fluid 2>&1 &&
        "${V[@]}" blockMesh -region heater > log.blockMesh.heater 2>&1 &&
        "${V[@]}" decomposePar -allRegions > log.decompose 2>&1)
    for p in "$c"/processor*; do cp -rL "$p/0" "$p/0.5"; done
    rm -rf "${c:?}/constant/fluid/polyMesh" "$c"/processor*/constant/heater/polyMesh/*ProcAddressing
    (cd "$c" && "${V[@]}" reconstructPar -allRegions > log.rebuild 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/rebuild" .
    logBody "$c" log.rebuild > "$o/rebuild.log"
    rm -rf "${c:?}/constant/heater/polyMesh" "$c/0.5"
    (cd "$c" && "${V[@]}" reconstructPar -region heater -latestTime > log.region 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/region" .
    logBody "$c" log.region > "$o/region.log"
}
STEPS="rebuild rebuild.log region region.log"

rm -rf "$WORK/cases"
python3 "$HERE/make_foundation_par_region_cases.py" "$WORK/cases"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v reconstructPar >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    steps "$WORK/cases/case" "$WORK/out"
    mkdir -p "$REF"
    for s in $STEPS; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS; do
        if cmp -s <(gunzip -c "$REF/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from OpenFOAM 13's"; r=1
        fi
    done
    return $r
}

fail=0
steps "$WORK/cases/case" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK/cases/case"/log.*; exit 1; }
if compare "$WORK/out"; then echo "PASS case"; else echo "FAIL case"; fail=1; fi

echo "== must-fail control (heater mesh with one cell column more)"
rm -rf "$WORK/control"
python3 "$HERE/make_foundation_par_region_cases.py" "$WORK/control" 11
steps "$WORK/control/case" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the heater mesh"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== foundationParRebuild validation: PASS"; else echo "== foundationParRebuild validation: FAIL"; exit 1; fi

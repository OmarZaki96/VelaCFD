#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's decomposePar/reconstructPar on a multi-region Foundation
# case (controlDict regionSolvers), against the files and logs OpenFOAM 13
# wrote for the same synthetic case (stored gzipped in
# tests/utilities/data/foundationParRegions; CI has no OpenFOAM 13). Case
# from make_foundation_par_region_cases.py: blockMesh -region per region,
# decomposePar -allRegions (region-prefixed log, extrapolatedCalculated
# evaluated on read), a copied later time, reconstructPar -allRegions,
# reconstructPar -latestTime -allRegions (0/ dropped, so constant/), then
# with the processors removed decomposePar -region heater, and finally
# decomposePar -allRegions -noFields followed by decomposePar -fields
# -allRegions (fields onto the existing decomposition; the heater's patch
# "wall" clashes with the wall group, so OpenFOAM 13 warns at the first
# field it reads), and last decomposePar -allRegions -copyZero -cellProc
# (each region's cellProc, then the start time copied undecomposed to every
# processor; files only), then decomposePar -fields -copyZero onto the
# existing processor meshes.
#
# After each step the written files (from their FoamFile line on) and the
# log from "Create time" on (cpu time of the decomposition taken out) must
# be identical. Must-fail control: the heater mesh with one cell column
# more must FAIL. MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the
# reference.
#
# Usage: tests/utilities/foundation_par_regions_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_par_regions_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_par_regions_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationParRegions"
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
        "${V[@]}" blockMesh -region heater > log.blockMesh.heater 2>&1)
    (cd "$c" && "${V[@]}" decomposePar -allRegions > log.decompose 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/decompose" .
    logBody "$c" log.decompose > "$o/decompose.log"
    for p in "$c"/processor*; do cp -rL "$p/0" "$p/0.5"; done
    (cd "$c" && "${V[@]}" reconstructPar -allRegions > log.reconstruct 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/reconstruct" 0.5
    logBody "$c" log.reconstruct > "$o/reconstruct.log"
    rm -rf "${c:?}/0.5" "$c"/processor*/0.5
    (cd "$c" && "${V[@]}" reconstructPar -latestTime -allRegions > log.latest 2>&1)
    logBody "$c" log.latest > "$o/latest.log"
    rm -rf "$c"/processor*
    (cd "$c" && "${V[@]}" decomposePar -region heater > log.region 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/region" .
    logBody "$c" log.region > "$o/region.log"
    rm -rf "$c"/processor*
    (cd "$c" && "${V[@]}" decomposePar -allRegions -noFields > log.noFields 2>&1 &&
        "${V[@]}" decomposePar -fields -allRegions > log.fields 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/fields" .
    logBody "$c" log.noFields > "$o/noFields.log"
    logBody "$c" log.fields > "$o/fields.log"
    rm -rf "$c"/processor*
    (cd "$c" && "${V[@]}" decomposePar -allRegions -copyZero -cellProc > log.copyZero 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/copyZero" .
    find "$c/0" -name cellProc -delete
    for p in "$c"/processor*; do rm -rf "${p:?}/0"; done
    (cd "$c" && "${V[@]}" decomposePar -fields -copyZero > log.fieldsCopyZero 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/fieldsCopyZero" .
}
STEPS="decompose decompose.log reconstruct reconstruct.log latest.log region region.log fields noFields.log fields.log copyZero fieldsCopyZero"

rm -rf "$WORK/cases"
python3 "$HERE/make_foundation_par_region_cases.py" "$WORK/cases"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v decomposePar >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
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
steps "$WORK/cases/case" "$WORK/out" || { echo "vela failed"; tail -5 "$WORK/cases/case"/log.*; exit 1; }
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

if [ "$fail" = 0 ]; then echo "== foundationParRegions validation: PASS"; else echo "== foundationParRegions validation: FAIL"; exit 1; fi

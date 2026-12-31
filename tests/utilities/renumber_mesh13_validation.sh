#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's renumberMesh (overwrite by default, -noOverwrite, the
# deprecated -overwrite, -noFields, timeSelector::select0 times, "Reading
# geometric fields" log with the patch-group clash warning, points at
# writePrecision, no empty zone files) against the files and logs OpenFOAM
# 13 wrote for the same synthetic case (stored gzipped in
# tests/utilities/data/renumberMesh13; CI has no OpenFOAM 13). Case from
# make_foundation_par_region_cases.py (a fluid and a heater region with
# fields; the heater's patch "wall" clashes with the wall group):
# renumberMesh -region fluid, then -region heater -noOverwrite, then
# -region heater -overwrite -noFields, then the fluid region decomposed on
# 3 processors and renumbered with -parallel (processor patches and maps).
#
# After each step the case's files (from their FoamFile line on) and the
# log from "Create time" on must be identical. Must-fail control: the
# heater mesh with one cell column more must FAIL. MAKE_REFERENCE=1 with
# OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/renumber_mesh13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "renumber_mesh13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: renumber_mesh13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/renumberMesh13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

logBody() {  # case dir, log -> the log from "Create time" on, comparable
    sed -n '/^Create time/,$p' "$1/$2" | grep -v 'Finished decomposition in ' | sed "s|$1|CASE|g"
}

steps() {  # case dir, out dir
    local c=$1 o=$2
    mkdir -p "$o"
    (cd "$c" && "${V[@]}" blockMesh -region fluid > log.blockMesh.fluid 2>&1 &&
        "${V[@]}" blockMesh -region heater > log.blockMesh.heater 2>&1)
    # hexRef8 data on the fluid mesh: cellLevel follows its cells.
    python3 "$HERE/add_hex_levels.py" "$c/constant/fluid/polyMesh"
    (cd "$c" && "${V[@]}" renumberMesh -region fluid > log.fluid 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/fluid" .
    logBody "$c" log.fluid > "$o/fluid.log"
    (cd "$c" && "${V[@]}" renumberMesh -region heater -noOverwrite > log.noOverwrite 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/noOverwrite" .
    logBody "$c" log.noOverwrite > "$o/noOverwrite.log"
    rm -rf "${c:?}/0.5"
    (cd "$c" && "${V[@]}" renumberMesh -region heater -overwrite -noFields > log.noFields 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/noFields" .
    logBody "$c" log.noFields > "$o/noFields.log"
    # Decomposed: the fluid region on 3 processors, renumbered in place with
    # its processor patches and decomposition maps.
    (cd "$c" && "${V[@]}" decomposePar -region fluid -noFields > log.decompose 2>&1 &&
        $MPIRUN -np 3 "${V[@]}" renumberMesh -parallel -region fluid -noFields > log.parallel 2>&1)
    for p in 0 1 2; do
        python3 "$HERE/case_bundle.py" "$c/processor$p" "$o/parallel$p" .
    done
    logBody "$c" log.parallel | grep -v '^\[' > "$o/parallel.log"
}
STEPS="fluid fluid.log noOverwrite noOverwrite.log noFields noFields.log parallel0 parallel1 parallel2 parallel.log"
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"

rm -rf "$WORK/cases"
python3 "$HERE/make_foundation_par_region_cases.py" "$WORK/cases"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v renumberMesh >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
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

if [ "$fail" = 0 ]; then echo "== renumberMesh13 validation: PASS"; else echo "== renumberMesh13 validation: FAIL"; exit 1; fi

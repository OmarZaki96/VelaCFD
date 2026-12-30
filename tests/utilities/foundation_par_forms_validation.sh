#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's file forms and decomposePar/reconstructPar dialect on a
# Foundation case (controlDict `application foamRun`), against the files
# and logs OpenFOAM 13 wrote for the same synthetic cases (stored gzipped
# in tests/utilities/data/foundationParForms; CI has no OpenFOAM 13).
# Cases from make_foundation_par_cases.py, ASCII (2 processors) and binary
# (3 processors): blockMesh (a patch in two groups), setFields from
# alpha.water.orig, decomposePar -cellProc (prghTotalPressure,
# fixedFluxPressure, empty patch lists, cellProc, linked 0/uniform, an inline
# coded Function1), a
# reconstructPar with no time beyond 0 (OpenFOAM 13 selects constant/), a
# copied later time, reconstructPar, reconstructPar -newTimes,
# reconstructPar -withZero -fields '(U T)' -rm, decomposePar -force
# -copyZero, decomposePar -force -noFields.
#
# After each step the written files (from their FoamFile line on, so
# every header entry counts) and the log from "Create time" on (cpu time
# of the decomposition taken out, case path as CASE) must be identical.
# Must-fail control: the setFields box one cell column narrower must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation_par_forms_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_par_forms_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_par_forms_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationParForms"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

logBody() {  # case dir, log -> the log from "Create time" on, comparable
    # (OpenFOAM's dynamicCode compilation lines for the coded Function1 left
    # out: VelaCFD writes the code without compiling it.)
    sed -n '/^Create time/,$p' "$1/$2" | grep -v '^Finished decomposition in ' |
        grep -Ev '^(Using dynamicCode |Creating new library |"/|Invoking "wmake |wmake libso |    (ln|wmkdep|Ctoo|ld): )' |
        sed "s|$1|CASE|g"
}

# steps <case dir> <out dir>: run the steps, bundle each step's files and log.
steps() {
    local c=$1 o=$2 p
    mkdir -p "$o"
    (cd "$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/mesh" constant/polyMesh
    (cd "$c" && "${V[@]}" setFields > log.setFields 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/setFields" 0
    logBody "$c" log.setFields > "$o/setFields.log"
    (cd "$c" && "${V[@]}" decomposePar -cellProc > log.decompose 2>&1)
    rm -rf "${c:?}/dynamicCode"  # (OpenFOAM's compiled coded Function1)
    python3 "$HERE/case_bundle.py" "$c" "$o/decompose" .
    logBody "$c" log.decompose > "$o/decompose.log"
    (cd "$c" && "${V[@]}" reconstructPar > log.constant 2>&1)
    logBody "$c" log.constant > "$o/constant.log"
    for p in "$c"/processor*; do cp -rL "$p/0" "$p/0.5"; done
    (cd "$c" && "${V[@]}" reconstructPar > log.reconstruct 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/reconstruct" 0.5
    logBody "$c" log.reconstruct > "$o/reconstruct.log"
    (cd "$c" && "${V[@]}" reconstructPar -newTimes > log.newTimes 2>&1)
    logBody "$c" log.newTimes > "$o/newTimes.log"
    (cd "$c" && "${V[@]}" reconstructPar -withZero -fields '(U T)' -rm > log.rm 2>&1)
    rm -rf "${c:?}/dynamicCode"  # (OpenFOAM's compiled coded Function1)
    python3 "$HERE/case_bundle.py" "$c" "$o/rm" .
    logBody "$c" log.rm > "$o/rm.log"
    (cd "$c" && "${V[@]}" decomposePar -force -copyZero > log.copyZero 2>&1)
    rm -rf "${c:?}/dynamicCode"  # (OpenFOAM's compiled coded Function1)
    python3 "$HERE/case_bundle.py" "$c" "$o/copyZero" .
    logBody "$c" log.copyZero > "$o/copyZero.log"
    (cd "$c" && "${V[@]}" decomposePar -force -noFields > log.noFields 2>&1)
    rm -rf "${c:?}/dynamicCode"  # (OpenFOAM's compiled coded Function1)
    python3 "$HERE/case_bundle.py" "$c" "$o/noFields" .
    logBody "$c" log.noFields > "$o/noFields.log"
}
STEPS="mesh setFields setFields.log decompose decompose.log constant.log reconstruct reconstruct.log newTimes.log rm rm.log
copyZero copyZero.log noFields noFields.log"

rm -rf "$WORK/cases"
python3 "$HERE/make_foundation_par_cases.py" "$WORK/cases"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v decomposePar >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for k in ascii binary; do
        steps "$WORK/cases/$k" "$WORK/out-$k"
        mkdir -p "$REF/$k"
        for s in $STEPS; do gzip -9n -c "$WORK/out-$k/$s" > "$REF/$k/$s.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case kind, out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS; do
        if cmp -s <(gunzip -c "$REF/$1/$s.gz") "$2/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from OpenFOAM 13's"; r=1
        fi
    done
    return $r
}

fail=0
for k in ascii binary; do
    echo "== $k"
    steps "$WORK/cases/$k" "$WORK/out-$k" || { echo "vela failed ($k)"; tail -5 "$WORK/cases/$k"/log.*; exit 1; }
    if compare "$k" "$WORK/out-$k"; then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
done

echo "== must-fail control (setFields box one cell column narrower)"
rm -rf "$WORK/control"
python3 "$HERE/make_foundation_par_cases.py" "$WORK/control"
sed -i 's/0.1461 0.1123 1/0.1380 0.1123 1/' "$WORK/control/ascii/system/setFieldsDict"
steps "$WORK/control/ascii" "$WORK/out-control" > /dev/null 2>&1 || true
if compare ascii "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the setFields box"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== foundationParForms validation: PASS"; else echo "== foundationParForms validation: FAIL"; exit 1; fi

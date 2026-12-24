#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela setAtmBoundaryLayer` (OpenFOAM 13's setAtmBoundaryLayer) against
# the fields and log OpenFOAM 13 wrote for the synthetic case of
# make_set_atm_boundary_layer_case.py (a graded tilted box; inlet, ground,
# outlet, symmetry and stack-like patch types; k read from k.orig; the
# dictionary #included with nested ${...}), run plainly and with
# -dict system/atmLowerDict (Ulower/kLower/epsilonLower, ground above the
# lowest cells); stored gzipped in tests/utilities/data/setAtmBoundaryLayer13
# (CI has no OpenFOAM 13). The mesh comes from blockMesh (vela blockMesh
# here, identical to OpenFOAM 13's, gate blockMesh13).
#
# The log from "Create time" on and U, k, epsilon from their FoamFile line
# on must be identical. Must-fail control: Uref 5.001 must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/set_atm_boundary_layer13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "set_atm_boundary_layer13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: set_atm_boundary_layer13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/setAtmBoundaryLayer13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

FIELDS="U k epsilon"
RUNS="plain lower"
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }

CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
run() {  # case dir, run name [Uref]
    local opts=()
    [ "$2" = lower ] && opts=(-dict system/atmLowerDict)
    rm -rf "$1"
    python3 "$HERE/make_set_atm_boundary_layer_case.py" "$1" ${3:+"$3"}
    (cd "$1" && "${CMD[@]}" blockMesh > log.blockMesh 2>&1 && "${CMD[@]}" setAtmBoundaryLayer "${opts[@]}" > log 2>&1)
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v setAtmBoundaryLayer >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for r in $RUNS; do
        run "$WORK/$r" $r || { echo "OpenFOAM failed ($r)"; exit 1; }
        logBody < "$WORK/$r/log" | gzip -9n > "$REF/$r.log.gz"
        for f in $FIELDS; do body < "$WORK/$r/0/$f" | gzip -9n > "$REF/$r.$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir, run name -> 0 when the log and the fields match
    local r=0 f
    if ! cmp -s <(gunzip -c "$REF/$2.log.gz") <(logBody < "$1/log"); then
        echo "  $2 log differs:"; diff <(gunzip -c "$REF/$2.log.gz") <(logBody < "$1/log") | head -6 || true; r=1
    fi
    for f in $FIELDS; do
        if [ ! -f "$1/0/$f" ] || ! cmp -s <(gunzip -c "$REF/$2.$f.gz") <(body < "$1/0/$f"); then
            echo "  $2 $f differs"; r=1
        fi
    done
    return $r
}

fail=0
for r in $RUNS; do
    if run "$WORK/$r" $r && compare "$WORK/$r" $r; then echo "PASS $r"; else echo "FAIL $r"; tail -5 "$WORK/$r/log"; fail=1; fi
done

if run "$WORK/control" plain 5.001 && compare "$WORK/control" plain > /dev/null; then
    echo "control (Uref 5.001) unexpectedly PASSED"; fail=1
else
    echo "control (Uref 5.001) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "setAtmBoundaryLayer13 validation PASSED"; else echo "setAtmBoundaryLayer13 validation FAILED"; exit 1; fi

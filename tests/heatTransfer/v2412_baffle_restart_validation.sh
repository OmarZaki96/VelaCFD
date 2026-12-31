#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a restart with a 3D thermal baffle region in OpenFOAM
# v2412's circuitBoardCooling tutorial (buoyantSimpleFoam, kEpsilon, a 1D
# baffle and a 3D baffle region with a volumetric heat source Q). v2412
# writes Q with the region's fields and reads it back on a restart (v1912
# does neither), so a restart needs it: without it the baffle restarted
# with no heat source and its temperature was 28% off.
# VelaCFD runs 10 iterations writing at 5, then restarts from its own 5 to
# 10; the result is compared with OpenFOAM v2412 doing the same (its own
# run to 5, then restarted), stored in data/v2412BaffleRestart/ref. A
# restart is not the uninterrupted run (v2412's own differ by 1.5e-4), so
# the reference is v2412's restart. The case (data/.../case.tar.gz) is the
# tutorial meshed by its Allrun, with tight linear solvers.
# Every field must agree within 1e-6 of its largest reference value (they
# agree to ~3e-8). Must-fail control: the restart without the written Q.
#
# Usage: tests/heatTransfer/v2412_baffle_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2412_baffle_restart_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_baffle_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412BaffleRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-6
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref/baffle3DRegion"
for f in T U p_rgh baffle3DRegion/T; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done
# restartRun dir [edit]: run to 10 writing at 5, drop 10, restart from 5
restartRun() {
    rm -rf "${1:?}" && mkdir -p "$1"
    tar -xzf "$DATA/case.tar.gz" -C "$1"
    (cd "$1" && "$VELA" -strict > log.straight 2>&1) || { tail -20 "$1/log.straight"; return 1; }
    [ -f "$1/5/baffle3DRegion/T" ] || { echo "  no time 5 written"; return 1; }
    rm -rf "${1:?}/10"
    [ -z "${2:-}" ] || eval "$2"
    sed -i 's/^startFrom .*/startFrom       latestTime;/' "$1/system/controlDict"
    (cd "$1" && "$VELA" -strict > log.restart 2>&1) || { tail -20 "$1/log.restart"; return 1; }
}
compare() {  # case-dir
    local ok=0
    python3 "$FIELDS" "$1/10" "$ref" "$TOL" T@300 U p_rgh@100000 || ok=1
    python3 "$FIELDS" "$1/10/baffle3DRegion" "$ref/baffle3DRegion" "$TOL" T@300 || ok=1
    return $ok
}
fail=0
echo "== v2412 circuitBoardCooling restarted from VelaCFD's own time 5, against v2412's restart"
c="$WORK/run"
restartRun "$c" || fail=1
[ -f "$c/5/baffle3DRegion/Q" ] || { echo "  Q not written with the baffle's fields  FAILED"; fail=1; }
[ $fail = 1 ] || compare "$c" || { echo "FAILED"; fail=1; }
echo "== must-fail control: the restart without the written Q"
ctl="$WORK/control"
if restartRun "$ctl" 'rm -f "$1/5/baffle3DRegion/Q"'; then
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "  must-fail control PASSED: the comparison cannot see it"; fail=1
    else
        echo "  must-fail control: fails as required"
    fi
else
    echo "  must-fail control: the run failed"; fail=1
fi
if [ $fail = 0 ]; then
    echo "== v2412 baffle restart validation: PASS"
else
    echo "== v2412 baffle restart validation: FAIL"
    exit 1
fi

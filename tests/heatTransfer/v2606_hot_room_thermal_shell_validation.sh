#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2606's thermal shell names, on the
# v2412HotRoomThermalShell case written the v2606 way: the shell fields
# carry no region suffix (Ts, and the thickness field named by `h hs`), the
# gas temperature is `Tprimary` (v2412: `T`), and faOptions sits in
# system/finite-area/ with the shell temperature as `Ts` (default "Ts" plus
# the suffix hint) instead of v2412's `T`. The physics is v2412's.
# OpenFOAM v1912, which CI installs, has no thermal shells, so the results
# are compared with what OpenFOAM v2606 (2606.0~rc2) computed for the same
# case, stored in tests/heatTransfer/data/v2606HotRoomThermalShell/ref
# (time 5, 17 digits).
#
# Every field must agree within 1e-6 of its largest reference value. Must-fail
# controls: the external heat transfer coefficient 10.1 instead of 10, the
# shell without qr, and the shell 1.01 mm thick. A case asking for the
# region suffix (suffixing default) must stop: its Ts_ceilingShell field
# does not exist. Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2606 sourced rewrites the stored reference.
#
# Usage: tests/heatTransfer/v2606_hot_room_thermal_shell_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2606_hot_room_thermal_shell_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2606_hot_room_thermal_shell_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2606HotRoomThermalShell"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-6
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# runVela dir: mesh, area mesh, solve
runVela() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" topoSet > log.topoSet 2>&1 &&
        "$VELA" createPatch -overwrite > log.createPatch 2>&1 && "$VELA" makeFaMesh > log.makeFaMesh 2>&1 &&
        "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1"/log.* 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        createPatch -overwrite > log.createPatch 2>&1 && makeFaMesh > log.makeFaMesh 2>&1 &&
        buoyantPimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref/finite-area"
    for f in T U k epsilon nut p_rgh G; do gzip -9c "$c/5/$f" > "$DATA/ref/$f.gz"; done
    gzip -9c "$c/5/finite-area/Ts" > "$DATA/ref/finite-area/Ts.gz"
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref/finite-area"
for f in T U k epsilon nut p_rgh G finite-area/Ts; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done

compare() {  # case-dir
    local ok=0
    python3 "$FIELDS" "$1/5" "$ref" "$TOL" T@300 U k epsilon nut p_rgh@100000 G || ok=1
    python3 "$FIELDS" "$1/5/finite-area" "$ref/finite-area" "$TOL" Ts@300 || ok=1
    return $ok
}

fail=0
echo "== v2606 thermal shell names, 5 time steps, against stored OpenFOAM v2606 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for f in T U k epsilon finite-area/Ts; do cmp -s "$c/5/$f" "$d/5/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label file sed-expression
control() {
    local label=$1 file=$2 expr=$3 ctl="$WORK/control"
    fresh "$ctl"
    sed -i "$expr" "$ctl/$file"
    if cmp -s "$ctl/$file" "$DATA/case/$file"; then
        echo "must-fail control ($label): the edit changed nothing"
        fail=1
        return
    fi
    runVela "$ctl" || { echo "must-fail control ($label): the run failed"; fail=1; return; }
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($label): fails as required"
    fi
}
echo "== must-fail controls"
control "external h 10.1" system/finite-area/faOptions 's/^\(    h  *\)10;/\110.1;/'
control "shell without qr" 0/T 's/^\(        qr  *\)qr;/\1none;/'
control "shell 1.01 mm" 0/T 's/^\(        thickness  *\)1e-3;/\11.01e-3;/'

echo "== suffixing default (fields Ts_ceilingShell, which the case lacks)"
sfx="$WORK/suffix"
fresh "$sfx"
sed -i 's/^\(        thermalShellModel  *thermalShell;\)/\1\n        suffixing           default;/' "$sfx/0/T"
grep -q "suffixing" "$sfx/0/T" || { echo "  the edit changed nothing  FAILED"; fail=1; }
if runVela "$sfx" > /dev/null 2>&1; then
    echo "  ran without Ts_ceilingShell  FAILED"
    fail=1
elif grep -q "Ts_ceilingShell" "$sfx/log.vela"; then
    echo "  stops on the missing Ts_ceilingShell (as required)"
else
    tail -3 "$sfx/log.vela"
    echo "  stopped for another reason  FAILED"
    fail=1
fi

if [ $fail = 0 ]; then
    echo "== v2606 thermal shell names validation: PASS"
else
    echo "== v2606 thermal shell names validation: FAIL"
    exit 1
fi

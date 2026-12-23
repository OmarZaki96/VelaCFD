#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's roomWithThickCeiling tutorial
# (buoyantSimpleFoam, kEpsilon): the ceiling is a one-sided thermalBaffle
# (`internal false`: a 50-layer solid region extruded from an outside wall,
# its top an ordinary fixedValue patch), and the inlet wall temperature is a
# v2412 `expression` Function1 (300 K, 302 K from t = 5). The case files
# carry v2412's banner, so Vela applies v2412's rules: wall distances across
# touching wall patches (cellDistFuncs::useCombinedWallPatch), which set the
# epsilon of the room's four corner cells.
# OpenFOAM v1912, which CI installs, has none of these, so the results are
# compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/heatTransfer/data/v2412RoomThickCeiling/ref (time 10, 17 digits).
#
# The case (data/.../case) is the tutorial with linear convection instead of
# limitedLinear, the outlet wall's temperature zeroGradient instead of
# inletOutlet, and tight linear solvers: in this nearly still room both
# originals turn round-off into differences (the sign of a wall face's flux
# selects inletOutlet's value; the limiter switches on 1e-17 velocities).
# 10 iterations; every field must agree within 1e-6 of its largest reference
# value (they agree to ~1e-7 for U, ~1e-9 or better for the rest).
# Must-fail controls: the banner of v1912 (v1912's wall distances: corner
# epsilon 19% off), the expression's switch at 6 instead of 5, and the
# baffle's conductivity 0.0101 instead of 0.01. Determinism: a second run
# writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/heatTransfer/v2412_room_thick_ceiling_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_room_thick_ceiling_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_room_thick_ceiling_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412RoomThickCeiling"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-6
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# runVela dir: mesh, mapped ceiling, solve
runVela() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" changeDictionary > log.changeDictionary 2>&1 &&
        "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && changeDictionary > log.changeDictionary 2>&1 &&
        buoyantSimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref/baffle3DRegion"
    for f in T U k epsilon nut p_rgh; do gzip -9c "$c/10/$f" > "$DATA/ref/$f.gz"; done
    gzip -9c "$c/10/baffle3DRegion/T" > "$DATA/ref/baffle3DRegion/T.gz"
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref/baffle3DRegion"
for f in T U k epsilon nut p_rgh baffle3DRegion/T; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done

compare() {  # case-dir
    local ok=0
    python3 "$FIELDS" "$1/10" "$ref" "$TOL" T@300 U k epsilon nut p_rgh@100000 || ok=1
    python3 "$FIELDS" "$1/10/baffle3DRegion" "$ref/baffle3DRegion" "$TOL" T@300 || ok=1
    return $ok
}

fail=0
echo "== v2412 roomWithThickCeiling, 10 iterations, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for f in T U k epsilon baffle3DRegion/T; do cmp -s "$c/10/$f" "$d/10/$f" || same=0; done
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
control "v1912 banner" system/controlDict 's/Version:  v2412/Version:  v1912/'
control "expression switch at 6" 0/T 's/(arg() < 5)/(arg() < 6)/'
control "baffle kappa 0.0101" 0/T 's/kappa           0.01;/kappa           0.0101;/'

if [ $fail = 0 ]; then
    echo "== v2412 roomWithThickCeiling validation: PASS"
else
    echo "== v2412 roomWithThickCeiling validation: FAIL"
    exit 1
fi

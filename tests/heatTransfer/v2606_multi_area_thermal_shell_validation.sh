#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2606 thermal shells on named area meshes (the multi-area layout):
# makeFaMesh -allAreas from constant/finite-area/regionProperties, one area
# definition under system/finite-area/<area>/ and one as
# faMeshDefinition.<area>, per-area faSchemes/faSolution, faOptions.<area>
# in constant/finite-area (floor) and system/finite-area (ceiling), and
# fields under <time>/finite-area/<area>/. Each area covers two wall patches.
# Our own case (a heated floor shell and a cooled ceiling shell in a small
# buoyant room with fvDOM radiation), 5 time steps against stored v2606
# results (OpenFOAM 2606.0~rc2, 17 digits, in
# tests/heatTransfer/data/v2606MultiAreaThermalShell/ref), within 1e-6 of each
# field's largest value; then a determinism rerun and must-fail controls.
#
# Usage: v2606_multi_area_thermal_shell_validation.sh <build-dir> [work-dir]
# MAKE_REFERENCE=1 (with OpenFOAM v2606 sourced) rewrites the stored results.
set -eo pipefail
trap 'echo "v2606_multi_area_thermal_shell_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2606_multi_area_thermal_shell_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2606MultiAreaThermalShell"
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
        "$VELA" createPatch -overwrite > log.createPatch 2>&1 && "$VELA" makeFaMesh -allAreas > log.makeFaMesh 2>&1 &&
        "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1"/log.* 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        createPatch -overwrite > log.createPatch 2>&1 && makeFaMesh -allAreas > log.makeFaMesh 2>&1 &&
        buoyantPimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref/finite-area/ceiling" "$DATA/ref/finite-area/floor"
    for f in T U k epsilon nut p_rgh G finite-area/ceiling/Ts finite-area/floor/Ts; do
        gzip -9c "$c/5/$f" > "$DATA/ref/$f.gz"
    done
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref/finite-area/ceiling" "$ref/finite-area/floor"
for f in T U k epsilon nut p_rgh G finite-area/ceiling/Ts finite-area/floor/Ts; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done

compare() {  # case-dir
    local ok=0
    python3 "$FIELDS" "$1/5" "$ref" "$TOL" T@300 U k epsilon nut p_rgh@100000 G || ok=1
    python3 "$FIELDS" "$1/5/finite-area/ceiling" "$ref/finite-area/ceiling" "$TOL" Ts@300 || ok=1
    python3 "$FIELDS" "$1/5/finite-area/floor" "$ref/finite-area/floor" "$TOL" Ts@300 || ok=1
    return $ok
}

fail=0
echo "== v2606 multi-area thermal shells, 5 time steps, against stored OpenFOAM v2606 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for f in T U k epsilon finite-area/ceiling/Ts finite-area/floor/Ts; do cmp -s "$c/5/$f" "$d/5/$f" || same=0; done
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
control "ceiling external h 10.1 (system/finite-area/faOptions.ceiling)" system/finite-area/faOptions.ceiling \
    's/^\(    h  *\)10;/\110.1;/'
control "floor power 50500 (constant/finite-area/faOptions.floor)" constant/finite-area/faOptions.floor \
    's/^\(    Q  *constant \)50000;/\150500;/'
control "floor shell 2.02 mm" 0/T 's/^\(        thickness  *\)2e-3;/\12.02e-3;/'
control "ceiling Ts 301 at the start" 0/finite-area/ceiling/Ts 's/^internalField   uniform 300;/internalField   uniform 301;/'

if [ $fail = 0 ]; then
    echo "== v2606 multi-area thermal shell validation: PASS"
else
    echo "== v2606 multi-area thermal shell validation: FAIL"
    exit 1
fi

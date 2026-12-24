#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's comfortHotRoom tutorial
# (buoyantSimpleFoam, kEpsilon, a heated room with a 300 m/s start-up
# velocity): the first iteration's k and epsilon start from residual 1 and get
# one PBiCGStab+DILU iteration at relTol 0.1. That single iteration decides
# the path the run takes. With OpenFOAM's sequential (natural order) DILU the
# room reaches a max |U| of 0.76 m/s within the tutorial's 3000 iterations,
# as v2412 does; with Vela's multicolour DILU it takes a long detour and is
# still at 1.78 m/s, with 16 times the eddy viscosity, at iteration 3000 (it
# reaches v2412's state by about 6000: there is no second steady state).
# `preconditioner sequentialDILU;` (OpenFOAM's order) for k, epsilon, U and h
# is the documented way to follow v2412's path
# (docs/numerics.md); this gate checks it at the iteration where the paths
# part.
#
# The case (data/.../case) is the tutorial on a 20x10x30 mesh (the tutorial's
# 40x20x60 halved), without the age and comfort function objects, with
# sequentialDILU for U, h, k and epsilon, and with p_rgh solved to 1e-13 by
# PCG+DIC instead of GAMG (Vela's GAMG hierarchy differs from OpenFOAM's by
# design; the tight solve keeps DIC's order out of the result). 1 iteration;
# every field must agree within 1e-6 of its largest reference value (they
# agree to ~7e-9). The stored reference is what OpenFOAM v2412 computed for
# the same case, with its DILU.
# The run ends with the advisory notice of a steady run that did not meet
# residualControl (once; -strict does not make it an error), and without
# residualControl there is none.
# Must-fail control: the default (multicolour) DILU, nut off by ~1.
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (OpenFOAM has no sequentialDILU: the reference run uses DILU).
#
# Usage: tests/heatTransfer/v2412_comfort_hot_room_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_comfort_hot_room_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_comfort_hot_room_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412ComfortHotRoom"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-6
FIELD_LIST="T@300 U k epsilon nut alphat p_rgh@100000"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
export OMP_NUM_THREADS=1

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# runVela dir [env...]: mesh, inlet/outlet patches, solve
runVela() {
    local d=$1
    shift
    (cd "$d" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" topoSet > log.topoSet 2>&1 &&
        "$VELA" createPatch -overwrite > log.createPatch 2>&1 &&
        env VELA_SOLVER_SELECTION=exact "$@" "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$d/log.vela" 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    sed -i 's/preconditioner  sequentialDILU;/preconditioner  DILU;/' "$c/system/fvSolution"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        createPatch -overwrite > log.createPatch 2>&1 && buoyantSimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref"
    for f in T U k epsilon nut alphat p_rgh; do gzip -9nc "$c/1/$f" > "$DATA/ref/$f.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in T U k epsilon nut alphat p_rgh; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done

compare() {  # case-dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/1" "$ref" "$TOL" $FIELD_LIST
}

fail=0
echo "== v2412 comfortHotRoom, first iteration, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for f in T U k epsilon p_rgh; do cmp -s "$c/1/$f" "$d/1/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

echo "== residualControl notice"
# One iteration does not meet the case's residualControl (1e-6): the run
# (with -strict) ends with the advisory notice, once; without
# residualControl there is none.
n=$(grep -c "without meeting residualControl" "$c/log.vela" || true)
if [ "$n" = 1 ] && grep -q "^    k .*(target 1.00e-06" "$c/log.vela"; then
    echo "  notice printed once, listing k"
else
    echo "  notice missing or repeated ($n)  FAILED"
    fail=1
fi
nr="$WORK/noResidualControl"
fresh "$nr"
sed -i '/residualControl/,/}/d' "$nr/system/fvSolution"
if grep -q residualControl "$nr/system/fvSolution" || ! runVela "$nr"; then
    echo "  run without residualControl failed  FAILED"
    fail=1
elif grep -q "without meeting residualControl" "$nr/log.vela"; then
    echo "  notice printed without residualControl  FAILED"
    fail=1
else
    echo "  no notice without residualControl"
fi

echo "== must-fail control"
ctl="$WORK/control"
fresh "$ctl"
sed -i 's/preconditioner  sequentialDILU;/preconditioner  DILU;/' "$ctl/system/fvSolution"
if cmp -s "$ctl/system/fvSolution" "$DATA/case/system/fvSolution"; then
    echo "must-fail control (multicolour DILU): the edit changed nothing"
    fail=1
elif ! runVela "$ctl" VELA_NATURAL_DIC=0; then
    echo "must-fail control (multicolour DILU): the run failed"
    fail=1
elif compare "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control (multicolour DILU) PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (multicolour DILU): fails as required"
fi

if [ $fail = 0 ]; then
    echo "== v2412 comfortHotRoom validation: PASS"
else
    echo "== v2412 comfortHotRoom validation: FAIL"
    exit 1
fi

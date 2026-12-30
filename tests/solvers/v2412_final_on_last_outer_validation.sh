#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
#
# Validation gate of v2412's PIMPLE/finalOnLastPimpleIterOnly in a solver
# other than pimpleFoam. v2412's pimpleControl applies it to every PIMPLE
# solver: the pressure takes its Final solver settings in the last outer
# iteration only. Case: v2412's rhoPimpleFoam RAS cavity, 3 outer correctors,
# loose non-Final pressure solves (relTol 0.5), two steps, compared with
# stored v2412 results. Must-fail control: the same case with the option off
# (Final settings at the end of every outer iteration) differs by 3e-3.
set -eo pipefail
trap 'echo "v2412_final_on_last_outer_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_final_on_last_outer_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412FinalOnLastOuter"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_FINAL_LAST_TOL:-1e-6}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact
mkdir -p "$WORK/ref/0.02"
for f in U p T; do gunzip -c "$DATA/$f.gz" > "$WORK/ref/0.02/$f"; done
run() {  # name [finalOnLastPimpleIterOnly value]
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$DATA/case.tar.gz" -C "$WORK/$1"
    local c="$WORK/$1/case"
    [ -n "${2:-}" ] && sed -i "s/finalOnLastPimpleIterOnly true;/finalOnLastPimpleIterOnly $2;/" "$c/system/fvSolution"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" -strict -solver rhoPimpleFoam > log.vela 2>&1) || { tail -20 "$c/log.vela"; exit 1; }
}
run cavity
echo "== rhoPimpleFoam cavity, finalOnLastPimpleIterOnly true (v2412)"
python3 "$FIELDS" "$WORK/cavity/case/0.02" "$WORK/ref/0.02" "$TOL" U p T || { echo "FAIL: v2412FinalOnLastOuter"; exit 1; }
run control false
echo "== must-fail control (finalOnLastPimpleIterOnly false)"
if python3 "$FIELDS" "$WORK/control/case/0.02" "$WORK/ref/0.02" "$TOL" U p T; then
    echo "FAIL: the must-fail control passed"; exit 1
fi
echo "PASS: v2412FinalOnLastOuter (and its must-fail control failed as it should)"

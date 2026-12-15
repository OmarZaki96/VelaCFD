#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of `solverSelection auto` (vela/linalg/solver.hpp): on the
# laminar pitzDaily case (simpleFoam, nu 1e-3, 12k cells) run to a tight
# convergence (p 1e-9, U 1e-10; p solved to relTol 0.01, so that auto
# considers krylovAcceleration):
#   - auto with thresholds above this mesh's size must give the same solver
#     log, line for line, as exact;
#   - auto with the thresholds lowered to 1000 cells switches the p solver to
#     krylovAcceleration with magnitude face weights (GAMGPCG in the log, one
#     notice) and must reach OpenFOAM v1912's converged U and p to 1e-6
#     relative to each field's largest value: a different iteration path, the
#     same answer;
#   - must-fail control: the same with nu 1.001e-3 must fail that comparison.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/solver_selection_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: solver_selection_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

fd() { foamDictionary "$@" >/dev/null; }
base="$WORK/base"
rm -rf "$base"
cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$base"
chmod -R u+w "$base"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
fd -entry functions -remove "$base/system/controlDict"
for e in "endTime 3000" "writeInterval 3000" "writeFormat ascii" "writePrecision 12" "runTimeModifiable false"; do
    fd -entry "${e% *}" -set "${e#* }" "$base/system/controlDict"
done
fd -entry simulationType -set laminar "$base/constant/turbulenceProperties"
fd -entry nu -set 1e-3 "$base/constant/transportProperties"
fd -entry SIMPLE/residualControl -set '{ p 1e-9; U 1e-10; }' "$base/system/fvSolution"
fd -entry solvers/p/tolerance -set 1e-12 "$base/system/fvSolution"
fd -entry solvers/p/relTol -set 0.01 "$base/system/fvSolution"
fd -entry 'solvers/"(U|k|epsilon|omega|f|v2)"/tolerance' -set 1e-14 "$base/system/fvSolution"

last() { ls -d "$1"/[1-9]* | sort -g | tail -1; }
run() {  # name selection [env...]
    local c="$WORK/$1" sel=$2
    shift 2
    rm -rf "$c" && cp -r "$base" "$c"
    env VELA_SOLVER_SELECTION="$sel" "$@" "$BUILD/vela" -strict -case "$c" > "$c/log.vela" 2>&1 ||
        { echo "$c: vela failed"; tail "$c/log.vela"; exit 1; }
}
fail=0

of="$WORK/openfoam"
rm -rf "$of" && cp -r "$base" "$of"
(cd "$of" && simpleFoam > log.simpleFoam 2>&1) || { echo "simpleFoam failed"; tail "$of/log.simpleFoam"; exit 1; }

low=(VELA_AUTO_KRYLOV_MIN_CELLS=1000 VELA_AUTO_WEIGHTS_MIN_CELLS=1000)
run exact exact
run autoAbove auto VELA_AUTO_KRYLOV_MIN_CELLS=1000000000 VELA_AUTO_WEIGHTS_MIN_CELLS=1000000000
run autoLow auto "${low[@]}"

echo "== auto, thresholds above the mesh size: same solver log as exact"
if diff <(grep -E 'Solving for|^Time =' "$WORK/exact/log.vela") \
        <(grep -E 'Solving for|^Time =' "$WORK/autoAbove/log.vela") > /dev/null; then
    echo "  identical"
else
    echo "  DIFFERENT"; fail=1
fi
if grep -q "solverSelection auto" "$WORK/autoAbove/log.vela"; then echo "  unexpected switch notice"; fail=1; fi

echo "== auto, thresholds 1000 cells: switched, converged to OpenFOAM's answer"
grep -q "^GAMGPCG:  Solving for p" "$WORK/autoLow/log.vela" || { echo "  p solver did not switch"; fail=1; }
grep -q "solverSelection auto: krylovAcceleration and faceAreaWeights magnitude" "$WORK/autoLow/log.vela" ||
    { echo "  no switch notice"; fail=1; }
echo "  OpenFOAM: $(grep -m1 'converged in' "$of/log.simpleFoam"); vela: $(grep -m1 'converged in' "$WORK/autoLow/log.vela")"
python3 "$COMPARE" "$(last "$WORK/autoLow")" "$(last "$of")" 1e-6 U p || fail=1

echo "== must-fail control: nu 1.001e-3"
ctl="$WORK/control"
rm -rf "$ctl" && cp -r "$base" "$ctl"
fd -entry nu -set 1.001e-3 "$ctl/constant/transportProperties"
env VELA_SOLVER_SELECTION=auto "${low[@]}" "$BUILD/vela" -strict -case "$ctl" > "$ctl/log.vela" 2>&1 ||
    { echo "control run failed"; fail=1; }
if python3 "$COMPARE" "$(last "$ctl")" "$(last "$of")" 1e-6 U p > "$ctl/compare.txt"; then
    echo "  PASSED the comparison, so the gate cannot see the change"; cat "$ctl/compare.txt"; fail=1
else
    echo "  detected (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== solverSelection validation passed"

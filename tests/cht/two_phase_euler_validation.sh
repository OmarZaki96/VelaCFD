#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# chtMultiRegionTwoPhaseEulerFoam against OpenFOAM v1912 on the
# solidQuenching2D tutorial: a 1123 K steel block quenched in 333 K water
# (reacting two-phase Euler fluid region, faceMomentum, mixtureKEpsilon,
# IshiiZuber drag, thermal phase change), coupled through
# turbulentTemperatureTwoPhaseRadCoupledMixed, with wall boiling in the
# film-boiling regime (Spiegler/Zuber/HuaXu/Jeschar/Schroeder/Bromley).
#
#   solidQuenching2D   the tutorial with tight solvers, fixed dt 1e-5,
#                      20 steps
#
# The water fields (alpha.gas, U.gas, U.liquid, p_rgh, T.liquid and T.gas
# as their deviation from 333 K, k.liquid, epsilon.liquid, alphat.liquid,
# wDmdt) and the solid's T (deviation from 1123 K) are compared: the largest
# difference must be below 1e-6 times the largest reference value (the
# codes agree to ~5e-8). Must-fail control: the Bromley film-boiling length
# scale L 1e-3 -> 1.001e-3 in the VelaCFD copy. Determinism: VelaCFD runs
# the case twice and the written fields must be identical bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/cht/two_phase_euler_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: two_phase_euler_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v chtMultiRegionTwoPhaseEulerFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (chtMultiRegionTwoPhaseEulerFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/heatTransfer/chtMultiRegionTwoPhaseEulerFoam/solidQuenching2D" ]; then
        TUT=$d/heatTransfer/chtMultiRegionTwoPhaseEulerFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v chtMultiRegionTwoPhaseEulerFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }

name=solidQuenching2D
t=0.0002
if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then
    echo "== selected cases passed"
    exit 0
fi

# --- the case ------------------------------------------------------------------
c="$WORK/$name"
rm -rf "${c:?}"
cp -r "$TUT/solidQuenching2D" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.*
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && cp -r 0.orig 0 &&
    splitMeshRegions -cellZonesOnly -overwrite > log.splitMeshRegions 2>&1 &&
    setFields -region water > log.setFields 2>&1) || { echo "$name: case setup failed"; exit 1; }
foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
for e in "adjustTimeStep no" "deltaT 1e-5" "endTime $t" "writeControl timeStep" "writeInterval 20" \
    "writeFormat ascii" "writePrecision 17" "timePrecision 8"; do
    set -- $e
    fd -entry "$1" -set "$2" "$c/system/controlDict"
done
ws="$c/system/water/fvSolution"
tight='{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }'
fd -entry solvers/rho -set "$tight" "$ws"
fd -entry solvers/rhoFinal -set "$tight" "$ws"
fd -entry solvers/p_rgh -set '{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }' "$ws"
fd -entry solvers/p_rghFinal -set '{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }' "$ws"
fd -entry 'solvers/"(e|h|k|epsilon).*"' \
    -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; maxIter 2000; }' "$ws"
fd -entry 'solvers/"(U)"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }' "$ws"
fd -entry 'solvers/"(U)Final"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }' "$ws"
fd -entry solvers/h -set "$tight" "$c/system/solid/fvSolution"
fd -entry solvers/hFinal -set "$tight" "$c/system/solid/fvSolution"

# --- run and compare ------------------------------------------------------------
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
fail=0
v="$WORK/${name}_vela"
rm -rf "${v:?}" "${v:?}_control" "${v:?}_again"
cp -r "$c" "$v"
cp -r "$c" "${v}_control"
cp -r "$c" "${v}_again"
(cd "$c" && chtMultiRegionTwoPhaseEulerFoam > log.chtMultiRegionTwoPhaseEulerFoam 2>&1) ||
    { echo "$name: chtMultiRegionTwoPhaseEulerFoam failed"; tail "$c/log.chtMultiRegionTwoPhaseEulerFoam"; exit 1; }
vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; exit 1; }
grep -q "^VelaCFD .* vela (chtMultiRegionTwoPhaseEulerFoam)" "$v/log.vela" ||
    { echo "$name: vela did not run chtMultiRegionTwoPhaseEulerFoam"; fail=1; }

water="alpha.gas U.gas U.liquid p_rgh T.liquid@333 T.gas@333 k.liquid epsilon.liquid alphat.liquid wDmdt.gasAndLiquid"
compareAll() {
    local ok=0
    python3 "$COMPARE" "$1/$t/water" "$c/$t/water" 1e-6 $water | sed 's/^/  water /' || ok=1
    python3 "$COMPARE" "$1/$t/solid" "$c/$t/solid" 1e-6 T@1123 | sed 's/^/  solid /' || ok=1
    return $ok
}
echo "== $name (chtMultiRegionTwoPhaseEulerFoam, t = $t)"
compareAll "$v" || fail=1

# Must-fail control: Bromley's length scale L 1e-3 -> 1.001e-3.
fd -entry boundaryField.water_to_solid.filmBoilingModel.L -set 1.001e-3 "${v}_control/0/water/alphat.liquid"
if ! vela "${v}_control" "${v}_control/log.vela"; then
    echo "$name: control run failed"
    fail=1
elif compareAll "${v}_control" > "${v}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
    cat "${v}_control/compare.txt"
    fail=1
else
    echo "  must-fail control: detected (as required)"
fi

# Determinism: a second run writes the same bytes.
vela "${v}_again" "${v}_again/log.vela" || { echo "$name: second run failed"; fail=1; }
if diff -r "$v/$t" "${v}_again/$t" > /dev/null; then
    echo "  determinism: identical output"
else
    echo "  determinism: the second run differs"
    fail=1
fi

if [ "$fail" = 0 ]; then echo "== selected cases passed"; else echo "== FAILED"; exit 1; fi

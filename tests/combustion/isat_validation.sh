#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of TDAC tabulation (ISAT) against OpenFOAM v1912: the
# reactingFoam tutorial counterFlowFlame2D_GRI_TDAC (GRI-Mech 3.0, DAC
# reduction, ISAT tolerance 1e-4, 2000 leaves, lifetime 100 steps), 200
# steps of 1e-6 s with tight linear solvers and upwind species transport.
#
# VelaCFD's ISAT is its own implementation of the published method (Pope
# 1997; Contino et al. 2011), not a port of v1912's, so the two codes keep
# different tables and retrieve different cells: their results agree to
# about the tabulation tolerance, not to round-off. The gate therefore
# runs the case three times, v1912 with tabulation, v1912 without it (the
# exact chemistry) and VelaCFD with tabulation, and requires VelaCFD's
# error against the exact run to be at most 3x v1912's own error plus a
# tenth of the tolerance in the field's scale (1e-5 for the mass
# fractions, 0.025 K for T; U without one). The heat release Qdot is left
# out: a rate over one step, it moves by tolerance/deltaT wherever one
# cell's retrieve does. The must-fail control runs VelaCFD with an ISAT
# tolerance of 1e-2, which must fail the same check.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/isat_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: isat_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=${VELA_SOLVER_SELECTION:-exact}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/reactingFoam/laminar/counterFlowFlame2D_GRI_TDAC" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/reactingFoam/laminar"
echo "== OpenFOAM: $(command -v reactingFoam), tutorial: $TUT/counterFlowFlame2D_GRI_TDAC, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
T=0.0002
c="$WORK/isat"
rm -rf "$c"
cp -r "$TUT/counterFlowFlame2D_GRI_TDAC" "$c"
chmod -R u+w "$c"
rm -rf "$c"/[1-9]* "$c"/0.[0-9]* "$c"/log.* "$c"/constant/polyMesh
[ -e "$c/system/blockMeshDict" ] || cp "$TUT/counterFlowFlame2D_GRI/system/blockMeshDict" "$c/system/"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry endTime -set $T "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 200 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry 'divSchemes/div(phi,Yi_h)' -set "Gauss upwind" "$c/system/fvSchemes"
for k in Yi '"(U|h|k|epsilon)"' '"(U|h|k|epsilon)Final"'; do
    fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 1000; }" \
        "$c/system/fvSolution"
done
for k in p pFinal; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }" \
        "$c/system/fvSolution"
done
fd -entry reduction/log -set off "$c/constant/chemistryProperties"
fd -entry tabulation/log -set off "$c/constant/chemistryProperties"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }

for k in exact vela control; do
    rm -rf "${c:?}_$k" && cp -r "$c" "${c}_$k"
done
fd -entry tabulation/active -set off "${c}_exact/constant/chemistryProperties"
fd -entry tabulation/tolerance -set 1e-2 "${c}_control/constant/chemistryProperties"

(cd "$c" && reactingFoam > log.reactingFoam 2>&1) || { echo "reactingFoam (ISAT) failed"; tail "$c/log.reactingFoam"; exit 1; }
(cd "${c}_exact" && reactingFoam > log.reactingFoam 2>&1) ||
    { echo "reactingFoam (exact) failed"; tail "${c}_exact/log.reactingFoam"; exit 1; }
fail=0
FIELDS="T:0.025 CH4:1e-5 O2:1e-5 H2O:1e-5 CO2:1e-5 CO:1e-5 H2:1e-5 H:1e-5 O:1e-5 OH:1e-5 CH3:1e-5 U"
for k in vela control; do
    "$BUILD/vela" -strict -case "${c}_$k" > "${c}_$k/log.vela" 2>&1 ||
        { echo "vela ($k) failed"; tail "${c}_$k/log.vela"; exit 1; }
done
echo "== counterFlowFlame2D_GRI_TDAC with ISAT (t = $T)"
# shellcheck disable=SC2086
python3 "$HERE/compare_isat.py" "${c}_vela/$T" "$c/$T" "${c}_exact/$T" 3 $FIELDS || fail=1
# shellcheck disable=SC2086
if python3 "$HERE/compare_isat.py" "${c}_control/$T" "$c/$T" "${c}_exact/$T" 3 $FIELDS > "${c}_control/compare.txt"; then
    echo "  must-fail control (ISAT tolerance 1e-2): PASSED the check, so the gate cannot see the change"
    cat "${c}_control/compare.txt"
    fail=1
elif grep -q "  FAILED$" "${c}_control/compare.txt"; then
    echo "  must-fail control (ISAT tolerance 1e-2): detected (as required)"
else
    echo "  must-fail control: the comparison did not run"
    cat "${c}_control/compare.txt"
    fail=1
fi

if [ "$fail" -ne 0 ]; then
    echo "isat validation: FAILED"
    exit 1
fi
echo "isat validation: VelaCFD's tabulated chemistry is as accurate as v1912's"

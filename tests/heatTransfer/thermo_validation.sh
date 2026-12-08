#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# thermoFoam (energy on a frozen flow field) against OpenFOAM v1912. v1912
# ships no thermoFoam tutorial, so the flow comes from buoyantSimpleFoam's
# hotRadiationRoom (coarsened, 40 iterations); its heater is then raised to
# 600 K and both codes run thermoFoam on that flow:
#
#   frozenSimpleP1   SIMPLE, kEpsilon (alphat as stored), P1 radiation,
#                    one non-orthogonal corrector, 10 iterations
#   frozenPimple     PIMPLE (Euler, dt 2 s), radiation off, linearUpwind,
#                    5 steps
#   frozenPimpleE    the same with sensibleInternalEnergy (div(phiv,p))
#   frozenLaminar    SIMPLE without constant/turbulenceProperties: no
#                    diffusion term at all
#   frozenSource     SIMPLE with a semiImplicitSource on h
#
# T (as its deviation from 300 K), G where solved, and the frozen U, phi and
# alphat are compared: the largest difference must be below 1e-8 times the
# largest reference value. Must-fail control: the heater at 600.6 K instead
# of 600 K in the VelaCFD copy (frozenLaminar: h relaxation 0.2 -> 0.2002).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/heatTransfer/thermo_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: thermo_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v thermoFoam >/dev/null || { echo "OpenFOAM is not sourced (thermoFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/heatTransfer/buoyantSimpleFoam/hotRadiationRoom" ]; then TUT=$d/heatTransfer; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v thermoFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }

# --- the flow ----------------------------------------------------------------
base="$WORK/base"
rm -rf "${base:?}"
cp -r "$TUT/buoyantSimpleFoam/hotRadiationRoom" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.*
sed -i -E "s/hex \(([0-9 ]+)\) \([0-9 ]+\)/hex (\1) (3 3 3)/" "$base/system/blockMeshDict"
foamDictionary -entry functions -remove "$base/system/controlDict" > /dev/null 2>&1 || true
fd -entry endTime -set 40 "$base/system/controlDict"
fd -entry writeInterval -set 40 "$base/system/controlDict"
fd -entry writeFormat -set ascii "$base/system/controlDict"
fd -entry writePrecision -set 17 "$base/system/controlDict"
(cd "$base" && blockMesh > log.blockMesh 2>&1 && buoyantSimpleFoam > log.buoyantSimpleFoam 2>&1) ||
    { echo "base flow failed"; exit 1; }

# newCase name endTime: the flow at iteration 40 as the start, heater 600 K,
# tight solvers.
newCase() {
    local c="$WORK/$1"
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$base/constant" "$base/system" "$c/"
    cp -r "$base/40" "$c/0"
    rm -rf "$c/0/uniform"
    fd -entry boundaryField.box.value -set 'uniform 600' "$c/0/T"
    fd -entry application -set thermoFoam "$c/system/controlDict"
    fd -entry startTime -set 0 "$c/system/controlDict"
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set "$2" "$c/system/controlDict"
    fd -entry SIMPLE.residualControl -remove "$c/system/fvSolution"
    for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
}
# pimpleCase c: PIMPLE, Euler, dt 2 s, linear upwind, no radiation.
pimpleCase() {
    local c=$1
    fd -entry SIMPLE -remove "$c/system/fvSolution"
    fd -entry PIMPLE -set '{ nNonOrthogonalCorrectors 0; }' "$c/system/fvSolution"
    fd -entry relaxationFactors -set '{ equations { h 0.9; e 0.9; } }' "$c/system/fvSolution"
    fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
    fd -entry deltaT -set 2 "$c/system/controlDict"
    fd -entry 'divSchemes/div(phi,h)' -set 'Gauss linearUpwind grad(h)' "$c/system/fvSchemes"
    fd -entry 'divSchemes/div(phi,K)' -set 'Gauss linear' "$c/system/fvSchemes"
    fd -entry radiationModel -set none "$c/constant/radiationProperties"
}

cases=()
declare -A fieldList=()
frozen="U phi alphat"

newCase frozenSimpleP1 10
fd -entry SIMPLE/nNonOrthogonalCorrectors -set 1 "$WORK/frozenSimpleP1/system/fvSolution"
cases+=("frozenSimpleP1 10")
fieldList[frozenSimpleP1]="T@300 G $frozen"

newCase frozenPimple 10
pimpleCase "$WORK/frozenPimple"
cases+=("frozenPimple 10")
fieldList[frozenPimple]="T@300 $frozen"

newCase frozenPimpleE 10
c="$WORK/frozenPimpleE"
pimpleCase "$c"
fd -entry thermoType/energy -set sensibleInternalEnergy "$c/constant/thermophysicalProperties"
fd -entry 'divSchemes/div(phi,e)' -set 'Gauss linearUpwind grad(e)' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phiv,p)' -set 'Gauss linear' "$c/system/fvSchemes"
sed -i 's/"(U|h|k|epsilon)"/"(U|h|e|k|epsilon)"/' "$c/system/fvSolution"
cases+=("frozenPimpleE 10")
fieldList[frozenPimpleE]="T@300 $frozen"

newCase frozenLaminar 10
c="$WORK/frozenLaminar"
rm -f "$c/constant/turbulenceProperties"
fd -entry radiationModel -set none "$c/constant/radiationProperties"
cases+=("frozenLaminar 10")
fieldList[frozenLaminar]="T@300 U phi"

newCase frozenSource 10
c="$WORK/frozenSource"
fd -entry radiationModel -set none "$c/constant/radiationProperties"
cat > "$c/constant/fvOptions" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvOptions; }
heat
{
    type            scalarSemiImplicitSource;
    selectionMode   all;
    volumeMode      specific;
    injectionRateSuSp { h (50 -0.01); }
}
EOF
cases+=("frozenSource 10")
fieldList[frozenSource]="T@300 $frozen"

# --- run and compare ----------------------------------------------------------
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
fail=0
for entry in "${cases[@]}"; do
    read -r name t <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "${v:?}" "${v:?}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && thermoFoam > log.thermoFoam 2>&1) || { echo "$name: thermoFoam failed"; tail "$c/log.thermoFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (thermoFoam)" "$v/log.vela" || { echo "$name: vela did not run thermoFoam"; fail=1; }
    echo "== $name (thermoFoam, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 ${fieldList[$name]} || fail=1
    # Must-fail control: the heater at 600.6 K instead of 600 K; without
    # diffusion the heater has no effect, so there the h relaxation factor
    # 0.2 -> 0.2002.
    if [ "$name" = frozenLaminar ]; then
        fd -entry relaxationFactors/equations/h -set 0.2002 "${v}_control/system/fvSolution"
    else
        fd -entry boundaryField.box.value -set 'uniform 600.6' "${v}_control/0/T"
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-8 ${fieldList[$name]} > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
        cat "${v}_control/compare.txt"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done
if [ "$fail" = 0 ]; then echo "== selected cases passed"; else echo "== FAILED"; exit 1; fi

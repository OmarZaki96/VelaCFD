#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# energyJump (the energy's condition on a jump-cyclic temperature) against
# OpenFOAM v1912's rhoPimpleFoam: a 2-D channel (40 x 10 cells, air,
# laminar) periodic in x through a cyclic pair whose temperature jumps,
# with a cold top wall and an adiabatic bottom, flow decaying from 1 m/s,
# 30 steps of 1 ms:
#
#   ejEnthalpy     sensibleEnthalpy, T fixedJump 303.15
#   ejEnergy       sensibleInternalEnergy, T fixedJump 400
#   ejUniform      sensibleEnthalpy, T uniformJump (a table in time)
#   ejAMIEnthalpy  as ejEnthalpy through a cyclicAMI pair (fixedJumpAMI,
#                  energyJumpAMI)
#   ejAMIUniform   sensibleInternalEnergy, uniformJumpAMI
#
# v1912 sets the energy's jump to he(p, T jump) with the face cells'
# composition: the energy AT the jump temperature (hConst: Cp (jump -
# Tstd)), not a difference; VelaCFD follows it.
# Fields at the last time compared to 1e-8 of the reference's spread.
# Must-fail control: the temperature jump changed by 0.1 K (the table's
# values in ejUniform) in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/energy_jump_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: energy_jump_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoPimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"
echo "== OpenFOAM: $(command -v rhoPimpleFoam), work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
hdr='FoamFile { version 2.0; format ascii;'
cases=()
declare -A controlOf=()

# channel <case> <energy> <T jump condition> <control: file key value> [right patch condition]
channel() {
    local c="$WORK/$1"
    # COUPLE=cyclicAMI: the same channel periodic through a cyclicAMI pair.
    local cp=${COUPLE:-cyclic} tr=""
    [ "$cp" = cyclic ] || tr="transform translational; separationVector (0.4 0 0);"
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    cat > "$c/system/blockMeshDict" <<EOF
$hdr class dictionary; object blockMeshDict; }
vertices ( (0 0 0) (0.4 0 0) (0.4 0.1 0) (0 0.1 0) (0 0 0.01) (0.4 0 0.01) (0.4 0.1 0.01) (0 0.1 0.01) );
blocks ( hex (0 1 2 3 4 5 6 7) (40 10 1) simpleGrading (1 1 1) );
boundary
(
    left { type $cp; neighbourPatch right; $tr faces ((0 4 7 3)); }
    right { type $cp; neighbourPatch left; $tr faces ((1 2 6 5)); }
    top { type wall; faces ((3 7 6 2)); }
    bottom { type wall; faces ((0 1 5 4)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    cat > "$c/system/controlDict" <<EOF
$hdr class dictionary; object controlDict; }
application rhoPimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 0.001;
writeControl timeStep; writeInterval 30; writeFormat ascii; writePrecision 17; timeFormat general;
timePrecision 6; runTimeModifiable false;
EOF
    cat > "$c/system/fvSchemes" <<EOF
$hdr class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss upwind; div(phi,h) Gauss upwind; div(phi,e) Gauss upwind; div(phi,K) Gauss upwind;
    div(phiv,p) Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" <<EOF
$hdr class dictionary; object fvSolution; }
solvers
{
    "rho.*" { solver diagonal; }
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
    "(U|h|e).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    cat > "$c/constant/thermophysicalProperties" <<EOF
$hdr class dictionary; object thermophysicalProperties; }
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy $2;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; Hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
EOF
    cat > "$c/constant/turbulenceProperties" <<EOF
$hdr class dictionary; object turbulenceProperties; }
simulationType laminar;
EOF
    cat > "$c/0/U" <<EOF
$hdr class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    left { type $cp; }
    right { type $cp; }
    top { type noSlip; }
    bottom { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    cat > "$c/0/p" <<EOF
$hdr class volScalarField; object p; }
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 1e5;
boundaryField
{
    left { type $cp; }
    right { type $cp; }
    top { type zeroGradient; }
    bottom { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    cat > "$c/0/T" <<EOF
$hdr class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    left { $3 patchType $cp; value uniform 300; }
    right { ${5:-$3} patchType $cp; value uniform 300; }
    top { type fixedValue; value uniform 290; }
    bottom { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    cases+=("$1")
    controlOf[$1]="$4"
}
channel ejEnthalpy sensibleEnthalpy "type fixedJump; jump uniform 303.15;" "0/T boundaryField.left.jump uniform 303.25"
channel ejEnergy sensibleInternalEnergy "type fixedJump; jump uniform 400;" "0/T boundaryField.left.jump uniform 400.1"
channel ejUniform sensibleEnthalpy "type uniformJump; jumpTable table ((0 300) (0.03 306));" \
    "0/T boundaryField.left.jumpTable table ((0 300.1) (0.03 306.1))" "type uniformJump;"
COUPLE=cyclicAMI channel ejAMIEnthalpy sensibleEnthalpy "type fixedJumpAMI; jump uniform 303.15;" \
    "0/T boundaryField.left.jump uniform 303.25" "type fixedJumpAMI;"
COUPLE=cyclicAMI channel ejAMIUniform sensibleInternalEnergy "type uniformJumpAMI; jumpTable table ((0 300) (0.03 306));" \
    "0/T boundaryField.left.jumpTable table ((0 300.1) (0.03 306.1))" "type uniformJumpAMI;"

# --- run and compare ----------------------------------------------------------
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
fail=0
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "${v:?}" "${v:?}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && rhoPimpleFoam > log.rhoPimpleFoam 2>&1) || { echo "$name: rhoPimpleFoam failed"; tail "$c/log.rhoPimpleFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name (rhoPimpleFoam, t = 0.03)"
    python3 "$COMPARE" "$v/0.03" "$c/0.03" 1e-8 T U p || fail=1
    read -r file key val <<<"${controlOf[$name]}"
    fd -entry "$key" -set "$val" "${v}_control/$file"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/0.03" "$c/0.03" 1e-8 T U p > "${v}_control/compare.txt" 2>&1; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
        cat "${v}_control/compare.txt"
        fail=1
    elif grep -q FAILED "${v}_control/compare.txt"; then
        echo "  must-fail control: detected (as required)"
    else
        echo "  must-fail control: the comparison did not run"
        cat "${v}_control/compare.txt"
        fail=1
    fi
done
if [ "$fail" = 0 ]; then echo "== selected cases passed"; else echo "== FAILED"; exit 1; fi

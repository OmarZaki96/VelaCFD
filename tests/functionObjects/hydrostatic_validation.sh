#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The hydrostaticPressure function object (libinitialisationFunctionObjects)
# against OpenFOAM v1912, on buoyantPimpleFoam's hotRoom (10x5x10 cells, a
# 600 K box of air so that the density varies, the ceiling at 300 K, ph_rgh
# fixed on the ceiling, fixedFluxPressure elsewhere):
#
#   hpCompressible  perfectGas, pRef none: the compressible initialisation
#                   (5 ph_rgh solves), then 5 steps of 0.2 s
#   hpPInf          pRef pInf (pRefValue 1e5, ph_rgh 0 on the ceiling),
#                   nCorrectors 3, run to 1 s writing every 0.2 s, then
#                   both codes restart from OpenFOAM's 0.6 s (no
#                   initialisation there: the time index is not 0) to 1 s
#   hpIncompressible  incompressiblePerfectGas: p = ph_rgh + rho gh, no
#                   ph_rgh solve
#
# The fields the function object writes into 0 (p, p_rgh, rho and, when
# compressible, ph_rgh) and the fields of the last time are compared: the
# largest difference below 1e-9 times the largest deviation of the
# reference from its offset (p, p_rgh, ph_rgh: 1e5; T: 300). Must-fail
# control: nCorrectors 1 in the VelaCFD copy (hpIncompressible: ph_rgh
# 1e5 + 1 in the cells).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/functionObjects/hydrostatic_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: hydrostatic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v buoyantPimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (buoyantPimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
# OpenFOAM v1912 as packaged for Ubuntu aborts when a case has function
# objects (dictionary::digest() fails on its SHA1 stream; see
# openfoam_validation.sh): a small LD_PRELOAD library returns a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/heatTransfer/buoyantPimpleFoam/hotRoom" ]; then TUT=$d/heatTransfer; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v buoyantPimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }

# newCase name endTime writeInterval pRef nCorrectors ceilingValue
newCase() {
    local c="$WORK/$1"
    rm -rf "${c:?}"
    cp -r "$TUT/buoyantPimpleFoam/hotRoom" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    cp -r "$c/0.orig" "$c/0"
    # The ceiling's lumpedMassWallTemperature is for multi-region cases in
    # VelaCFD: a fixed 300 K instead.
    fd -entry boundaryField.ceiling -set "{ type fixedValue; value uniform 300; }" "$c/0/T"
    sed -i -E "s/hex \(([0-9 ]+)\) \([0-9 ]+\)/hex (\1) (10 5 10)/" "$c/system/blockMeshDict"
    cat > "$c/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( volScalarFieldValue T 300 );
regions
(
    boxToCell { box (3 0 2) (6 6 5); fieldValues ( volScalarFieldValue T 600 ); }
    boxToFace { box (4.5 -1000 4.5) (5.5 1e-5 5.5); fieldValues ( volScalarFieldValue T 600 ); }
);
EOF
    sed "s/object *p_rgh;/object      ph_rgh;/" "$c/0/p_rgh" > "$c/0/ph_rgh"
    fd -entry boundaryField.ceiling -set "{ type fixedValue; value uniform $6; }" "$c/0/ph_rgh"
    fd -entry internalField -set "uniform $6" "$c/0/ph_rgh"
    fd -entry deltaT -set 0.2 "$c/system/controlDict"
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry libs -set '("libinitialisationFunctionObjects.so")' "$c/system/controlDict"
    local pr="pRef none;"
    [ "$4" = none ] || pr="pRef pInf; pRefValue $4;"
    fd -entry functions -set "{ hydrostaticInit { type hydrostaticPressure; $pr nCorrectors $5; } }" \
        "$c/system/controlDict"
    for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry solvers/ph_rgh -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
        { echo "$1: mesh/setFields failed"; exit 1; }
}

cases=()
declare -A endOf=() startOf=() controlOf=() initFields=() phOf=()
cfields="T@300 U p@1e5 p_rgh@1e5"

newCase hpCompressible 1 1 none 5 1e5
cases+=(hpCompressible)
endOf[hpCompressible]=1
initFields[hpCompressible]="p@1e5 p_rgh@1e5 ph_rgh@1e5 rho"
phOf[hpCompressible]="ph_rgh@1e5"
controlOf[hpCompressible]="functions/hydrostaticInit/nCorrectors 1"

newCase hpPInf 1 0.2 1e5 3 0
cases+=(hpPInf)
endOf[hpPInf]=1
startOf[hpPInf]=0.6
initFields[hpPInf]="p@1e5 p_rgh@1e5 ph_rgh rho"
phOf[hpPInf]="ph_rgh"
controlOf[hpPInf]="functions/hydrostaticInit/nCorrectors 1"

newCase hpIncompressible 1 1 none 5 1e5
c="$WORK/hpIncompressible"
fd -entry thermoType/equationOfState -set incompressiblePerfectGas "$c/constant/thermophysicalProperties"
fd -entry mixture/equationOfState -set '{ pRef 1e5; }' "$c/constant/thermophysicalProperties"
cases+=(hpIncompressible)
endOf[hpIncompressible]=1
initFields[hpIncompressible]="p@1e5 p_rgh@1e5 rho"
controlOf[hpIncompressible]="internal"

# --- run and compare ----------------------------------------------------------
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
fail=0
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "${v:?}" "${v:?}_control" "${v:?}_restart"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && LD_PRELOAD="$PRELOAD" buoyantPimpleFoam > log.buoyantPimpleFoam 2>&1) ||
        { echo "$name: buoyantPimpleFoam failed"; tail "$c/log.buoyantPimpleFoam"; exit 1; }
    grep -q "Hydrostatic pressure variation\|hydrostatic pressure initialisation: incompressible" \
        "$c/log.buoyantPimpleFoam" || { echo "$name: OpenFOAM did not initialise"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    t=${endOf[$name]}
    echo "== $name (initial fields, t = 0)"
    python3 "$COMPARE" "$v/0" "$c/0" 1e-9 ${initFields[$name]} || fail=1
    echo "== $name (t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-9 $cfields ${phOf[$name]} || fail=1
    if [ -n "${startOf[$name]:-}" ]; then
        # Both codes restart from OpenFOAM's start time: ph_rgh is read and
        # written, nothing is initialised (the time index is that of
        # uniform/time); p takes the reference level again (pRefCell).
        s=${startOf[$name]}
        r="${v}_restart"
        ro="${c}_restart"
        rm -rf "${ro:?}"
        mkdir -p "$r" "$ro"
        cp -r "$c/constant" "$c/system" "$c/$s" "$r/"
        cp -r "$c/constant" "$c/system" "$c/$s" "$ro/"
        fd -entry startTime -set "$s" "$r/system/controlDict"
        fd -entry startTime -set "$s" "$ro/system/controlDict"
        (cd "$ro" && LD_PRELOAD="$PRELOAD" buoyantPimpleFoam > log.buoyantPimpleFoam 2>&1) ||
            { echo "$name: buoyantPimpleFoam restart failed"; tail "$ro/log.buoyantPimpleFoam"; exit 1; }
        vela "$r" "$r/log.vela" || { echo "$name: vela restart failed"; tail "$r/log.vela"; fail=1; continue; }
        for lg in "$r/log.vela" "$ro/log.buoyantPimpleFoam"; do
            if grep -q "hydrostatic pressure initialisation" "$lg"; then
                echo "$name: the restart initialised again ($lg)"
                fail=1
            fi
        done
        echo "== $name restart from $s (t = $t)"
        python3 "$COMPARE" "$r/$t" "$ro/$t" 1e-9 $cfields ${phOf[$name]} || fail=1
    fi
    # Must-fail control.
    read -r key val <<<"${controlOf[$name]}"
    if [ "$key" = internal ]; then
        fd -entry internalField -set 'uniform 100001' "${v}_control/0/ph_rgh"
    else
        fd -entry "$key" -set "$val" "${v}_control/system/controlDict"
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/0" "$c/0" 1e-9 ${initFields[$name]} > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
        cat "${v}_control/compare.txt"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done
if [ "$fail" = 0 ]; then echo "== selected cases passed"; else echo "== FAILED"; exit 1; fi

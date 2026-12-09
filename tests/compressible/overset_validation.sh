#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of overRhoPimpleDyMFoam (rhoPimpleFoam on moving overset
# meshes): VelaCFD (the `vela` command) against a real OpenFOAM installation
# on the overRhoPimpleDyMFoam/twoSimpleRotors tutorial: two rotors turning
# in a background mesh, coupled by the cellVolumeWeight stencil recomputed
# every step; laminar air (heRhoThermo, Sutherland, sensible enthalpy);
# rhoEqn, h and p solved with the overset rows; correctPhi (pcorr keeps p's
# overset patches, divrhoU interpolated twice); cellMask/faceMask flux
# masking and rhoUf blending on uncovered faces; dpdt with the mesh flux.
# Ten fixed steps of 2e-5 s (the tutorial adjusts the step; its coded
# function object is left out). Variants: ddtCorr on, and two outer
# correctors.
#
# Changed so that round-off cannot switch a discrete decision: div(phi,h)
# is linear instead of limitedLinear (h starts uniform, so the limiter
# depends on the sign of round-off-sized differences: 5e-8 apart after one
# step otherwise). Linear solvers are tightened (tolerance 1e-13/1e-14,
# relTol 0): with nCorrectors 4 and no momentum predictor, the unconverged
# early pressure solves leak into U.
#
# Must-fail control: each comparison is repeated with Cp changed by 0.1% in
# the VelaCFD copy, and must FAIL. Determinism: the base case twice with
# binary output gives identical bytes; one ULP in Cp gives different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/overset_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips determinism).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: overset_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v overRhoPimpleDyMFoam >/dev/null || { echo "OpenFOAM is not sourced (overRhoPimpleDyMFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/overRhoPimpleDyMFoam/twoSimpleRotors" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/compressible/overRhoPimpleDyMFoam/twoSimpleRotors"
echo "== OpenFOAM: $(command -v overRhoPimpleDyMFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
END=0.0002
FIELDS="U p@1e5 T@300 rho phi rhoUf dpdt cellTypes"

# --- cases -------------------------------------------------------------------
base="$WORK/twoSimpleRotors"
rm -rf "$base" && cp -r "$TUT" "$base" && chmod -R u+w "$base" && rm -rf "$base"/log.*
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 && topoSet > log.topoSet.2 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "twoSimpleRotors: mesh preparation failed"; exit 1; }
for k in libs functions DebugSwitches; do fd -entry "$k" -remove "$base/system/controlDict" 2>/dev/null || true; done
fd -entry adjustTimeStep -set no "$base/system/controlDict"
fd -entry deltaT -set 2e-05 "$base/system/controlDict"
fd -entry endTime -set "$END" "$base/system/controlDict"
fd -entry writeControl -set timeStep "$base/system/controlDict"
fd -entry writeInterval -set 10 "$base/system/controlDict"
fd -entry writeFormat -set ascii "$base/system/controlDict"
fd -entry writePrecision -set 17 "$base/system/controlDict"
fd -entry 'divSchemes/div(phi,h)' -set "Gauss linear" "$base/system/fvSchemes"
for k in $(foamDictionary -entry solvers -keywords "$base/system/fvSolution"); do
    [[ $k == cellDisplacement* ]] && continue
    fd -entry "solvers/$k/tolerance" -set 1e-13 "$base/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$base/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 2000 "$base/system/fvSolution"
done
cases=(twoSimpleRotors)
c="$WORK/twoSimpleRotorsDdtCorr"
rm -rf "$c" && cp -r "$base" "$c"
fd -entry PIMPLE/ddtCorr -set yes "$c/system/fvSolution"
cases+=(twoSimpleRotorsDdtCorr)
c="$WORK/twoSimpleRotorsOuter"
rm -rf "$c" && cp -r "$base" "$c"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
cases+=(twoSimpleRotorsOuter)

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && overRhoPimpleDyMFoam > log.of 2>&1) || { echo "$name: OpenFOAM failed"; tail "$c/log.of"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (overRhoPimpleDyMFoam)" "$v/log.vela" || { echo "$name: vela did not run overRhoPimpleDyMFoam"; fail=1; }
    echo "== $name (vela as overRhoPimpleDyMFoam, t = $END)"
    python3 "$COMPARE" "$v/$END" "$c/$END" 1e-8 $FIELDS || fail=1
    python3 "$HERE/perturb_mu.py" "${v}_control" 1.001 Cp
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$END" "$c/$END" 1e-8 $FIELDS > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -z "${VELA_CASES:-}" ]; then
    d="$WORK/determinism"
    for k in 1 2 ulp; do
        rm -rf "$d$k" && cp -r "$base" "$d$k"
        rm -rf "$d$k"/[1-9]* "$d$k"/0.0* "$d$k"/log.of
        fd -entry writeFormat -set binary "$d$k/system/controlDict"
    done
    python3 "$HERE/perturb_mu.py" "${d}ulp" ulp Cp > /dev/null
    dfail=0
    for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
    echo "== determinism (twoSimpleRotors, binary output)"
    files="U p T rho phi rhoUf"
    if [ "$dfail" -ne 0 ]; then
        fail=1
    else
        if cmp -s <(cd "${d}1/$END" && cat $files) <(cd "${d}2/$END" && cat $files); then
            echo "  repeat run: identical bytes"
        else
            echo "  repeat run: DIFFERENT bytes"; fail=1
        fi
        if cmp -s <(cd "${d}1/$END" && cat $files) <(cd "${d}ulp/$END" && cat $files); then
            echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
        else
            echo "  ULP control: different bytes (as required)"
        fi
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all overRhoPimpleDyMFoam validation gates passed"

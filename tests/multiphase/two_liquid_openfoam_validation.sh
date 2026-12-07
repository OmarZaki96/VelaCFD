#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the miscible two-liquid solver: VelaCFD (`vela`,
# twoLiquidMixingFoam cases) against a real OpenFOAM twoLiquidMixingFoam on
# the lockExchange tutorial (a heavier and a lighter liquid side by side in
# a closed tank; 2D, 8000 cells):
#   lockExchange            tutorial settings (2 alpha sub-cycles, momentum
#                           predictor, PISO 2, pRefPoint), fixed time step
#   lockExchangeAdjustable  maxCo/maxAlphaCo 0.5 to t = 10: the deltaT
#                           sequence must be identical
#   lockExchangeOuter       no sub-cycles, no momentum predictor, 2 outer
#                           correctors
#   lockExchangeViscous     a 100 times more viscous heavy liquid and
#                           Dab 1e-4
#   lockExchangeRAS         kEpsilon with wall functions; the eddy viscosity
#                           enters the fraction's diffusion (alphatab 1);
#                           k, epsilon and nut compared too
# The linear solvers are converged to 1e-13 so that the comparison checks
# the discretisation and the algorithm rather than solver iteration paths.
# Every written time must agree within 1e-8 of each field's largest
# reference value (alpha.sludge, p_rgh, p, U, phi). VelaCFD runs with
# -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with the heavy liquid's
# density raised by 0.1% in the VelaCFD copy, and that comparison must FAIL.
# A determinism gate runs lockExchange twice with binary output and requires
# identical bytes; its control changes that density by one unit in the last
# place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/two_liquid_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: two_liquid_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v twoLiquidMixingFoam >/dev/null || { echo "OpenFOAM is not sourced (twoLiquidMixingFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/twoLiquidMixingFoam/lockExchange" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v twoLiquidMixingFoam), tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream); a
# one-function shim library replaces it.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }
fd() { foamDictionary "$@" >/dev/null; }
tight='{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }'
tightPCG='{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }'

# lockCase dst endTime
lockCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/twoLiquidMixingFoam/lockExchange" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    (cd "$c" && cp -r 0.orig 0 && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry 'solvers/"alpha.sludge.*"/smoother' -set symGaussSeidel "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.sludge.*"/tolerance' -set 1e-13 "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.sludge.*"/maxIter' -add 5000 "$c/system/fvSolution"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/U -set "$tight" "$c/system/fvSolution"
    fd -entry solvers/UFinal -set "$tight" "$c/system/fvSolution"
}
tp() { echo "$1/constant/transportProperties"; }

# --- cases -------------------------------------------------------------------
cases=()
declare -A extraFields

lockCase "$WORK/lockExchange" 1
cases+=("lockExchange 1")

c="$WORK/lockExchangeAdjustable"
lockCase "$c" 10
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry writeControl -set adjustable "$c/system/controlDict"
fd -entry writeInterval -set 2 "$c/system/controlDict"
cases+=("lockExchangeAdjustable 10")

c="$WORK/lockExchangeOuter"
lockCase "$c" 1
fd -entry 'solvers/"alpha.sludge.*"/nAlphaSubCycles' -set 1 "$c/system/fvSolution"
fd -entry PIMPLE/momentumPredictor -set no "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
cases+=("lockExchangeOuter 1")

c="$WORK/lockExchangeViscous"
lockCase "$c" 1
fd -entry sludge/nu -set 1e-04 "$(tp "$c")"
fd -entry Dab -set 1e-04 "$(tp "$c")"
cases+=("lockExchangeViscous 1")

# RAS: kEpsilon with wall functions on the four walls.
c="$WORK/lockExchangeRAS"
lockCase "$c" 1
fd -entry simulationType -set RAS "$c/constant/turbulenceProperties"
fd -entry RAS -add '{ RASModel kEpsilon; turbulence on; printCoeffs on; }' "$c/constant/turbulenceProperties"
for f in k epsilon nut; do
    case $f in
        k) dims="[0 2 -2 0 0 0 0]"; v=1e-05; bc="kqRWallFunction" ;;
        epsilon) dims="[0 2 -3 0 0 0 0]"; v=1e-05; bc="epsilonWallFunction" ;;
        nut) dims="[0 2 -1 0 0 0 0]"; v=0; bc="nutkWallFunction" ;;
    esac
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class volScalarField; object '"$f"'; }' \
        "dimensions $dims;" "internalField uniform $v;" 'boundaryField' '{' \
        "    \"(left|right|bottom|top)\" { type $bc; value uniform $v; }" \
        '    frontBack { type empty; }' '}' > "$c/0/$f"
done
fd -entry 'divSchemes/div(phi,epsilon)' -add 'Gauss limitedLinear 1' "$c/system/fvSchemes"
fd -entry 'solvers/"(k|epsilon).*"' -add "$tight" "$c/system/fvSolution"
cases+=("lockExchangeRAS 1")
extraFields[lockExchangeRAS]="k epsilon nut"

# --- run and compare -----------------------------------------------------------
fields="alpha.sludge p_rgh p U phi"
sludgeUp='/^sludge/,/^}/s/^\( *rho  *\)1000;/\11001;/'
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of twoLiquidMixingFoam > log.twoLiquidMixingFoam 2>&1) ||
        { echo "$name: twoLiquidMixingFoam failed"; tail "$c/log.twoLiquidMixingFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (twoLiquidMixingFoam)" "$v/log.vela" ||
        { echo "$name: vela did not run twoLiquidMixingFoam"; fail=1; }
    echo "== $name"
    for d in "$c"/[0-9]*; do
        t=$(basename "$d")
        [[ $t =~ ^[0-9.e+-]+$ ]] || continue
        [ "$t" = 0 ] && continue
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $fields ${extraFields[$name]:-} || fail=1
        else
            python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $fields ${extraFields[$name]:-} > "$v/compare_$t.txt" ||
                { echo " t = $t"; cat "$v/compare_$t.txt"; fail=1; }
        fi
    done
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.twoLiquidMixingFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: sludge density x 1.001.
    sed -i "$sludgeUp" "$(tp "${v}_control")"
    if cmp -s "$(tp "${v}_control")" "$(tp "$c")"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" 1e-8 $fields ${extraFields[$name]:-} > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% density change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in the sludge density gives different bytes.
d="$WORK/lockExchange_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/lockExchange_vela" "$d$k"
    find "$d$k" -maxdepth 1 -regex '.*/[0-9.e+-]+' ! -name 0 -exec rm -rf {} +
    rm -rf "$d$k"/log.* "$d$k"/compare_*
    fd -entry writeControl -set runTime "$d$k/system/controlDict"
    fd -entry writeInterval -set 1 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i '/^sludge/,/^}/s/^\( *rho  *\)1000;/\11000.0000000000001;/' "$(tp "${d}ulp")"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (lockExchange, 20 steps, binary output)"
files="alpha.sludge U p_rgh p phi"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/1" && cat $files) <(cd "${d}2/1" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/1" && cat $files) <(cd "${d}ulp/1" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all twoLiquidMixingFoam validation gates passed"

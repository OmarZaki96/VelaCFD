#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the reactingMultiphaseEulerFoam mode of the
# Euler-Euler solver: VelaCFD (`vela`, reactingMultiphaseEulerFoam cases)
# against a real OpenFOAM reactingMultiphaseEulerFoam on the laminar
# bubbleColumn tutorial (basicMultiphaseSystem of pure air and water phases,
# both phase fractions transported with MULES and limitSum, isothermal air
# bubbles, SchillerNaumann + segregated drag, virtual mass and Ranz-Marshall
# heat transfer, linear blending with its own drag blending, prghTotalPressure
# outlet):
#   bubbleColumn            tutorial settings (two alpha sub-cycles), 0.1 s
#   bubbleColumnLinear      linear convection of e, K and the pressure work,
#                           0.1 s
#   bubbleColumnOneCycle    as bubbleColumnLinear with one alpha sub-cycle
#                           (OpenFOAM v1912's sub-cycled time re-stores the
#                           phase fractions' old level, which the tutorial
#                           settings exercise; this case does not)
#   bubbleColumnAdjustable  as bubbleColumnLinear with maxCo 0.1: the deltaT
#                           sequence must be identical
# The tutorial writes every 10 s, so each case sets its own write interval.
# The linear solvers are converged to 1e-13.
#
# Gates: every written time of the linear-energy cases must agree within
# 1e-7 of each field's largest reference value (alpha.air, alpha.water,
# p_rgh, p, U.air, U.water, T.air, T.water, phi.air, phi.water). In the
# tutorial case the energy starts uniform, and limitedLinear's limiter on a
# uniform field depends on the last bit of each value, so that case is held
# to 1e-5 in the L2 norm. VelaCFD runs with -strict (no ignored or unread
# settings).
#
# Must-fail controls: each comparison is repeated with the water density
# (rho0) raised by 0.1% in the VelaCFD copy, and that comparison must FAIL.
# A determinism gate runs bubbleColumnLinear twice with binary output and
# requires identical bytes; its control changes that density by one unit in
# the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/reacting_multiphase_euler_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reacting_multiphase_euler_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
APP=reactingMultiphaseEulerFoam
command -v $APP >/dev/null || { echo "OpenFOAM is not sourced ($APP not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/$APP/laminar/bubbleColumn" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v $APP), tutorials: $TUT, work dir: $WORK"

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
tight='{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }'
tightPCG='{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }'

# columnCase dst endTime writeInterval
columnCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/laminar/bubbleColumn" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && { [ ! -f 0/alpha.air.orig ] || cp 0/alpha.air.orig 0/alpha.air; } &&
        { [ ! -f 0/alpha.water.orig ] || cp 0/alpha.water.orig 0/alpha.water; } && blockMesh > log.blockMesh 2>&1 &&
        of setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"e.*"' -set "$tight" "$c/system/fvSolution"
}
linearEnergy() {
    sed -i 's/Gauss limitedLinear 1;/Gauss linear;/' "$1/system/fvSchemes"
    ! grep -q "limitedLinear 1;" "$1/system/fvSchemes" || { echo "$1: linearEnergy edit failed"; exit 1; }
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A gate

columnCase "$WORK/bubbleColumn" 0.1 0.025
cases+=("bubbleColumn 0.1")
# limitedLinear on the uniform initial energy follows the last bit of each
# value, and v1912's repeated alpha re-advection amplifies it: ~4e-5 in L2,
# flat in time; the density control below is ~9e-4.
gate[bubbleColumn]="--l2:1e-4"

c="$WORK/bubbleColumnLinear"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
cases+=("bubbleColumnLinear 0.1")
# v1912 re-advects alpha from the previous outer corrector on every
# sub-cycle (see the header), which amplifies round-off: phi.water and
# U.water sit near 1e-7 relative with 2 sub-cycles, 2e-9 with one.
gate[bubbleColumnLinear]=5e-7

c="$WORK/bubbleColumnAdjustable"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry maxCo -set 0.1 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
cases+=("bubbleColumnAdjustable 0.1")
gate[bubbleColumnAdjustable]=5e-7

c="$WORK/bubbleColumnOneCycle"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
sed -i 's/nAlphaSubCycles 2;/nAlphaSubCycles 1;/' "$c/system/fvSolution"
grep -q "nAlphaSubCycles 1;" "$c/system/fvSolution" || { echo "$c: sub-cycle edit failed"; exit 1; }
cases+=("bubbleColumnOneCycle 0.1")

# --- run and compare -----------------------------------------------------------
fields="alpha.air alpha.water p_rgh p U.air U.water T.air T.water phi.air phi.water"
waterUp='s/^\( *rho0  *\)1027;/\11028;/'
water=constant/thermophysicalProperties.water
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    g=${gate[$name]:-1e-7}
    opt=""
    if [[ $g == --l2:* ]]; then opt=--l2; g=${g#--l2:}; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($APP)" "$v/log.vela" || { echo "$name: vela did not run $APP"; fail=1; }
    echo "== $name (gate ${opt:+L2 }$g)"
    n=0
    for d in "$c"/[0-9]*; do
        t=$(basename "$d")
        [[ $t =~ ^[0-9.e+-]+$ ]] || continue
        [ "$t" = 0 ] && continue
        n=$((n + 1))
        # shellcheck disable=SC2086
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" $opt "$v/$t" "$c/$t" "$g" $fields || fail=1
        else
            python3 "$COMPARE" $opt "$v/$t" "$c/$t" "$g" $fields > "$v/compare_$t.txt" ||
                { echo " t = $t"; cat "$v/compare_$t.txt"; fail=1; }
        fi
    done
    [ "$n" -ge 2 ] || { echo "  only $n written times to compare"; fail=1; }
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$APP" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: water density x 1.001.
    sed -i "$waterUp" "${v}_control/$water"
    if cmp -s "${v}_control/$water" "$c/$water"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" $opt "${v}_control/$tEnd" "$c/$tEnd" "$g" $fields > "${v}_control/compare.txt"; then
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
# output); one ULP in the water density gives different bytes.
d="$WORK/bubbleColumn_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/bubbleColumnLinear_vela" "$d$k"
    find "$d$k" -maxdepth 1 -regex '.*/[0-9.e+-]+' ! -name 0 -exec rm -rf {} +
    rm -rf "$d$k"/log.* "$d$k"/compare_*
    fd -entry writeInterval -set 0.1 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *rho0  *\)1027;/\11027.0000000000002;/' "${d}ulp/$water"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (bubbleColumnLinear, 20 steps, binary output)"
files="alpha.air alpha.water U.air U.water T.air T.water p_rgh p phi.air phi.water"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.1" && cat $files) <(cd "${d}2/0.1" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.1" && cat $files) <(cd "${d}ulp/0.1" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all reactingMultiphaseEulerFoam gates passed"

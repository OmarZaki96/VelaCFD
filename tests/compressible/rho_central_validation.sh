#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the density-based solver: VelaCFD (the `vela` command,
# as rhoCentralFoam) against a real OpenFOAM installation, on the
# rhoCentralFoam tutorials:
#   - shockTube (Kurganov, vanLeer reconstruction, setFields initial state)
#     to its full end time;
#   - forwardStep (Mach 3 over a step: slip and symmetryPlane patches,
#     supersonic inlet, inletOutlet outlet), Kurganov and Tadmor;
#   - forwardStep with a viscosity (mu 5e-3), which adds the implicit
#     viscous and conductive corrections of U and e;
#   - obliqueShock.
# All runs use adjustTimeStep (maxCo 0.2), so the time steps are compared
# too. forwardStep is chaotic over long times (round-off differences grow
# from about t = 0.07), so it runs to t = 0.05. The viscous corrections are
# solved to 1e-12 so that the comparison checks the discretisation, not the
# smoother (VelaCFD's Gauss-Seidel is multicoloured). VelaCFD runs with
# -strict, so every setting of these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with Cp (inviscid cases)
# or mu (viscous case) changed by 0.1% in the VelaCFD copy, and that
# comparison must FAIL. A determinism gate runs forwardStep twice with
# binary output and requires identical bytes; its control changes Cp by one
# unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/rho_central_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: rho_central_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoCentralFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoCentralFoam not found)"; exit 1; }
for b in vela velaRhoCentral; do [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }; done
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoCentralFoam/forwardStep" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/compressible/rhoCentralFoam"
echo "== OpenFOAM: $(command -v rhoCentralFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/constant/polyMesh
    if [ -d "$2/0.orig" ]; then rm -rf "$2/0" && cp -r "$2/0.orig" "$2/0"; fi
    fd -entry writePrecision -set 12 "$2/system/controlDict"
    fd -entry writeFormat -set ascii "$2/system/controlDict"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A control=() tolerance=() prep=()

c="$WORK/shockTube"
newCase "$TUT/shockTube" "$c"
prep[shockTube]=setFields
cases+=("shockTube 0.007 U p T rho")
control[shockTube]="1.001 Cp"

c="$WORK/forwardStep"
newCase "$TUT/forwardStep" "$c"
fd -entry endTime -set 0.05 "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
cases+=("forwardStep 0.05 U p T rho")
control[forwardStep]="1.001 Cp"

c="$WORK/forwardStepTadmor"
newCase "$WORK/forwardStep" "$c"
fd -entry fluxScheme -set Tadmor "$c/system/fvSchemes"
cases+=("forwardStepTadmor 0.05 U p T rho")
control[forwardStepTadmor]="1.001 Cp"

# Viscous forwardStep: the U and e corrections solved tightly.
c="$WORK/forwardStepViscous"
newCase "$WORK/forwardStep" "$c"
fd -entry mixture/transport/mu -set 5e-3 "$c/constant/thermophysicalProperties"
for k in U e; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
done
cases+=("forwardStepViscous 0.05 U p T rho")
control[forwardStepViscous]="1.001 mu"

c="$WORK/obliqueShock"
newCase "$TUT/obliqueShock" "$c"
fd -entry endTime -set 0.5 "$c/system/controlDict"
fd -entry writeInterval -set 0.5 "$c/system/controlDict"
cases+=("obliqueShock 0.5 U p T rho")
control[obliqueShock]="1.001 Cp"

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    if [ -n "${prep[$name]:-}" ]; then
        (cd "$c" && ${prep[$name]} > log.prep 2>&1) || { echo "$name: ${prep[$name]} failed"; exit 1; }
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && rhoCentralFoam > log.rhoCentralFoam 2>&1) || { echo "$name: rhoCentralFoam failed"; tail "$c/log.rhoCentralFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (rhoCentralFoam)" "$v/log.vela" || { echo "$name: vela did not run rhoCentralFoam"; fail=1; }
    echo "== $name (vela as rhoCentralFoam, t = $t)"
    tol=${tolerance[$name]:-1e-6}
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" $fields || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.rhoCentralFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # shellcheck disable=SC2086
    python3 "$HERE/perturb_mu.py" "${v}_control" ${control[$name]}
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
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
# output); one ULP in Cp gives different bytes.
d="$WORK/forwardStep_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/forwardStep_vela" "$d$k"
    rm -rf "$d$k"/[1-9]* "$d$k"/0.[0-9]* "$d$k"/log.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
python3 "$HERE/perturb_mu.py" "${d}ulp" ulp Cp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (forwardStep, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.05" "${d}2/0.05" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.05" "${d}ulp/0.05" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all rhoCentralFoam validation gates passed"

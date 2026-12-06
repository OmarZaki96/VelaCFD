#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the premixed combustion solver: VelaCFD (the `vela`
# command, as XiFoam) against a real OpenFOAM installation, on the XiFoam
# tutorial moriyoshiHomogeneous (heheuPsiThermo, homogeneousMixture,
# Gulders laminar flame speed, Xi transport, LaunderSharmaKE, ignition at
# the corner of two symmetry planes, two outer iterations):
#   - moriyoshiHomogeneous: the tutorial's schemes, 50 steps;
#   - moriyoshiHomogeneousUpwind: ha and hau upwind in the multivariate
#     scheme div(phi,ft_b_ha_hau), with the tutorial's DILU solvers, to
#     1 ms (200 steps; the flame grows to a few cells);
#   - moriyoshiHomogeneousModels: that case with SuModel transport and
#     XiModel algebraic, to 0.5 ms;
#   - moriyoshiHomogeneousEquilibrium: SuModel equilibrium with a constant
#     laminar flame speed, to 0.5 ms.
# With the tutorial's limitedLinear ha and hau, the multivariate limiter is
# set where the enthalpy is uniform by differences of one unit in the last
# place between neighbouring cells, and it switches between 0 and 1 on
# them; the difference grows by about a factor 10 every 20 steps (about
# 1e-6 after 50 steps, 1e-2 after 200). That case is short and compared at
# 1e-5;
# the upwind cases agree to round-off and are compared at 1e-9. All runs
# solve to 1e-13 or tighter. VelaCFD runs with -strict, so every setting of
# these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with the reactants'
# molecular weight changed by 0.1% in the VelaCFD copy, and that comparison
# must FAIL. A determinism gate runs the upwind case twice (to 0.5 ms) with
# binary output and requires identical bytes; its control changes the
# reactants' molecular weight by one unit in the last place and requires
# different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/xi_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: xi_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v XiFoam >/dev/null || { echo "OpenFOAM is not sourced (XiFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/XiFoam/RAS/moriyoshiHomogeneous" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/XiFoam/RAS/moriyoshiHomogeneous"
echo "== OpenFOAM: $(command -v XiFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/constant/polyMesh
    fd -entry writePrecision -set 17 "$2/system/controlDict"
    fd -entry writeFormat -set ascii "$2/system/controlDict"
    fd -entry startFrom -set startTime "$2/system/controlDict"
}
endTime() {  # case time
    fd -entry endTime -set "$2" "$1/system/controlDict"
    fd -entry writeInterval -set "$2" "$1/system/controlDict"
    fd -entry writeControl -set adjustableRunTime "$1/system/controlDict"
}
solvers() {  # case preconditioner tolerance
    local k
    for k in '"(U|b|Su|Xi|ha|hau|k|epsilon)"' '"(U|b|Su|Xi|ha|hau|k|epsilon)Final"'; do
        fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner $2; tolerance $3; relTol 0; maxIter 2000; }" \
            "$1/system/fvSolution"
    done
    for k in '"(p|rho)"' '"(p|rho)Final"'; do
        fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance $3; relTol 0; maxIter 2000; }" \
            "$1/system/fvSolution"
    done
}
mvUpwind() {  # case
    fd -entry 'divSchemes/div(phi,ft_b_ha_hau)' \
        -set "Gauss multivariateSelection { fu limitedLinear01 1; ft limitedLinear01 1; b limitedLinear01 1; ha upwind; hau upwind; }" \
        "$1/system/fvSchemes"
}
# Reactants' molecular weight *= factor, or the next double above it (ulp).
perturbW() {  # case factor|ulp
    python3 - "$1/constant/thermophysicalProperties" "$2" <<'PY'
import math, re, sys
p, how = sys.argv[1], sys.argv[2]
s = open(p).read()
i = re.search(r"^reactants\s*\{", s, re.M).end()
m = re.compile(r"(molWeight\s+)([-+0-9.eE]+)").search(s, i)
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(p, "w").write(s[: m.start(2)] + repr(new) + s[m.end(2):])
print(f"  control: reactants molWeight {old!r} -> {new!r}")
PY
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A tolerance=()
FIELDS="U p T Tu b Xi Su St k epsilon nut alphat phi rho"

c="$WORK/moriyoshiHomogeneous"
newCase "$TUT" "$c"
endTime "$c" 0.00025
solvers "$c" none 1e-13
cases+=("moriyoshiHomogeneous 0.00025 $FIELDS")
tolerance[moriyoshiHomogeneous]=1e-5

c="$WORK/moriyoshiHomogeneousUpwind"
newCase "$TUT" "$c"
endTime "$c" 0.001
solvers "$c" DILU 1e-14
mvUpwind "$c"
cases+=("moriyoshiHomogeneousUpwind 0.001 $FIELDS")
tolerance[moriyoshiHomogeneousUpwind]=1e-9

c="$WORK/moriyoshiHomogeneousModels"
newCase "$WORK/moriyoshiHomogeneousUpwind" "$c"
endTime "$c" 0.0005
fd -entry SuModel -set transport "$c/constant/combustionProperties"
fd -entry XiModel -set algebraic "$c/constant/combustionProperties"
cases+=("moriyoshiHomogeneousModels 0.0005 $FIELDS")
tolerance[moriyoshiHomogeneousModels]=1e-9

c="$WORK/moriyoshiHomogeneousEquilibrium"
newCase "$WORK/moriyoshiHomogeneousUpwind" "$c"
endTime "$c" 0.0005
fd -entry SuModel -set equilibrium "$c/constant/combustionProperties"
fd -entry laminarFlameSpeedCorrelation -set constant "$c/constant/combustionProperties"
cases+=("moriyoshiHomogeneousEquilibrium 0.0005 $FIELDS")
tolerance[moriyoshiHomogeneousEquilibrium]=1e-9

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
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && XiFoam > log.XiFoam 2>&1) || { echo "$name: XiFoam failed"; tail "$c/log.XiFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (XiFoam)" "$v/log.vela" || { echo "$name: vela did not run XiFoam"; fail=1; }
    echo "== $name (t = $t)"
    tol=${tolerance[$name]:-1e-6}
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" $fields || fail=1
    perturbW "${v}_control" 1.001
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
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
# output); one ULP in the reactants' molecular weight gives different bytes.
d="$WORK/moriyoshiHomogeneousUpwind_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/moriyoshiHomogeneousUpwind_vela" "$d$k"
    rm -rf "$d$k"/[1-9]* "$d$k"/0.[0-9]* "$d$k"/log.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
    endTime "$d$k" 0.0005
done
perturbW "${d}ulp" ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (moriyoshiHomogeneousUpwind, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.0005" "${d}2/0.0005" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.0005" "${d}ulp/0.0005" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all XiFoam validation gates passed"

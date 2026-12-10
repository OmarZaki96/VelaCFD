#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for compressibleInterFoam cases with per-phase momentum
# transport (simulationType twoPhaseTransport): VelaCFD (`vela`) against a
# real OpenFOAM compressibleInterFoam on the climbingRod tutorial (rod
# climbing of a viscoelastic liquid: axisymmetric wedge mesh, rotating rod
# with rotatingWallVelocity, liquid Maxwell model with
# symmTensorPhaseLimitStabilization, air Stokes, open atmosphere):
#   climbingRod         tutorial mesh and models (80x80 wedge cells),
#                       0.05 s with adjustable time steps (maxCo 1)
#   climbingRodPimple   2 outer correctors (the Maxwell
#                       stress is solved with the sigma.liquidFinal
#                       settings on the last one)
#   climbingRodStokes   both phases Stokes (no fvOptions)
# Each case is generated from its tutorial (blockMesh + extrudeMesh +
# setFields) and the linear-solver tolerances are tightened (1e-15,
# relTol 0, diagonal preconditioning), so that the comparison checks the
# discretisation and the algorithm rather than solver iteration paths.
#
# alpha.liquid, p_rgh, p, rho and sigma.liquid must agree within 1e-8 of
# their largest reference value (they agree to about 1e-11; p and p_rgh
# relative to their deviation from 1e5). U is held to 2e-4 (it agrees to
# about 1e-4 of its largest value at 0.025 s, 1e-5 at 0.05 s): at t = 0 the flux through the atmosphere patch is
# round-off (+-1e-17) and its signs differ between the codes, so
# pressureInletOutletVelocity switches a few top faces to inflow in one
# code and not the other. That leaves a difference of about 1e-6 in the
# slow air under the atmosphere patch, which does not grow. The time-step
# sequences must be identical. VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with the liquid's
# polymer viscosity (nuM; mu for the Stokes case) changed by 0.1% in the
# VelaCFD copy, and that comparison must FAIL. A determinism gate runs
# climbingRod twice with binary output and requires identical bytes; its
# control changes nuM by one unit in the last place and requires
# different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/two_phase_transport_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: two_phase_transport_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v compressibleInterFoam >/dev/null || { echo "OpenFOAM is not sourced (compressibleInterFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/compressibleInterFoam/laminar/climbingRod" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v compressibleInterFoam), tutorials: $TUT, work dir: $WORK"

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
# tutorialCase dst endTime
tutorialCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/compressibleInterFoam/laminar/climbingRod" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    (cd "$c" && of blockMesh > log.blockMesh 2>&1 && of extrudeMesh > log.extrudeMesh 2>&1 && cp -r 0.orig 0 &&
        of setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    fd -entry startFrom -set startTime "$c/system/controlDict"
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeInterval -set 0.025 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    local tight='solver PBiCGStab; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000;'
    fd -entry 'solvers/"alpha.liquid.*"/solver' -set PBiCGStab "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.liquid.*"/preconditioner' -set diagonal "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.liquid.*"/tolerance' -set 1e-14 "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.liquid.*"/relTol' -set 0 "$c/system/fvSolution"
    fd -entry 'solvers/"pcorr.*"' -set '{ solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.liquid.*"/smoother' -remove "$c/system/fvSolution"
    for k in p_rgh p_rghFinal; do
        fd -entry "solvers/$k" -set '{ solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
    done
    fd -entry 'solvers/"U.*"' -set "{ $tight }" "$c/system/fvSolution"
    fd -entry 'solvers/"(T|k|B|nuTilda|sigma).*"' -set "{ $tight }" "$c/system/fvSolution"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A control=()
declare -A controlFile=()
nuM='s/^\( *nuM  *\)0\.01476;/\10.01477476;/'

c="$WORK/climbingRod"
tutorialCase "$c" 0.05
cases+=("climbingRod 0.05")
control[climbingRod]=$nuM
controlFile[climbingRod]=constant/turbulenceProperties.liquid

c="$WORK/climbingRodPimple"
tutorialCase "$c" 0.025
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
cases+=("climbingRodPimple 0.025")
control[climbingRodPimple]=$nuM
controlFile[climbingRodPimple]=constant/turbulenceProperties.liquid

c="$WORK/climbingRodStokes"
tutorialCase "$c" 0.05
fd -entry laminar -set '{ laminarModel Stokes; }' "$c/constant/turbulenceProperties.liquid"
rm -f "$c/constant/fvOptions" "$c/0/sigma.liquid"
cases+=("climbingRodStokes 0.05")
control[climbingRodStokes]='s/^\( *mu  *\)1\.46;/\11.46146;/'
controlFile[climbingRodStokes]=constant/thermophysicalProperties.liquid

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
compare() {  # vela-dir of-dir name
    local f="alpha.liquid p_rgh@1e5 p@1e5 rho"
    [ -f "$2/sigma.liquid" ] && f="$f sigma.liquid"
    python3 "$COMPARE" "$1" "$2" 1e-8 $f && python3 "$COMPARE" "$1" "$2" 2e-4 U
}
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of compressibleInterFoam > log.compressibleInterFoam 2>&1) ||
        { echo "$name: compressibleInterFoam failed"; tail "$c/log.compressibleInterFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (compressibleInterFoam)" "$v/log.vela" ||
        { echo "$name: vela did not run compressibleInterFoam"; fail=1; }
    echo "== $name"
    for d in "$c"/0.0*; do
        t=$(basename "$d")
        echo " t = $t"
        compare "$v/$t" "$c/$t" || fail=1
    done
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.compressibleInterFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: liquid viscosity x 1.001.
    cf="${controlFile[$name]}"
    sed -i "${control[$name]}" "${v}_control/$cf"
    if cmp -s "${v}_control/$cf" "$c/$cf"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if compare "${v}_control/$tEnd" "$c/$tEnd" > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% viscosity change"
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
# output); one ULP in nuM gives different bytes.
d="$WORK/climbingRod_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/climbingRod_vela" "$d$k"
    rm -rf "$d$k"/0.0* "$d$k"/log.*
    fd -entry endTime -set 0.01 "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.01 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *nuM  *\)0\.01476;/\10.014760000000000002;/' "${d}ulp/constant/turbulenceProperties.liquid"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (climbingRod to 0.01 s, binary output)"
files="alpha.liquid U p_rgh p sigma.liquid phi"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.01" && cat $files) <(cd "${d}2/0.01" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.01" && cat $files) <(cd "${d}ulp/0.01" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all twoPhaseTransport validation gates passed"

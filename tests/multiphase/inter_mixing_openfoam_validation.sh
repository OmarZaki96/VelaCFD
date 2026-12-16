#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for interMixingFoam: VelaCFD (`vela`) against a real
# OpenFOAM v1912 interMixingFoam on its damBreak tutorial (air, a heavy
# liquid "other" that mixes with water by diffusion, and water; blockMesh,
# the alpha.*.orig fields, setFields).
#   damBreak             the tutorial as it is, surface tension included,
#                        first time step (1e-3 s)
#   damBreakNoTension    sigma12 = sigma13 = 0, the tutorial's adjustable
#                        time step (maxCo 0.5) to 0.03 s; the time-step
#                        sequence must be identical
#   damBreakOuter        no sub-cycles, 2 alpha correctors, 2 outer
#                        correctors with the momentum predictor, 10 steps
#   damBreakDiffusion    D23 = 1e-4 (strong mixing), 3 sub-cycles, 10 steps
#   damBreakRAS          kEpsilon (k, epsilon, nut and wall functions of the
#                        interFoam RAS damBreak tutorial, upwind k/epsilon),
#                        to 0.01 s
#   damBreakRestart      damBreakNoTension restarted from OpenFOAM's own
#                        0.01 s, to 0.02 s
# Surface tension is compared over one step only: v1912 blends sigma12 and
# sigma13 as (max(alpha2,0) sigma12 + max(alpha3,0) sigma13)/(max(alpha2,0)
# + max(alpha3,0) + SMALL), so in air cells next to the interface, where
# alpha3 = 1 - alpha1 - alpha2 is a few units in the last place of 1, the
# surface tension force follows the round-off of alpha1. From the second
# step OpenFOAM itself moves by 4e-7 (restarted mid-run, one p_rgh
# tolerance change); VelaCFD agrees with it to that level. Without surface
# tension the codes agree to about 1e-11 over hundreds of steps.
# The pressure solvers use the diagonal preconditioner (VelaCFD's DIC is
# multicolour, so its round-off differs from OpenFOAM's sequential DIC), and
# all linear solvers are converged to round-off. U, p_rgh, p, phi, the three
# fractions (and k, epsilon, nut) are compared to 1e-9 of their largest
# reference values. VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with rho of "other" raised
# by 0.1% in the VelaCFD copy, and must FAIL. A determinism gate runs
# damBreakNoTension to 0.01 s twice with binary output and requires
# identical bytes; its control changes rho of water by one unit in the last
# place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/inter_mixing_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: inter_mixing_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
APP=interMixingFoam
command -v $APP >/dev/null || { echo "OpenFOAM is not sourced ($APP not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/$APP/laminar/damBreak" ]; then TUT=$d/multiphase; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
RASTUT=$TUT/interFoam/RAS/damBreak/damBreak
[ -d "$RASTUT" ] || RASTUT=$TUT/interFoam/RAS/damBreak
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

# The tutorial's start (blockMesh, alpha.*.orig, setFields), made once.
BASE="$WORK/base"
rm -rf "$BASE"
cp -r "$TUT/$APP/laminar/damBreak" "$BASE"
chmod -R u+w "$BASE"
(
    cd "$BASE" && gunzip -f -r . 2>/dev/null
    for f in 0/*.orig; do mv "$f" "${f%.orig}"; done
    fd -entry writeCompression -set off system/controlDict
    of blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1
) || { echo "case set-up failed"; tail "$BASE"/log.*; exit 1; }
rm -f "$BASE"/log.*

# makeCase dst [fixed-dt endTime nSteps]: the tutorial with the linear
# solvers converged to round-off; with arguments, fixed time steps of 1e-3 s
# to endTime, written at the end.
makeCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$BASE" "$c"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    if [ -n "${2:-}" ]; then
        fd -entry adjustTimeStep -set no "$c/system/controlDict"
        fd -entry deltaT -set 0.001 "$c/system/controlDict"
        fd -entry endTime -set "$2" "$c/system/controlDict"
        fd -entry writeControl -set timeStep "$c/system/controlDict"
        fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fi
    local pcg='solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000;'
    local smooth='solver smoothSolver; smoother symGaussSeidel; tolerance 1e-300; relTol 0; maxIter 40;'
    fd -entry solvers -set "{
        \"alpha.*\" { nAlphaCorr 1; nAlphaSubCycles 2; cAlpha 1; solver smoothSolver; smoother GaussSeidel;
                      tolerance 1e-300; relTol 0; maxIter 30; nSweeps 1; }
        \"pcorr.*\" { $pcg } \"p_rgh.*\" { $pcg } \"(U|k|epsilon).*\" { $smooth } }" "$c/system/fvSolution"
}
noTension() {
    fd -entry sigma12 -set 0 "$1/constant/transportProperties"
    fd -entry sigma13 -set 0 "$1/constant/transportProperties"
}

cases=()

c="$WORK/damBreak"
makeCase "$c" 0.001 1
cases+=("damBreak 0.001 laminar")

c="$WORK/damBreakNoTension"
makeCase "$c"
noTension "$c"
fd -entry endTime -set 0.03 "$c/system/controlDict"
fd -entry writeInterval -set 0.03 "$c/system/controlDict"
cases+=("damBreakNoTension 0.03 laminar")

c="$WORK/damBreakOuter"
makeCase "$c" 0.01 10
noTension "$c"
fd -entry 'solvers/"alpha.*"/nAlphaSubCycles' -set 1 "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/nAlphaCorr' -set 2 "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
cases+=("damBreakOuter 0.01 laminar")

c="$WORK/damBreakDiffusion"
makeCase "$c" 0.01 10
noTension "$c"
fd -entry D23 -set 1e-04 "$c/constant/transportProperties"
fd -entry 'solvers/"alpha.*"/nAlphaSubCycles' -set 3 "$c/system/fvSolution"
cases+=("damBreakDiffusion 0.01 laminar")

c="$WORK/damBreakRAS"
makeCase "$c"
noTension "$c"
for f in k epsilon nut; do
    if [ -f "$RASTUT/0/$f.gz" ]; then zcat "$RASTUT/0/$f.gz" > "$c/0/$f"; else cp "$RASTUT/0/$f" "$c/0/$f"; fi
done
if [ -f "$RASTUT/constant/turbulenceProperties.gz" ]; then
    zcat "$RASTUT/constant/turbulenceProperties.gz" > "$c/constant/turbulenceProperties"
else
    cp "$RASTUT/constant/turbulenceProperties" "$c/constant/turbulenceProperties"
fi
chmod u+w "$c"/0/* "$c/constant/turbulenceProperties"
fd -entry 'divSchemes/div(phi,k)' -set 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phi,epsilon)' -set 'Gauss upwind' "$c/system/fvSchemes"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
cases+=("damBreakRAS 0.01 RAS")

# The restart starts from OpenFOAM's own 0.01 s (alpha.*, U, p_rgh, phi).
c="$WORK/damBreakRestart"
makeCase "$c"
noTension "$c"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
(cd "$c" && of $APP > log.prep 2>&1) || { echo "restart preparation failed"; tail "$c/log.prep"; exit 1; }
rm -f "$c/log.prep"
fd -entry startFrom -set latestTime "$c/system/controlDict"
fd -entry endTime -set 0.02 "$c/system/controlDict"
cases+=("damBreakRestart 0.02 laminar")

# --- run and compare -----------------------------------------------------------
t=1e-9
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd kind <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    fields="U p_rgh p phi alpha.air alpha.other alpha.water"
    [ "$kind" = RAS ] && fields="$fields k epsilon nut"
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($APP)" "$v/log.vela" || { echo "$name: vela did not run $APP"; fail=1; }
    echo "== $name (t = $tEnd, tolerance $t)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$t" $fields || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$APP" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical ($(grep -c "^Time =" "$c/log.$APP"))"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: rho of "other" x 1.001.
    fd -entry other/rho -set 1011.01 "${v}_control/constant/transportProperties"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$t" $fields > "${v}_control/compare.txt"; then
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
# output); one ULP in rho of water gives different bytes.
d="$WORK/damBreak_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k"
    makeCase "$d$k"
    noTension "$d$k"
    fd -entry endTime -set 0.01 "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.01 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *rho *\)1000;/\11000.0000000000001;/' "${d}ulp/constant/transportProperties"
grep -q "1000.0000000000001" "${d}ulp/constant/transportProperties" || { echo "determinism: the ULP change did not apply"; exit 1; }
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (damBreakNoTension to 0.01 s, binary output)"
files="U p_rgh p phi alpha.air alpha.other alpha.water"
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
echo "== all $APP validation gates passed"

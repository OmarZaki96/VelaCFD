#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the condensation/evaporation VOF solver: VelaCFD
# (`vela`, interCondensatingEvaporatingFoam cases) against a real OpenFOAM
# v1912 interCondensatingEvaporatingFoam, on its condensatingVessel tutorial
# (FC-72 vapour at TSat = 366 K in a 2 mm x 10 mm vessel with a cold left
# wall at 360 K, open top, kOmegaSST, 60 x 50 cells):
#   vesselRAS      the tutorial with the vapour subcooled to 365.5 K, so
#                  that it condenses from the first step (at TSat the first
#                  step has no phase change and a flux of ~1e-22 whose sign
#                  decides the inletOutlet conditions on the top), fixed
#                  deltaT 1e-5, 20 steps
#   vesselLaminar  the same, laminar
#   pool           a liquid pool (bottom 15 cell rows) at 366.01 K under the
#                  vapour, the left wall at 367 K: evaporation; laminar,
#                  interface compression (cAlpha 1) with surface tension,
#                  momentum predictor, 2 outer correctors
#   poolAdjustable the pool with kOmegaSST and maxCo 0.25 time-step control:
#                  the deltaT sequence must be identical
# The linear solvers are converged to 1e-14 (T with DILU-PBiCGStab: the
# tutorial's symGaussSeidel stops at maxIter far from convergence when the
# eddy diffusivity is large), so that the comparison checks the
# discretisation and the algorithm.
#
# Every field (alpha.liquid, T, p_rgh, p, rho, U, phi, and k, omega, nut)
# must agree within 1e-7 of its largest reference value after the first
# time step and within 1e-6 later. The fields agree to ~1e-10 or better.
# VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with TSat raised by 0.01%
# in the VelaCFD copy, and that comparison must FAIL. A determinism gate
# runs vesselRAS twice with binary output and requires identical bytes; its
# control changes TSat by one unit in the last place and requires different
# bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc;
#        tests/multiphase/condensating_evaporating_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: condensating_evaporating_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
APP=interCondensatingEvaporatingFoam
command -v $APP >/dev/null || { echo "OpenFOAM is not sourced ($APP not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -f "$d/multiphase/$APP/condensatingVessel/constant/phaseChangeProperties" ]; then
        TUT=$d/multiphase/$APP/condensatingVessel
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 $APP tutorial not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v $APP), work dir: $WORK"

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

# vessel dst: the tutorial with converged solvers, fixed deltaT 1e-5 and
# 20 steps, writing every step.
vessel() {
    rm -rf "$1"
    cp -r "$TUT" "$1"
    cat > "$1/system/fvSolution" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers {
  ".*(rho|rhoFinal)" { solver diagonal; }
  "alpha.liquid.*" { cAlpha 0; nAlphaCorr 2; nAlphaSubCycles 2; MULESCorr yes; nLimiterIter 1;
    solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 5000; }
  "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 5000; }
  "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
  "T.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
  "(k|omega).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor false; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF
    local cd="$1/system/controlDict"
    fd -entry endTime -set 0.0002 "$cd"
    fd -entry deltaT -set 1e-5 "$cd"
    fd -entry adjustTimeStep -set no "$cd"
    fd -entry writeControl -set timeStep "$cd"
    fd -entry writeInterval -set 1 "$cd"
    fd -entry writePrecision -set 17 "$cd"
    fd -entry timePrecision -set 10 "$cd"
    fd -entry runTimeModifiable -set no "$cd"
    fd -entry internalField -set "uniform 365.5" "$1/0/T"
    (cd "$1" && blockMesh > log.blockMesh 2>&1)
}

# pool dst: liquid in the bottom 15 of 50 cell rows, everything at
# 366.01 K, the left wall at 367 K.
pool() {
    vessel "$1"
    fd -entry internalField -set "uniform 366.01" "$1/0/T"
    fd -entry boundaryField/left/value -set "uniform 367" "$1/0/T"
    python3 - "$1/0/alpha.liquid" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
vals = "\n".join("1" if i // 60 < 15 else "0" for i in range(3000))
s = s.replace("$internalField", "uniform 0")
s = re.sub(r"internalField\s+uniform\s+0;", "internalField nonuniform List<scalar> 3000\n(\n%s\n);" % vals, s, count=1)
open(p, "w").write(s)
PY
    fd -entry 'solvers/"alpha.liquid.*"/cAlpha' -set 1 "$1/system/fvSolution"
    fd -entry 'solvers/"alpha.liquid.*"/nAlphaSubCycles' -set 1 "$1/system/fvSolution"
    fd -entry PIMPLE/momentumPredictor -set yes "$1/system/fvSolution"
    fd -entry PIMPLE/nOuterCorrectors -set 2 "$1/system/fvSolution"
    fd -entry sigma -set 0.07 "$1/constant/transportProperties"
}

laminar() { fd -entry simulationType -set laminar "$1/constant/turbulenceProperties"; }

declare -A extraFields
cases=()

vessel "$WORK/vesselRAS"
cases+=("vesselRAS 1e-05 0.0002")
extraFields[vesselRAS]="k omega nut"

vessel "$WORK/vesselLaminar"
laminar "$WORK/vesselLaminar"
cases+=("vesselLaminar 1e-05 0.0002")

pool "$WORK/pool"
laminar "$WORK/pool"
cases+=("pool 1e-05 0.0002")

c="$WORK/poolAdjustable"
pool "$c"
fd -entry 'solvers/"alpha.liquid.*"/cAlpha' -set 0 "$c/system/fvSolution"
fd -entry PIMPLE/momentumPredictor -set no "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 1 "$c/system/fvSolution"
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry maxCo -set 0.25 "$c/system/controlDict"
fd -entry endTime -set 0.0003 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
fd -entry writeInterval -set 0.0001 "$c/system/controlDict"
cases+=("poolAdjustable - 0.0003")
extraFields[poolAdjustable]="k omega nut"

# --- run and compare -----------------------------------------------------------
baseFields="alpha.liquid T p_rgh p rho U phi"
tsatUp='s/^\(TSat *TSat *\[[^]]*\] *\)366;/\1366.0366;/'
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t1 tEnd <<<"$entry"
    fields="$baseFields ${extraFields[$name]:-}"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($APP)" "$v/log.vela" || { echo "$name: vela did not run $APP"; fail=1; }
    echo "== $name"
    if [ "$t1" != "-" ]; then
        echo " first time step (t = $t1)"
        python3 "$COMPARE" "$v/$t1" "$c/$t1" 1e-7 $fields || fail=1
    fi
    for d in "$c"/[0-9]*; do
        t=$(basename "$d")
        [ "$t" = 0 ] || [ "$t" = "$t1" ] && continue
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" "$v/$t" "$c/$t" 1e-6 $fields || fail=1
        else
            python3 "$COMPARE" "$v/$t" "$c/$t" 1e-6 $fields > "$v/compare_$t.txt" ||
                { echo " t = $t"; cat "$v/compare_$t.txt"; fail=1; }
        fi
    done
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$APP" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: TSat x 1.0001.
    sed -i "$tsatUp" "${v}_control/constant/thermophysicalProperties"
    if cmp -s "${v}_control/constant/thermophysicalProperties" "$c/constant/thermophysicalProperties"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" 1e-6 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.01% TSat change"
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
# output); one ULP in TSat gives different bytes.
d="$WORK/vessel_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/vesselRAS_vela" "$d$k"
    python3 -c "
import os, shutil, sys
for e in os.listdir(sys.argv[1]):
    try:
        if float(e) > 0: shutil.rmtree(os.path.join(sys.argv[1], e))
    except ValueError: pass
" "$d$k"
    rm -f "$d$k"/log.*
    fd -entry writeInterval -set 20 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\(TSat *TSat *\[[^]]*\] *\)366;/\1366.00000000000006;/' "${d}ulp/constant/thermophysicalProperties"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (vesselRAS, 20 steps, binary output)"
files="alpha.liquid T U p_rgh p rho phi k omega"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.0002" && cat $files) <(cd "${d}2/0.0002" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.0002" && cat $files) <(cd "${d}ulp/0.0002" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all $APP validation gates passed"

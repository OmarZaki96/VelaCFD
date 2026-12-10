#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the N-phase VOF solver: VelaCFD (`vela`,
# multiphaseInterFoam cases) against a real OpenFOAM multiphaseInterFoam on
# the damBreak4phase tutorial (water, oil, mercury and air; 2268 cells):
#   damBreak4phase           tutorial settings (4 alpha sub-cycles, PISO 2,
#                            alphaContactAngle walls), fixed time step
#   damBreak4phaseAdjustable maxCo/maxAlphaCo 0.5 to t = 0.2 (112 steps):
#                            the deltaT sequence must be identical
#   damBreak4phaseOuter      no sub-cycles, cAlpha 0.5, momentum predictor,
#                            2 outer correctors
#   damBreak4phaseSigmas     a different surface tension for each pair
#   damBreak4phaseInlet      oil flowing in through the left wall (fixedValue
#                            phase fractions)
#   damBreak4phaseContactAngle  alphaContactAngle walls on water, oil and
#                            mercury (static and dynamic angles)
#   damBreak4phaseRAS        kEpsilon with wall functions (k, epsilon and
#                            nut compared too)
#   damBreak4phaseCN         CrankNicolson 0.5
#   damBreak4phaseShaken(CN) the open tank shaken as a solid body,
#                            Euler and CrankNicolson 0.5
# The linear solvers are converged to 1e-13 (p_rgh and pcorr with
# DIC-PCG), so that the comparison checks the discretisation and the
# algorithm rather than solver iteration paths. Every written time must
# agree within 1e-8 of each field's largest reference value (alpha.*,
# alphas, p_rgh, p, U, phi); the codes agree to about 1e-11.
# VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with the mercury density
# raised by 0.1% in the VelaCFD copy, and that comparison must FAIL. A
# determinism gate runs damBreak4phase twice with binary output and
# requires identical bytes; its control changes the mercury density by one
# unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/multiphase_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: multiphase_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v multiphaseInterFoam >/dev/null || { echo "OpenFOAM is not sourced (multiphaseInterFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/multiphaseInterFoam/laminar/damBreak4phase" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v multiphaseInterFoam), tutorials: $TUT, work dir: $WORK"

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

of() { LD_PRELOAD="$PRELOAD" "$@"; }
fd() { foamDictionary "$@" >/dev/null; }
alphaKey='"alpha.*"'

# tutorialCase dst endTime
tutorialCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/multiphaseInterFoam/laminar/damBreak4phase" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    (cd "$c" && cp -r 0.orig 0 && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    for k in p_rgh p_rghFinal '"pcorr.*"'; do
        fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
    done
    for k in U UFinal; do
        fd -entry "solvers/$k" -set \
            '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
    done
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A extraFields

tutorialCase "$WORK/damBreak4phase" 0.02
cases+=("damBreak4phase 0.02")

c="$WORK/damBreak4phaseAdjustable"
tutorialCase "$c" 0.2
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry writeControl -set adjustable "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
cases+=("damBreak4phaseAdjustable 0.2")

c="$WORK/damBreak4phaseOuter"
tutorialCase "$c" 0.02
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 1 "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/cAlpha" -set 0.5 "$c/system/fvSolution"
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
cases+=("damBreak4phaseOuter 0.02")

# damBreak4phaseShaken: the open tank shaken as a solid body
# (oscillatingLinearMotion, movingWallVelocity walls; v1912's
# multiphaseInterFoam reads dynamicMeshDict); damBreak4phaseShakenCN: the
# same with CrankNicolson 0.5 (momentum,
# ddtCorr through Uf, the mesh flux and the moving walls off-centred; the
# phase fractions stay explicit).
for n in Shaken ShakenCN; do
    c="$WORK/damBreak4phase$n"
    tutorialCase "$c" 0.02
    fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 1 "$c/system/fvSolution"
    sed -i 's/type *noSlip;/type movingWallVelocity; value uniform (0 0 0);/' "$c/0/U"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }\ndynamicFvMesh dynamicMotionSolverFvMesh;\nmotionSolverLibs (fvMotionSolvers);\nmotionSolver solidBody;\nsolidBodyMotionFunction oscillatingLinearMotion;\namplitude (0.05 0.02 0);\nomega 20;\n' \
        > "$c/constant/dynamicMeshDict"
    [ "$n" = ShakenCN ] && fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$c/system/fvSchemes"
    extraFields[damBreak4phase$n]="meshPhi Uf"
    cases+=("damBreak4phase$n 0.02")
done

# damBreak4phaseCN: the tutorial with CrankNicolson 0.5 (momentum and
# ddtCorr off-centred; v1912 never reads ddt(alpha) here).
c="$WORK/damBreak4phaseCN"
tutorialCase "$c" 0.02
fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$c/system/fvSchemes"
cases+=("damBreak4phaseCN 0.02")

c="$WORK/damBreak4phaseSigmas"
tutorialCase "$c" 0.02
sed -i -e 's/(water oil) 0.07/(oil water) 0.03/' -e 's/(air mercury) 0.07/(air mercury) 0.48/' \
    -e 's/(oil mercury) 0.07/(oil mercury) 0.2/' "$c/constant/transportProperties"
cases+=("damBreak4phaseSigmas 0.02")

c="$WORK/damBreak4phaseInlet"
tutorialCase "$c" 0.05
for f in water oil mercury air; do
    v=0
    [ "$f" = oil ] && v=1
    fd -entry boundaryField/leftWall -set "{ type fixedValue; value uniform $v; }" "$c/0/alpha.$f"
done
fd -entry boundaryField/leftWall -set '{ type fixedValue; value uniform (0.2 0 0); }' "$c/0/U"
fd -entry boundaryField/leftWall -set '{ type fixedFluxPressure; value uniform 0; }' "$c/0/p_rgh"
cases+=("damBreak4phaseInlet 0.05")

# Contact angles on every phase but air (static and dynamic, both pair
# orders).
c="$WORK/damBreak4phaseContactAngle"
tutorialCase "$c" 0.05
python3 - "$c" <<'PY'
import re, sys
c = sys.argv[1]
theta = """thetaProperties
        (
            ( water air ) 60 0 0 0
            ( oil air ) 120 0.1 130 100
            ( mercury air ) 140 0 0 0
            ( water oil ) 70 0 0 0
            ( mercury water ) 45 0.05 60 30
            ( oil mercury ) 100 0 0 0
        );"""
for f in ("water", "oil", "mercury"):
    p = "%s/0/alpha.%s" % (c, f)
    s = open(p).read()
    for w in ("leftWall", "rightWall", "lowerWall"):
        s = re.sub(r"(%s\s*\{\s*)type\s+zeroGradient;" % w,
                   lambda m: m.group(1) + "type alphaContactAngle;\n        " + theta + "\n        value uniform 0;", s)
    open(p, "w").write(s)
PY
grep -q alphaContactAngle "$c/0/alpha.water" || { echo "$c: contact angles not set"; exit 1; }
cases+=("damBreak4phaseContactAngle 0.05")

# RAS: kEpsilon with wall functions on the mixture viscosity (the fields and
# settings of the interFoam RAS damBreak tutorial).
c="$WORK/damBreak4phaseRAS"
tutorialCase "$c" 0.05
RAS="$TUT/multiphase/interFoam/RAS/damBreak/damBreak"
cp "$RAS/constant/turbulenceProperties" "$c/constant/"
for f in k epsilon nut; do cp "$RAS/0/$f" "$c/0/"; done
fd -entry 'divSchemes/div(phi,k)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phi,epsilon)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'solvers/"(k|epsilon).*"' -add \
    '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
cases+=("damBreak4phaseRAS 0.05")
extraFields[damBreak4phaseRAS]="k epsilon nut"

# --- run and compare -----------------------------------------------------------
fields="alpha.water alpha.oil alpha.mercury alpha.air alphas p_rgh p U phi"
mercuryUp='/mercury/,/}/s/^\( *rho  *\)13529;/\113542.529;/'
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
    (cd "$c" && of multiphaseInterFoam > log.multiphaseInterFoam 2>&1) ||
        { echo "$name: multiphaseInterFoam failed"; tail "$c/log.multiphaseInterFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (multiphaseInterFoam)" "$v/log.vela" ||
        { echo "$name: vela did not run multiphaseInterFoam"; fail=1; }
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
    b=$(grep -E "^deltaT|^Time =" "$c/log.multiphaseInterFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: mercury density x 1.001.
    sed -i "$mercuryUp" "${v}_control/constant/transportProperties"
    if cmp -s "${v}_control/constant/transportProperties" "$c/constant/transportProperties"; then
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
# output); one ULP in the mercury density gives different bytes.
d="$WORK/damBreak4phase_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/damBreak4phase_vela" "$d$k"
    rm -rf "$d$k"/0.0* "$d$k"/log.*
    fd -entry writeControl -set runTime "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.02 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i '/mercury/,/}/s/^\( *rho  *\)13529;/\113529.000000000002;/' "${d}ulp/constant/transportProperties"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (damBreak4phase, 20 steps, binary output)"
files="alpha.water alpha.oil alpha.mercury alpha.air U p_rgh p phi"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.02" && cat $files) <(cd "${d}2/0.02" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.02" && cat $files) <(cd "${d}ulp/0.02" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all multiphaseInterFoam validation gates passed"

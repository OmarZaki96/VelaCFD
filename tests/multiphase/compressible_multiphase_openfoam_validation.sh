#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the N-phase compressible VOF solver: VelaCFD (`vela`,
# compressibleMultiphaseInterFoam cases) against a real OpenFOAM
# compressibleMultiphaseInterFoam on the damBreak4phase tutorial (water, oil,
# mercury and air with their own heRhoThermo; 2268 cells):
#   damBreak4phase             tutorial settings (4 alpha sub-cycles, PISO 2,
#                              maxCo/maxAlphaCo 0.5) to t = 0.1: the deltaT
#                              sequence must be identical
#   damBreak4phaseOuter        no sub-cycles, 2 outer correctors, fixed
#                              deltaT 1e-3 to t = 0.01
#   damBreak4phaseHotWall      the lower wall at 350 K, so that the energy
#                              equation moves T by tens of kelvin
#   damBreak4phaseContactAngle alphaContactAngle walls on water, oil and
#                              mercury (static and dynamic angles)
#   damBreak4phaseRAS          kEpsilon with wall functions (k, epsilon, nut
#                              and alphat compared too)
#   damBreak4phaseRestart      both codes restart from OpenFOAM's t = 0.05
#                              (dgdt.<phase> read back) to t = 0.1
# The linear solvers are converged to round-off (p_rgh with DIC-PCG; U with
# symmetric Gauss-Seidel; T with a fixed 100 sweeps, because its residual
# normalisation is meaningless on a nearly uniform temperature). Every
# written time must agree within 1e-7 of each field's largest reference value
# (alpha.*, alphas, p_rgh, p, U, T, T.<phase>, phi); the codes agree to
# 1e-12..1e-9, and OpenFOAM against itself with T changed by one unit in
# the last place differs by as much. dgdt.<phase> is not compared: pos0 of a
# phase fraction of +-1e-80 decides it in empty cells.
# VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with the mercury rho0
# raised by 0.1% in the VelaCFD copy, and that comparison must FAIL. A
# determinism gate runs damBreak4phase twice with binary output and requires
# identical bytes; its control changes the mercury rho0 by one unit in the
# last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/compressible_multiphase_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: compressible_multiphase_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
APP=compressibleMultiphaseInterFoam
command -v $APP >/dev/null || { echo "OpenFOAM is not sourced ($APP not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/$APP/laminar/damBreak4phase" ]; then TUT=$d; break; fi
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
alphaKey='"alpha.*"'

# tutorialCase dst endTime writeInterval
tutorialCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/laminar/damBreak4phase" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    (cd "$c" && cp -r 0.orig 0 && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    for k in p_rgh p_rghFinal; do
        fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
    done
    fd -entry 'solvers/"(U|T|k|B|nuTilda)"' -remove "$c/system/fvSolution"
    fd -entry 'solvers/"(U|T|k|B|nuTilda)Final"' -remove "$c/system/fvSolution"
    fd -entry 'solvers/"pcorr.*"' -remove "$c/system/fvSolution"
    fd -entry 'solvers/"(U|k|epsilon)"' -set \
        '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
    fd -entry 'solvers/"(U|k|epsilon)Final"' -set \
        '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
    fd -entry 'solvers/"T.*"' -set \
        '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-30; relTol 0; maxIter 100; }' \
        "$c/system/fvSolution"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A extraFields

tutorialCase "$WORK/damBreak4phase" 0.1 0.05
cases+=("damBreak4phase 0.1")

# The same tank cut by a conformal cyclicAMI pair at x = 0.2793 (the
# vertical plane of faces through the middle of the tank), with the water
# column crossing it. The mixture rho keeps its ghost slots.
c="$WORK/damBreak4phaseAMI"
tutorialCase "$c" 0.05 0.05
bash "$HERE/ami_cut.sh" "$c" 0.2793 0.0032 || exit 1
cases+=("damBreak4phaseAMI 0.05")

c="$WORK/damBreak4phaseOuter"
tutorialCase "$c" 0.01 0.005
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 1 "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
cases+=("damBreak4phaseOuter 0.01")

c="$WORK/damBreak4phaseHotWall"
tutorialCase "$c" 0.05 0.05
fd -entry boundaryField/lowerWall/value -set 'uniform 350' "$c/0/T"
cases+=("damBreak4phaseHotWall 0.05")

# Contact angles on every phase but air (static and dynamic, both pair
# orders).
c="$WORK/damBreak4phaseContactAngle"
tutorialCase "$c" 0.05 0.05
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

# RAS: kEpsilon with wall functions; EddyDiffusivity reads alphat, although
# the temperature equation takes mut.
c="$WORK/damBreak4phaseRAS"
tutorialCase "$c" 0.02 0.02
python3 - "$c" <<'PY'
import sys
c = sys.argv[1]
dims = {"k": "[0 2 -2 0 0 0 0]", "epsilon": "[0 2 -3 0 0 0 0]", "nut": "[0 2 -1 0 0 0 0]",
        "alphat": "[1 -1 -1 0 0 0 0]"}
def field(name, value, wall, atmosphere):
    return """FoamFile { version 2.0; format ascii; class volScalarField; object %s; }
dimensions %s;
internalField uniform %s;
boundaryField
{
    "(leftWall|rightWall|lowerWall)" { %s value uniform %s; }
    atmosphere { %s value uniform %s; }
    defaultFaces { type empty; }
}
""" % (name, dims[name], value, wall, value, atmosphere, value)
open(c + "/0/k", "w").write(field("k", "1e-4", "type kqRWallFunction;", "type inletOutlet; inletValue uniform 1e-4;"))
open(c + "/0/epsilon", "w").write(
    field("epsilon", "1e-5", "type epsilonWallFunction;", "type inletOutlet; inletValue uniform 1e-5;"))
open(c + "/0/nut", "w").write(field("nut", "0", "type nutkWallFunction;", "type calculated;"))
open(c + "/0/alphat", "w").write(
    field("alphat", "0", "type compressible::alphatWallFunction; Prt 0.85;", "type calculated;"))
open(c + "/constant/turbulenceProperties", "w").write(
    "FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\n"
    "simulationType RAS;\nRAS { RASModel kEpsilon; turbulence on; printCoeffs on; }\n")
PY
fd -entry 'divSchemes/div(rhoPhi,k)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(rhoPhi,epsilon)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'wallDist' -add '{ method meshWave; }' "$c/system/fvSchemes"
cases+=("damBreak4phaseRAS 0.02")
extraFields[damBreak4phaseRAS]="k epsilon nut alphat"

# Restart: OpenFOAM runs to 0.05 first; both codes continue from there.
c="$WORK/damBreak4phaseRestart"
tutorialCase "$c" 0.05 0.05
(cd "$c" && of $APP > log.prep 2>&1) || { echo "$c: OpenFOAM preparation run failed"; exit 1; }
rm -rf "$c/0.05/uniform/functionObjects"
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry startFrom -set latestTime "$c/system/controlDict"
cases+=("damBreak4phaseRestart 0.1")

# --- run and compare -----------------------------------------------------------
fields="alpha.water alpha.oil alpha.mercury alpha.air alphas p_rgh p U T T.water T.oil T.mercury T.air phi"
mercuryUp='s/^\( *rho0  *\)13529;/\113542.529;/'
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
    (cd "$c" && of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($APP)" "$v/log.vela" || { echo "$name: vela did not run $APP"; fail=1; }
    echo "== $name"
    for d in "$c"/[0-9]*; do
        t=$(basename "$d")
        [[ $t =~ ^[0-9.e+-]+$ ]] || continue
        [ "$t" = 0 ] && continue
        [ "$name" = damBreak4phaseRestart ] && [ "$t" = 0.05 ] && continue
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" "$v/$t" "$c/$t" 1e-7 $fields ${extraFields[$name]:-} || fail=1
        else
            python3 "$COMPARE" "$v/$t" "$c/$t" 1e-7 $fields ${extraFields[$name]:-} > "$v/compare_$t.txt" ||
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
    # Must-fail control: mercury rho0 x 1.001.
    sed -i "$mercuryUp" "${v}_control/constant/thermophysicalProperties.mercury"
    if cmp -s "${v}_control/constant/thermophysicalProperties.mercury" "$c/constant/thermophysicalProperties.mercury"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" 1e-7 $fields ${extraFields[$name]:-} > "${v}_control/compare.txt"; then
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
# output); one ULP in the mercury rho0 gives different bytes.
d="$WORK/damBreak4phase_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/damBreak4phase_vela" "$d$k"
    rm -rf "$d$k"/0.[0-9]* "$d$k"/log.*
    fd -entry endTime -set 0.02 "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.02 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *rho0  *\)13529;/\113529.000000000002;/' "${d}ulp/constant/thermophysicalProperties.mercury"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (damBreak4phase to t = 0.02, binary output)"
files="alpha.water alpha.oil alpha.mercury alpha.air U p_rgh p T phi"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    t1=$(ls "${d}1" | grep -E '^[0-9.e+-]+$' | sort -g | tail -1)
    tu=$(ls "${d}ulp" | grep -E '^[0-9.e+-]+$' | sort -g | tail -1)
    if [ "$t1" = 0 ]; then
        echo "  no time was written"; fail=1
    elif cmp -s <(cd "${d}1/$t1" && cat $files) <(cd "${d}2/$t1" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if [ "$tu" = "$t1" ] && cmp -s <(cd "${d}1/$t1" && cat $files) <(cd "${d}ulp/$tu" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all $APP validation gates passed"

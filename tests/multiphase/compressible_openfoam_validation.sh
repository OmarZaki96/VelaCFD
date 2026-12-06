#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the compressible two-phase VOF solver: VelaCFD
# (`vela`, compressibleInterFoam cases) against a real OpenFOAM
# compressibleInterFoam on the laminar depthCharge tutorials, on coarse
# meshes:
#   depthCharge2D          tutorial settings (explicit MULES with 2 alpha
#                          sub-cycles, PISO with 2 correctors; water
#                          perfectFluid, air perfectGas), 20x40 cells,
#                          fixed time step
#   depthCharge2DMULESCorr semi-implicit MULES, 2 alpha correctors, no
#                          sub-cycles
#   depthCharge2DPimple    momentum predictor, 2 outer correctors
#   depthCharge2DAdjustable maxCo/maxAlphaCo time-step control: the deltaT
#                          sequence must be identical
#   depthCharge2DOpen      open top: fixedValue p_rgh, inletOutlet alpha and
#                          T, pressureInletOutletVelocity
#   depthCharge3D          tutorial settings (water rPolynomial), 12x24x12
#   depthCharge2DRAS       kEpsilon on the mixture with wall functions
#                          (k, epsilon, nut and alphat compared too)
# Each case is generated from its tutorial (blockMesh + setFields) and the
# linear-solver tolerances are tightened (1e-13, relTol 0; p_rgh with
# DIC-PCG), so that the comparison checks the discretisation and the
# algorithm rather than solver iteration paths.
#
# Two tolerances. After the first time step every field (alpha.water,
# p_rgh, p, T, U, phi, rho) must agree within 1e-8 of its largest
# reference value (the codes agree to about 3e-10). Later steps are held
# to 2e-5 (they agree to about 3e-6 or better): OpenFOAM switches each
# phase's compressibility term on with pos(alpha), and alpha values of
# order +-1e-20 left by MULES round-off take opposite signs in a few cells
# of the two codes, which perturbs the pressure locally. The difference
# stays at that level rather than growing.
# VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with the water
# compressibility changed by 0.1% in the VelaCFD copy (perfectFluid R or
# rPolynomial C3), and that comparison must FAIL (it differs by about
# 3e-4). A determinism gate runs depthCharge2D twice with binary output and
# requires identical bytes; its control changes the water R by one unit in
# the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/compressible_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: compressible_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v compressibleInterFoam >/dev/null || { echo "OpenFOAM is not sourced (compressibleInterFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/compressibleInterFoam/laminar/depthCharge2D" ]; then TUT=$d; break; fi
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
alphaKey='"alpha.water.*"'
# tutorialCase tutorial dst "nx ny nz" endTime
tutorialCase() {
    local c=$2
    rm -rf "$c"
    cp -r "$TUT/multiphase/compressibleInterFoam/laminar/$1" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    sed -i "s/hex (0 1 2 3 4 5 6 7) ([0-9 ]*)/hex (0 1 2 3 4 5 6 7) ($3)/" "$c/system/blockMeshDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set "$4" "$c/system/controlDict"
    fd -entry deltaT -set 1e-4 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    for k in "$alphaKey" '"(T|k|B|nuTilda).*"' U; do
        foamDictionary -entry solvers -keywords "$c/system/fvSolution" 2> /dev/null | grep -qxF -- "$k" || continue
        fd -entry "solvers/$k/tolerance" -set 1e-13 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    for k in p_rgh p_rghFinal; do
        fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
    done
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A control=()
declare -A extraFields=()
waterR='s/^\( *R  *\)3000;/\13003;/'
waterC3='s/4\.3772e-13/4.381577e-13/'

c="$WORK/depthCharge2D"
tutorialCase depthCharge2D "$c" "20 40 1" 0.002
cases+=("depthCharge2D 0.0001 0.002")
control[depthCharge2D]=$waterR

c="$WORK/depthCharge2DMULESCorr"
tutorialCase depthCharge2D "$c" "20 40 1" 0.001
fd -entry "solvers/$alphaKey/MULESCorr" -set yes "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 1 "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/nAlphaCorr" -set 2 "$c/system/fvSolution"
cases+=("depthCharge2DMULESCorr 0.0001 0.001")
control[depthCharge2DMULESCorr]=$waterR

c="$WORK/depthCharge2DPimple"
tutorialCase depthCharge2D "$c" "20 40 1" 0.001
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry solvers/UFinal -add '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
cases+=("depthCharge2DPimple 0.0001 0.001")
control[depthCharge2DPimple]=$waterR

c="$WORK/depthCharge2DAdjustable"
tutorialCase depthCharge2D "$c" "20 40 1" 0.002
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry writeControl -set adjustable "$c/system/controlDict"
fd -entry writeInterval -set 0.001 "$c/system/controlDict"
fd -entry maxCo -set 0.25 "$c/system/controlDict"
fd -entry maxAlphaCo -set 0.25 "$c/system/controlDict"
cases+=("depthCharge2DAdjustable - 0.002")
control[depthCharge2DAdjustable]=$waterR

# Open top: the upper wall becomes an atmosphere patch with a fixed p_rgh
# (which p_rgh = p - rho gh must leave alone) and inflow/outflow
# conditions for U, alpha and T.
c="$WORK/depthCharge2DOpen"
tutorialCase depthCharge2D "$c" "20 40 1" 0.001
python3 - "$c/system/blockMeshDict" <<'PY'
import re, sys
f = sys.argv[1]
b = open(f).read()
b = b.replace("        (3 7 6 2)\n", "", 1)
b = re.sub(r"(\n\s*empty frontAndBack)", "\n    patch atmosphere\n    (\n        (3 7 6 2)\n    )\\1", b, 1)
open(f, "w").write(b)
PY
rm -rf "$c/0"
cp -r "$c/0.orig" "$c/0"
fd -entry boundaryField/atmosphere -add '{ type fixedValue; value uniform 1e5; }' "$c/0/p_rgh"
fd -entry boundaryField/atmosphere -add '{ type calculated; value uniform 1e5; }' "$c/0/p"
fd -entry boundaryField/atmosphere -add '{ type pressureInletOutletVelocity; value uniform (0 0 0); }' "$c/0/U"
fd -entry boundaryField/atmosphere -add '{ type inletOutlet; inletValue uniform 0; value uniform 0; }' \
    "$c/0/alpha.water"
fd -entry boundaryField/atmosphere -add '{ type inletOutlet; inletValue uniform 300; value uniform 300; }' "$c/0/T"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
    { echo "$c: case generation failed"; exit 1; }
cases+=("depthCharge2DOpen 0.0001 0.001")
control[depthCharge2DOpen]=$waterR

c="$WORK/depthCharge3D"
tutorialCase depthCharge3D "$c" "12 24 12" 0.0005
cases+=("depthCharge3D 0.0001 0.0005")
control[depthCharge3D]=$waterC3

# kEpsilon on the mixture (compressibleInterPhaseTransportModel): wall
# functions for k, epsilon, nut and alphat; alphat enters the temperature
# equation.
c="$WORK/depthCharge2DRAS"
tutorialCase depthCharge2D "$c" "20 40 1" 0.001
fd -entry simulationType -set RAS "$c/constant/turbulenceProperties"
fd -entry RAS -add '{ RASModel kEpsilon; turbulence on; printCoeffs on; }' "$c/constant/turbulenceProperties"
turbField() {  # name class dimensions internal wall-patch-entry
    cat > "$c/0/$1" <<FIELD
FoamFile { version 2.0; format ascii; class volScalarField; object $1; }
dimensions $2;
internalField uniform $3;
boundaryField
{
    walls { $4 }
    defaultFaces { type empty; }
}
FIELD
}
turbField k "[0 2 -2 0 0 0 0]" 0.01 "type kqRWallFunction; value uniform 0.01;"
turbField epsilon "[0 2 -3 0 0 0 0]" 0.1 "type epsilonWallFunction; value uniform 0.1;"
turbField nut "[0 2 -1 0 0 0 0]" 0 "type nutkWallFunction; value uniform 0;"
turbField alphat "[1 -1 -1 0 0 0 0]" 0 "type compressible::alphatWallFunction; Prt 0.85; value uniform 0;"
fd -entry 'divSchemes/div(rhoPhi,k)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(rhoPhi,epsilon)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'solvers/"epsilon.*"' -add \
    '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
cases+=("depthCharge2DRAS 0.0001 0.001")
control[depthCharge2DRAS]=$waterR
extraFields[depthCharge2DRAS]="k epsilon nut alphat"

# --- run and compare -----------------------------------------------------------
fields="alpha.water p_rgh p T U phi rho"
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t1 tEnd <<<"$entry"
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
    if [ "$t1" != "-" ]; then
        echo " first time step (t = $t1)"
        python3 "$COMPARE" "$v/$t1" "$c/$t1" 1e-8 $fields ${extraFields[$name]:-} || fail=1
    fi
    for d in "$c"/0.0*; do
        t=$(basename "$d")
        [ "$t" = "$t1" ] && continue
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" "$v/$t" "$c/$t" 2e-5 $fields ${extraFields[$name]:-} || fail=1
        else
            python3 "$COMPARE" "$v/$t" "$c/$t" 2e-5 $fields ${extraFields[$name]:-} > "$v/compare_$t.txt" ||
                { echo " t = $t"; cat "$v/compare_$t.txt"; fail=1; }
        fi
    done
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.compressibleInterFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: water compressibility x 1.001.
    sed -i "${control[$name]}" "${v}_control/constant/thermophysicalProperties.water"
    if cmp -s "${v}_control/constant/thermophysicalProperties.water" "$c/constant/thermophysicalProperties.water"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" 2e-5 $fields ${extraFields[$name]:-} > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% water compressibility change"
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
# output); one ULP in the water R gives different bytes.
d="$WORK/depthCharge2D_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/depthCharge2D_vela" "$d$k"
    rm -rf "$d$k"/0.0* "$d$k"/log.*
    fd -entry writeControl -set runTime "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.002 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *R  *\)3000;/\13000.0000000000005;/' "${d}ulp/constant/thermophysicalProperties.water"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (depthCharge2D, 20 steps, binary output)"
files="alpha.water U p_rgh p T phi"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.002" && cat $files) <(cd "${d}2/0.002" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.002" && cat $files) <(cd "${d}ulp/0.002" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all compressibleInterFoam validation gates passed"

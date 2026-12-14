#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for compressibleInterDyMFoam (compressibleInterFoam on a
# moving mesh): VelaCFD (`vela`) against a real OpenFOAM v1912 on the
# compressibleInterDyMFoam/laminar/sloshingTank2D tutorial (solidBody SDA
# roll, heave and sway; water perfectFluid, air perfectGas; 3 alpha
# sub-cycles), with a block of moving water set in 0/U so that the first
# step has a non-trivial flux:
#   sloshingTank2D            the tutorial's correctPhi no
#   sloshingTank2DCorrectPhi  correctPhi yes: CorrectPhi of the mapped Uf
#                             with the start-of-step divergence divU
#   sloshingTank2DTen         10 steps, a loose bound (see below)
# Linear solvers are tight (PCG/smoothSolver to 1e-15, relTol 0), and
# p_rgh, p, T, U, phi, alpha.water and Uf are compared to `tolerance` of
# their largest reference values. VelaCFD runs with -strict.
#
# Why one step: compressibleInterDyMFoam's dilatation is dgdt =
# pos(alpha2) (comp2 & p_rgh)/rho2 - pos(alpha1) (comp1 & p_rgh)/rho1, and
# its alpha sources switch on alpha1 > 0 and alpha1 < 1. In full cells
# alpha1 is 1 give or take a few ULP of mesh-motion round-off (cell and
# swept volumes), so pos(1 - alpha1) flips between the codes, and with it
# the air term of dgdt (~1e4 1/s). From the second step on the codes then
# differ by ~1e-4, as much as a 0.1% change of the water's equation of
# state. With the switches moved off the round-off (alpha > 1e-10, in
# VelaCFD and in a rebuilt OpenFOAM), both cases agree to ~1e-9 over 10
# steps. The first step's dgdt is the start value alpha1 div(phi), without
# switches, so one step is compared tightly; sloshingTank2DTen only bounds
# 10 steps at 2e-3 (no control: the flips are as large as one).
#
# The mesh rolls, so the cells are not axis-aligned, which hits the Debian
# v1912 tmp<tensorField> & tmp<vectorField> aliasing in fvc::reconstruct
# (see openfoam_validation.sh): VelaCFD runs with
# VELA_EMULATE_V1912_ALIASING=even, the cells it hits here.
#
# Must-fail controls: the one-step comparisons are repeated with the
# water's perfectFluid R raised by 0.1% in the VelaCFD copy, and must FAIL.
# A determinism gate runs sloshingTank2D twice with binary output and
# requires identical bytes; its control changes the initial water velocity
# by one unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/compressible_dym_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: compressible_dym_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v compressibleInterDyMFoam >/dev/null || {
    echo "OpenFOAM is not sourced (compressibleInterDyMFoam not found)"
    exit 1
}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/compressibleInterDyMFoam/laminar/sloshingTank2D" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v compressibleInterDyMFoam), tutorials: $TUT, work dir: $WORK"

mkdir -p "$WORK/shim"
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }
fd() { foamDictionary "$@" >/dev/null; }

# The tutorial with fixed 1 ms steps to endTime, tight solvers, the moving
# water block, and correctPhi as given.
makeCase() {  # dir endTime correctPhi
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/compressibleInterDyMFoam/laminar/sloshingTank2D" "$c"
    chmod -R u+w "$c"
    m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"
    cp "$c/0/alpha.water.orig" "$c/0/alpha.water"
    python3 - "$c/system/setFieldsDict" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
s = s.replace("volScalarFieldValue alpha.water 0\n);",
              "volScalarFieldValue alpha.water 0\n    volVectorFieldValue U (0 0 0)\n);", 1)
s = s.replace("\n);\n\n\n//", """
    boxToCell
    {
        box (-100 -12 -6) (100 3 4);
        fieldValues
        (
            volVectorFieldValue U (0 1.5 -0.7)
        );
    }
);


//""", 1)
open(p, "w").write(s)
PY
    sed -i '/^functions/,$d' "$c/system/controlDict"
    for kv in "endTime $2" "deltaT 0.001" "adjustTimeStep no" "writeControl timeStep" "writeInterval 1" \
        "writeCompression off" "writePrecision 17" "timePrecision 10"; do
        # shellcheck disable=SC2086
        fd -entry ${kv% *} -set "${kv#* }" "$c/system/controlDict"
    done
    (cd "$c" && of blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    grep -q "1.5 -0.69999" "$c/0/U" || { echo "$c: setFields did not set the water block"; exit 1; }
    for k in p_rgh p_rghFinal '"pcorr.*"'; do
        fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
    done
    fd -entry solvers/U -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
    fd -entry 'solvers/"(T|k|B|nuTilda).*"' \
        -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
    fd -entry PIMPLE/correctPhi -set "$3" "$c/system/fvSolution"
}

perturbR() {  # case-dir: the water's perfectFluid R x 1.001
    sed -i 's/^\(\s*R\s\+\)3000;/\13003;/' "$1/constant/thermophysicalProperties.water"
    grep -q "3003;" "$1/constant/thermophysicalProperties.water" || { echo "$1: no R to perturb"; exit 1; }
}

cases=()
declare -A tol=() tEnd=() control=()
makeCase "$WORK/sloshingTank2D" 0.001 no
cases+=(sloshingTank2D); tEnd[sloshingTank2D]=0.001; tol[sloshingTank2D]=1e-9; control[sloshingTank2D]=yes
makeCase "$WORK/sloshingTank2DCorrectPhi" 0.001 yes
cases+=(sloshingTank2DCorrectPhi); tEnd[sloshingTank2DCorrectPhi]=0.001; tol[sloshingTank2DCorrectPhi]=1e-9
control[sloshingTank2DCorrectPhi]=yes
makeCase "$WORK/sloshingTank2DTen" 0.01 no
cases+=(sloshingTank2DTen); tEnd[sloshingTank2DTen]=0.01; tol[sloshingTank2DTen]=2e-3; control[sloshingTank2DTen]=no

FIELDS="p_rgh p T U phi alpha.water Uf"
fail=0
vela() {  # case-dir log-file
    VELA_EMULATE_V1912_ALIASING=even "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    t=${tol[$name]}
    te=${tEnd[$name]}
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    (cd "$c" && of compressibleInterDyMFoam > log.compressibleInterDyMFoam 2>&1) ||
        { echo "$name: compressibleInterDyMFoam failed"; tail "$c/log.compressibleInterDyMFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (compressibleInterDyMFoam)" "$v/log.vela" ||
        { echo "$name: vela did not run compressibleInterDyMFoam"; fail=1; }
    echo "== $name (t = $te, tolerance $t)"
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$v/$te" "$c/$te" "$t" $FIELDS || fail=1
    [ "${control[$name]}" = yes ] || continue
    cp -r "$c" "${v}_control"
    rm -rf "${v}_control"/0.0* "${v}_control"/log.compressibleInterDyMFoam
    perturbR "${v}_control"
    vela "${v}_control" "${v}_control/log.vela" ||
        { echo "$name: control run failed"; tail -3 "${v}_control/log.vela"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" "${v}_control/$te" "$c/$te" "$t" $FIELDS > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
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
# output); one ULP in the water block's velocity gives different bytes.
d="$WORK/sloshingTank2D_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/sloshingTank2D" "$d$k"
    rm -rf "$d$k"/0.0* "$d$k"/log.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i '0,/(0 1.5 -0.69999999999999996)/s//(0 1.5000000000000002 -0.69999999999999996)/' "${d}ulp/0/U"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (sloshingTank2D, 1 step, binary output)"
files="U p_rgh p T alpha.water phi"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.001" && cat $files) <(cd "${d}2/0.001" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.001" && cat $files) <(cd "${d}ulp/0.001" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all compressibleInterDyMFoam validation gates passed"

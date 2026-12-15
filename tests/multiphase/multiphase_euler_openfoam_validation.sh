#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the N-phase Euler-Euler solver: VelaCFD (`vela`,
# multiphaseEulerFoam cases) against a real OpenFOAM v1912
# multiphaseEulerFoam (the incompressible, isothermal solver configured in
# constant/transportProperties) on its tutorials:
#   bubbleColumn        air injected into a water column (2D, 1875 cells;
#                       blended SchillerNaumann drag, virtual mass,
#                       isothermal air bubbles), tutorial settings, 0.25 s
#   bubbleColumnLinear  as bubbleColumn with linear momentum convection
#   bubbleColumnCN      as bubbleColumnLinear with CrankNicolson 0.9 (the
#                       off-centred ddt terms of both momentum terms, DDtU
#                       and the flux correction; the alpha sub-cycle's
#                       old-old levels)
#   bubbleColumnOuter   as bubbleColumnLinear with 3 outer correctors, 0.05 s
#   bubbleColumnRelax   as bubbleColumnOuter with p_rgh relaxation 0.9
#   bubbleColumnCyclic  as bubbleColumnLinear with cyclic side walls, 0.1 s
#   bubbleColumnSymmetry  the same with the left side wall a symmetryPlane
#   bubbleColumnMRF     as bubbleColumnLinear with a rotating frame (MRF
#                       zone, omega 2 rad/s) on a box in the column's middle
#   damBreak4phase      water, oil, mercury and air (2D, 9600 cells; the
#                       interface drag and blended drag models, surface
#                       tension with interface compression, contact angles,
#                       adjustable time step, totalPressure and
#                       fluxCorrectedVelocity outlets), 0.05 s
#   damBreak4phaseCN    damBreak4phase with CrankNicolson 0.9 (three alpha
#                       sub-cycles, changing time steps), 0.02 s
#   mixerVessel2D       four phases mixed by a rotor in an MRF zone (3072
#                       cells, rotating blade walls), two time steps: the
#                       tutorial diverges in OpenFOAM v1912 from the second
#                       step on (see below)
# p_rgh, p_rghFinal and pcorr are converged to 1e-17 (PCG, DIC) so that
# the comparison checks the discretisation and the algorithm rather than
# the solver iteration paths: at 1e-13 the light air (rho 1) drifts by 1e-9
# in a few steps.
#
# Gates: every written time must agree within 1e-7 (bubbleColumnLinear and
# bubbleColumnCN) or 1e-6 (damBreak4phase, damBreak4phaseCN) of each
# field's largest reference value (alpha, U and phi of every phase, p_rgh,
# p). The tutorial bubbleColumn uses
# limitedLinearV, whose limiter switches on the last bits of the velocity
# differences: OpenFOAM's own result moves by 3e-7 when the water density
# changes by one unit in the last place. That case is held to 1e-6 in the
# L2 norm. VelaCFD runs with -strict (no ignored or unread settings).
#
# The Debian OpenFOAM v1912 build computes fvc::reconstruct with a defective
# tensor & vector product (in every odd cell the y component uses the new
# x). On the Cartesian meshes the tensor is diagonal and nothing changes; on
# mixerVessel2D's mesh the phase velocities get spurious y components of
# 1e3 m/s in the first step, which the virtual mass then amplifies until
# OpenFOAM stops. That case runs VelaCFD with VELA_EMULATE_V1912_ALIASING=1
# (validation only), and a control run without it must differ.
#
# Must-fail controls: each comparison is repeated with the water density
# raised by 0.1% in the VelaCFD copy, and that comparison must FAIL. A
# determinism gate runs bubbleColumn twice with binary output and requires
# identical bytes; its control changes that density by one unit in the
# last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/multiphase_euler_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: multiphase_euler_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v multiphaseEulerFoam >/dev/null || { echo "OpenFOAM is not sourced (multiphaseEulerFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -f "$d/multiphase/multiphaseEulerFoam/bubbleColumn/constant/transportProperties" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 multiphaseEulerFoam tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT=$TUT/multiphase/multiphaseEulerFoam
echo "== OpenFOAM: $(command -v multiphaseEulerFoam), tutorials: $TUT, work dir: $WORK"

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
tightPCG='{ solver PCG; preconditioner DIC; tolerance 1e-17; relTol 0; maxIter 3000; }'
tp() { echo "$1/constant/transportProperties"; }

# makeCase tutorial dst endTime writeInterval
makeCase() {
    local c=$2
    rm -rf "$c"
    cp -r "$TUT/$1" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c"/0.0* "$c"/[1-9]*
    (cd "$c" && {
        if [ -d 0.orig ]; then rm -rf 0 && cp -r 0.orig 0; fi
        for f in 0/alpha.*.orig; do [ -e "$f" ] && cp "$f" "${f%.orig}"; done
        if [ -f system/blockMeshDict.m4 ]; then m4 system/blockMeshDict.m4 > system/blockMeshDict; fi
        blockMesh > log.blockMesh 2>&1 &&
            { [ ! -f system/topoSetDict ] || { of topoSet > log.topoSet 2>&1 && of setsToZones -noFlipMap > log.setsToZones 2>&1; }; } &&
            { [ ! -f system/setFieldsDict ] || of setFields > log.setFields 2>&1; }
    }) || { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry writeInterval -set "$4" "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry 'solvers/"pcorr.*"' -set "$tightPCG" "$c/system/fvSolution"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A gate fieldsOf velaEnv

bubbleFields="alpha.air alpha.water U.air U.water phi.air phi.water p_rgh p"
makeCase bubbleColumn "$WORK/bubbleColumn" 0.25 0.05
cases+=("bubbleColumn 0.25")
gate[bubbleColumn]="--l2:1e-6"
fieldsOf[bubbleColumn]=$bubbleFields

c="$WORK/bubbleColumnLinear"
makeCase bubbleColumn "$c" 0.25 0.05
sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/' "$c/system/fvSchemes"
cases+=("bubbleColumnLinear 0.25")
fieldsOf[bubbleColumnLinear]=$bubbleFields

c="$WORK/bubbleColumnCN"
makeCase bubbleColumn "$c" 0.25 0.05
sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/' "$c/system/fvSchemes"
fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$c/system/fvSchemes"
cases+=("bubbleColumnCN 0.25")
fieldsOf[bubbleColumnCN]=$bubbleFields

# bubbleColumnOuter: bubbleColumnLinear with 3 outer correctors and the
# tutorial's 2 alpha sub-cycles, 0.05 s. OpenFOAM's sub-cycles store alpha's
# old level at each sub-cycle time index: later outer correctors start from
# the previous corrector's fractions, except in the run's first step, whose
# first sub-cycle index equals the global one (the step's starting level).
c="$WORK/bubbleColumnOuter"
makeCase bubbleColumn "$c" 0.05 0.025
sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/' "$c/system/fvSchemes"
sed -i 's/^\( *nOuterCorrectors *\)1;/\13;/' "$c/system/fvSolution"
grep -q "nOuterCorrectors 3;" "$c/system/fvSolution" || { echo "$c: nOuterCorrectors edit failed"; exit 1; }
cases+=("bubbleColumnOuter 0.05")
fieldsOf[bubbleColumnOuter]=$bubbleFields

# bubbleColumnRelax: bubbleColumnOuter with p_rgh field relaxation 0.9 on
# the first two correctors (p_rgh.relax() after the phase fluxes; the
# velocities take the matrix flux of the relaxed p_rgh).
c="$WORK/bubbleColumnRelax"
rm -rf "$c"
cp -r "$WORK/bubbleColumnOuter" "$c"
python3 - "$c/system/fvSolution" <<'PYEOF'
import re, sys
f = sys.argv[1]
s = open(f).read()
t = re.sub(r"relaxationFactors\n\{.*?\n\}\n",
           "relaxationFactors\n{\n    fields\n    {\n        p_rgh 0.9;\n    }\n"
           "    equations\n    {\n        \".*\" 1;\n    }\n}\n", s, count=1, flags=re.S)
assert t != s
open(f, "w").write(t)
PYEOF
cases+=("bubbleColumnRelax 0.05")
fieldsOf[bubbleColumnRelax]=$bubbleFields

# bubbleColumnCyclic: bubbleColumnLinear with cyclic side walls
# (euler_cyclic_variant.py: the walls patch becomes the cyclic pair
# left/right), 0.1 s.
c="$WORK/bubbleColumnCyclic"
makeCase bubbleColumn "$c" 0.1 0.05
sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/' "$c/system/fvSchemes"
python3 "$HERE/euler_cyclic_variant.py" "$c" && (cd "$c" && blockMesh > log.blockMesh 2>&1) ||
    { echo "$c: cyclic variant failed"; exit 1; }
cases+=("bubbleColumnCyclic 0.1")
fieldsOf[bubbleColumnCyclic]=$bubbleFields

# bubbleColumnAMI: as bubbleColumnCyclic with the walls kept and the column
# cut in two by a conformal cyclicAMI pair at x = 0.072 (ami_cut.sh): no
# ddt flux correction on the AMI faces, as v1912.
c="$WORK/bubbleColumnAMI"
makeCase bubbleColumn "$c" 0.1 0.05
sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/' "$c/system/fvSchemes"
bash "$HERE/ami_cut.sh" "$c" 0.072 0.0015 || exit 1
cases+=("bubbleColumnAMI 0.1")
fieldsOf[bubbleColumnAMI]=$bubbleFields

# bubbleColumnSymmetry: the left side wall as a symmetryPlane
# (euler_cyclic_variant.py --symmetry; the H and HbyA face values there are
# mirrored, so no flux), 0.1 s.
c="$WORK/bubbleColumnSymmetry"
makeCase bubbleColumn "$c" 0.1 0.05
sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/' "$c/system/fvSchemes"
python3 "$HERE/euler_cyclic_variant.py" --symmetry "$c" && (cd "$c" && blockMesh > log.blockMesh 2>&1) ||
    { echo "$c: symmetry variant failed"; exit 1; }
cases+=("bubbleColumnSymmetry 0.1")
fieldsOf[bubbleColumnSymmetry]=$bubbleFields

c="$WORK/bubbleColumnMRF"
makeCase bubbleColumn "$c" 0.25 0.05
sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/' "$c/system/fvSchemes"
cat > "$c/system/topoSetDict" <<'EOD'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name rotor; type cellSet; action new; source boxToCell; sourceInfo { box (0.03 0.3 -1) (0.12 0.6 1); } }
);
EOD
cat > "$c/constant/MRFProperties" <<'EOD'
FoamFile { version 2.0; format ascii; class dictionary; object MRFProperties; }
MRF1
{
    cellZone rotor;
    active yes;
    nonRotatingPatches ();
    origin (0.075 0.45 0);
    axis (0 0 1);
    omega constant 2;
}
EOD
(cd "$c" && of topoSet > log.topoSet 2>&1 && of setsToZones -noFlipMap > log.setsToZones 2>&1) ||
    { echo "$c: zone generation failed"; exit 1; }
cases+=("bubbleColumnMRF 0.25")
fieldsOf[bubbleColumnMRF]=$bubbleFields

makeCase damBreak4phase "$WORK/damBreak4phase" 0.05 0.025
# v1912 multiphaseEulerFoam never reads maxAlphaCo (its Courant number
# covers the mixture flux only), and -strict reports the unread keyword.
fd -entry maxAlphaCo -remove "$WORK/damBreak4phase/system/controlDict"
cases+=("damBreak4phase 0.05")
gate[damBreak4phase]=1e-6
fourFields="alpha.water alpha.oil alpha.mercury alpha.air U.water U.oil U.mercury U.air
    phi.water phi.oil phi.mercury phi.air p_rgh p"
fieldsOf[damBreak4phase]=$fourFields

c="$WORK/damBreak4phaseCN"
makeCase damBreak4phase "$c" 0.02 0.01
fd -entry maxAlphaCo -remove "$c/system/controlDict"
fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$c/system/fvSchemes"
cases+=("damBreak4phaseCN 0.02")
gate[damBreak4phaseCN]=1e-6
fieldsOf[damBreak4phaseCN]=$fourFields

c="$WORK/mixerVessel2D"
makeCase mixerVessel2D "$c" 0.00027 1
fd -entry writeControl -set timeStep "$c/system/controlDict"
cases+=("mixerVessel2D last")
fieldsOf[mixerVessel2D]=$fourFields
velaEnv[mixerVessel2D]="VELA_EMULATE_V1912_ALIASING=1"

# --- run and compare -----------------------------------------------------------
waterUp='s/^\( *rho  *\)1000;/\11001;/'
fail=0
vela() {  # case-dir log-file [env assignments]
    env ${3:-} "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    g=${gate[$name]:-1e-7}
    fields=${fieldsOf[$name]}
    opt=""
    if [[ $g == --l2:* ]]; then opt=--l2; g=${g#--l2:}; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of multiphaseEulerFoam > log.multiphaseEulerFoam 2>&1) ||
        { echo "$name: multiphaseEulerFoam failed"; tail "$c/log.multiphaseEulerFoam"; exit 1; }
    if [ "$tEnd" = last ]; then
        tEnd=$(find "$c" -maxdepth 1 -regex '.*/[0-9.e+-]+' -printf '%f\n' | sort -g | tail -1)
    fi
    vela "$v" "$v/log.vela" "${velaEnv[$name]:-}" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (multiphaseEulerFoam)" "$v/log.vela" ||
        { echo "$name: vela did not run multiphaseEulerFoam"; fail=1; }
    echo "== $name (gate ${opt:+L2 }$g)"
    for d in "$c"/[0-9]*; do
        t=$(basename "$d")
        [[ $t =~ ^[0-9.e+-]+$ ]] || continue
        [ "$t" = 0 ] && continue
        [ -d "$v/$t" ] || { echo " t = $t: missing in VelaCFD"; fail=1; continue; }
        # shellcheck disable=SC2086
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" $opt "$v/$t" "$c/$t" "$g" $fields || fail=1
        else
            python3 "$COMPARE" $opt "$v/$t" "$c/$t" "$g" $fields > "$v/compare_$t.txt" ||
                { echo " t = $t"; cat "$v/compare_$t.txt"; fail=1; }
        fi
    done
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.multiphaseEulerFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: water density x 1.001.
    sed -i "$waterUp" "$(tp "${v}_control")"
    if cmp -s "$(tp "${v}_control")" "$(tp "$c")"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" "${velaEnv[$name]:-}" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" $opt "${v}_control/$tEnd" "$c/$tEnd" "$g" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% density change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    # Emulation control: without the emulated OpenFOAM defect the result
    # must differ (the emulation is what the comparison relies on).
    if [ -n "${velaEnv[$name]:-}" ]; then
        e="${v}_exact"
        rm -rf "$e" && cp -r "$c" "$e"
        find "$e" -maxdepth 1 -regex '.*/[0-9.e+-]+' ! -name 0 -exec rm -rf {} +
        rm -f "$e"/log.*
        vela "$e" "$e/log.vela" || { echo "$name: exact run failed"; fail=1; continue; }
        # shellcheck disable=SC2086
        if python3 "$COMPARE" $opt "$e/$tEnd" "$c/$tEnd" "$g" $fields > "$e/compare.txt"; then
            echo "  emulation control: the exact product PASSED, so the emulation is not exercised"; fail=1
        else
            echo "  emulation control: the exact product differs (as expected)"
        fi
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
    rm -rf "$d$k" && cp -r "$WORK/bubbleColumn_vela" "$d$k"
    find "$d$k" -maxdepth 1 -regex '.*/[0-9.e+-]+' ! -name 0 -exec rm -rf {} +
    rm -rf "$d$k"/log.* "$d$k"/compare_*
    fd -entry endTime -set 0.1 "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.1 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *rho  *\)1000;/\11000.0000000000001;/' "$(tp "${d}ulp")"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (bubbleColumn, 20 steps, binary output)"
files="alpha.air alpha.water U.air U.water p_rgh p phi.air phi.water"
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
echo "== all multiphaseEulerFoam validation gates passed"

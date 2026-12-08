#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the reactingTwoPhaseEulerFoam mode of the Euler-Euler
# two-phase solver: VelaCFD (`vela`, reactingTwoPhaseEulerFoam cases)
# against a real OpenFOAM reactingTwoPhaseEulerFoam on the laminar
# bubbleColumn tutorial (basicTwoPhaseSystem, pure air and water phases,
# isothermal air bubbles, SchillerNaumann + segregated drag, virtual mass and
# Ranz-Marshall heat transfer, linear blending by the continuous fractions):
#   bubbleColumn            tutorial settings, 0.1 s
#   bubbleColumnLinear      linear convection of e, K and the pressure work,
#                           0.1 s
#   bubbleColumnAdjustable  as bubbleColumnLinear with maxCo 0.1: the deltaT
#                           sequence must be identical
#   bubbleColumnNoBlending  as bubbleColumnLinear with blending none (water
#                           continuous), 0.02 s: without blending the flow
#                           amplifies round-off quickly (OpenFOAM's own result
#                           moves by 2e-3 at 0.05 s when the water density
#                           changes by one unit in the last place)
# The tutorial writes nothing before 1 s, so each case sets its own write
# interval. The linear solvers are converged to 1e-13.
#
# Gates: every written time of the linear-energy cases must agree within
# 1e-7 of each field's largest reference value (alpha.air, p_rgh, p, U.air,
# U.water, T.air, T.water, phi.air, phi.water). In the tutorial case the
# energy starts uniform, and limitedLinear's limiter on a uniform field
# depends on the last bit of each value, so that case is held to 1e-5 in
# the L2 norm. VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with the water density
# (rho0) raised by 0.1% in the VelaCFD copy, and that comparison must FAIL.
# A determinism gate runs bubbleColumnLinear twice with binary output and
# requires identical bytes; its control changes that density by one unit in
# the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/reacting_two_phase_euler_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reacting_two_phase_euler_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
APP=reactingTwoPhaseEulerFoam
command -v $APP >/dev/null || { echo "OpenFOAM is not sourced ($APP not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/$APP/laminar/bubbleColumn" ]; then TUT=$d; break; fi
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
tight='{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }'
tightPCG='{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }'
pp() { echo "$1/constant/phaseProperties"; }

# columnCase dst endTime writeInterval [tutorial (laminar/bubbleColumn)]
columnCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/${4:-laminar/bubbleColumn}" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && { [ ! -f 0/alpha.air.orig ] || cp 0/alpha.air.orig 0/alpha.air; } && blockMesh > log.blockMesh 2>&1 &&
        of setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"e.*"' -set "$tight" "$c/system/fvSolution"
    if [ -n "${4:-}" ]; then fd -entry 'solvers/"(k|epsilon|Theta).*"' -set "$tight" "$c/system/fvSolution"; fi
}
setTable() {  # file key body: replace the (empty) table "key ( ... );"
    python3 -c 'import re,sys; f,k,b=sys.argv[1:4]; s=open(f).read(); t=re.sub(r"\n"+k+r"\n\(.*?\n\);", lambda m: "\n"+k+"\n(\n"+b+"\n);", s, count=1, flags=re.S); assert t!=s, k; open(f,"w").write(t)' "$1" "$2" "$3"
}
wallDistMeshWave() { printf '\nwallDist\n{\n    method meshWave;\n    nRequired yes;\n}\n' >> "$1/system/fvSchemes"; }
linearEnergy() {
    sed -i 's/Gauss limitedLinear 1;/Gauss linear;/' "$1/system/fvSchemes"
    ! grep -q "limitedLinear 1;" "$1/system/fvSchemes" || { echo "$1: linearEnergy edit failed"; exit 1; }
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A gate extra

columnCase "$WORK/bubbleColumn" 0.1 0.025
cases+=("bubbleColumn 0.1")
gate[bubbleColumn]="--l2:1e-5"

c="$WORK/bubbleColumnLinear"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
cases+=("bubbleColumnLinear 0.1")

c="$WORK/bubbleColumnAdjustable"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry maxCo -set 0.1 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
cases+=("bubbleColumnAdjustable 0.1")

c="$WORK/bubbleColumnNoBlending"
columnCase "$c" 0.02 0.005
linearEnergy "$c"
python3 - "$(pp "$c")" <<'EOP'
import re, sys
f = sys.argv[1]
s = open(f).read()
t = re.sub(r"\nblending\n\{.*?\n\}\n",
           "\nblending\n{\n    default\n    {\n        type none;\n        continuousPhase water;\n    }\n}\n",
           s, count=1, flags=re.S)
assert t != s
open(f, "w").write(t)
EOP
cases+=("bubbleColumnNoBlending 0.02")

# Lift and wall lubrication (no v1912 laminar tutorial uses them), on
# bubbleColumnLinear to 0.02 s:
#   bubbleColumnLift       constantCoefficient lift, Antal wall lubrication
#                          (air in water)
#   bubbleColumnLiftSwapped the same with the surface tension pair named
#                          "(water and air)" (see below)
#   bubbleColumnTomiyama   Tomiyama lift and Frank wall lubrication (air in
#                          water); sine-damped LegendreMagnaudet lift and
#                          Tomiyama wall lubrication (water in air)
#   bubbleColumnWallDamped cosine-damped Moraga lift (air in water) and
#                          linearly damped constantCoefficient lift (water
#                          in air)
c="$WORK/bubbleColumnLift"
columnCase "$c" 0.02 0.01
linearEnergy "$c"
wallDistMeshWave "$c"
setTable "$(pp "$c")" lift '    (air in water) { type constantCoefficient; Cl 0.5; }'
setTable "$(pp "$c")" wallLubrication '    (air in water) { type Antal; Cw1 -0.01; Cw2 0.05; }'
cases+=("bubbleColumnLift 0.02")

# v1912 applies lift and wall lubrication in the orientation of the phase
# pair its first table created (here surfaceTension's "(water and air)"),
# while the blended model computes them for the phase its own table names
# first: with the names swapped the forces change sign.
c="$WORK/bubbleColumnLiftSwapped"
rm -rf "$c" && cp -r "$WORK/bubbleColumnLift" "$c"
sed -i 's/^    (air and water)$/    (water and air)/' "$(pp "$c")"
grep -q "^    (water and air)$" "$(pp "$c")" || { echo "$c: surfaceTension edit failed"; exit 1; }
cases+=("bubbleColumnLiftSwapped 0.02")

c="$WORK/bubbleColumnTomiyama"
columnCase "$c" 0.02 0.01
linearEnergy "$c"
wallDistMeshWave "$c"
setTable "$(pp "$c")" lift '    (air in water) { type Tomiyama; }
    (water in air) { type wallDamped; lift { type LegendreMagnaudet; residualRe 1e-3; } wallDamping { type sine; Cd 2; } }'
setTable "$(pp "$c")" wallLubrication '    (air in water) { type Frank; Cwd 10; Cwc 10; p 1.7; } (water in air) { type Tomiyama; Cwd 1; }'
cases+=("bubbleColumnTomiyama 0.02")

c="$WORK/bubbleColumnWallDamped"
columnCase "$c" 0.02 0.01
linearEnergy "$c"
wallDistMeshWave "$c"
setTable "$(pp "$c")" lift '    (air in water) { type wallDamped; lift { type Moraga; } wallDamping { type cosine; Cd 1; } }
    (water in air) { type wallDamped; lift { type constantCoefficient; Cl 0.25; } wallDamping { type linear; Cd 2; } }'
cases+=("bubbleColumnWallDamped 0.02")

# Phase turbulence (the RAS and LES tutorials, linear convection, 0.02 s;
# the k-epsilon and k-equation solvers converged to 1e-13 as well):
#   bubbleColumnRAS         mixtureKEpsilon in both phases (the RAS
#                           tutorial): km and epsilonm, the gas k and
#                           epsilon from Ct2, alphatWallFunction walls
#   bubbleColumnKEpsilon    kEpsilon in both phases; the initial air fraction
#                           is held within [0.01, 0.99] (a phase fraction of
#                           exactly 0 makes OpenFOAM's own k equation divide
#                           by zero)
#   bubbleColumnLES         NicenoKEqn (water) and continuousGasKEqn (air),
#                           the LES tutorial
#   bubbleColumnSmagorinsky SmagorinskyZhang (water) and Smagorinsky (air)
turbFields="k.air k.water nut.air nut.water alphat.air alphat.water"
c="$WORK/bubbleColumnRAS"
columnCase "$c" 0.02 0.01 RAS/bubbleColumn
linearEnergy "$c"
cases+=("bubbleColumnRAS 0.02")
extra[bubbleColumnRAS]="$turbFields epsilon.air epsilon.water km epsilonm"

c="$WORK/bubbleColumnKEpsilon"
columnCase "$c" 0.02 0.01 RAS/bubbleColumn
linearEnergy "$c"
sed -i 's/^\( *RASModel  *\)mixtureKEpsilon;.*/\1kEpsilon;/' "$c"/constant/turbulenceProperties.*
[ "$(cat "$c"/constant/turbulenceProperties.* | grep -c 'RASModel  *kEpsilon;')" = 2 ] ||
    { echo "$c: RASModel edit failed"; exit 1; }
python3 - "$c/0/alpha.air" <<'EOP'
import re, sys
f = sys.argv[1]
s = open(f).read()
m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", s)
n = int(m.group(1))
body = s[m.end():]
j = body.find(")")
v = [min(max(float(x), 0.01), 0.99) for x in body[:j].split()]
assert len(v) == n
open(f, "w").write(s[:m.end()] + "\n" + "\n".join(repr(x) for x in v) + "\n" + body[j:])
EOP
cases+=("bubbleColumnKEpsilon 0.02")
extra[bubbleColumnKEpsilon]="$turbFields epsilon.air epsilon.water"

c="$WORK/bubbleColumnLES"
columnCase "$c" 0.02 0.01 LES/bubbleColumn
linearEnergy "$c"
cases+=("bubbleColumnLES 0.02")
extra[bubbleColumnLES]="$turbFields"

c="$WORK/bubbleColumnSmagorinsky"
rm -rf "$c" && cp -r "$WORK/bubbleColumnLES" "$c"
sed -i 's/^\( *LESModel  *\)NicenoKEqn;.*/\1SmagorinskyZhang;/; s/^\( *LESModel  *\)continuousGasKEqn;.*/\1Smagorinsky;/' \
    "$c"/constant/turbulenceProperties.*
grep -q "LESModel  *SmagorinskyZhang;" "$c/constant/turbulenceProperties.water" ||
    { echo "$c: LESModel edit failed"; exit 1; }
cases+=("bubbleColumnSmagorinsky 0.02")
extra[bubbleColumnSmagorinsky]="nut.air nut.water alphat.air alphat.water"

# Turbulent dispersion on bubbleColumnRAS:
#   bubbleColumnDispersion        Gosman (water in air) and Burns (air in
#                                 water, residualAlpha 1e-3)
#   bubbleColumnDispersionSwapped LopezDeBertodano (air in water) and
#                                 constantCoefficient (water in air), with
#                                 the pairs named "(water and air)": the
#                                 fluxes then use the water fraction's
#                                 gradient
c="$WORK/bubbleColumnDispersion"
rm -rf "$c" && cp -r "$WORK/bubbleColumnRAS" "$c"
setTable "$(pp "$c")" turbulentDispersion '    (water in air) { type Gosman; sigma 0.7; }
    (air in water) { type Burns; sigma 0.9; residualAlpha 1e-3; }'
cases+=("bubbleColumnDispersion 0.02")
extra[bubbleColumnDispersion]="${extra[bubbleColumnRAS]}"

c="$WORK/bubbleColumnDispersionSwapped"
rm -rf "$c" && cp -r "$WORK/bubbleColumnRAS" "$c"
setTable "$(pp "$c")" turbulentDispersion '    (air in water) { type LopezDeBertodano; Ctd 1.0; }
    (water in air) { type constantCoefficient; Ctd 0.5; }'
sed -i 's/^    (air and water)$/    (water and air)/' "$(pp "$c")"
grep -q "^    (water and air)$" "$(pp "$c")" || { echo "$c: pair name edit failed"; exit 1; }
cases+=("bubbleColumnDispersionSwapped 0.02")
extra[bubbleColumnDispersionSwapped]="${extra[bubbleColumnRAS]}"

# --- run and compare -----------------------------------------------------------
baseFields="alpha.air p_rgh p U.air U.water T.air T.water phi.air phi.water"
waterUp='s/^\( *rho0  *\)1027;/\11028;/'
water=constant/thermophysicalProperties.water
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    g=${gate[$name]:-1e-7}
    fields="$baseFields ${extra[$name]:-}"
    opt=""
    if [[ $g == --l2:* ]]; then opt=--l2; g=${g#--l2:}; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($APP)" "$v/log.vela" || { echo "$name: vela did not run $APP"; fail=1; }
    echo "== $name (gate ${opt:+L2 }$g)"
    n=0
    for d in "$c"/[0-9]*; do
        t=$(basename "$d")
        [[ $t =~ ^[0-9.e+-]+$ ]] || continue
        [ "$t" = 0 ] && continue
        n=$((n + 1))
        # shellcheck disable=SC2086
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" $opt "$v/$t" "$c/$t" "$g" $fields || fail=1
        else
            python3 "$COMPARE" $opt "$v/$t" "$c/$t" "$g" $fields > "$v/compare_$t.txt" ||
                { echo " t = $t"; cat "$v/compare_$t.txt"; fail=1; }
        fi
    done
    [ "$n" -ge 2 ] || { echo "  only $n written times to compare"; fail=1; }
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$APP" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: water density x 1.001.
    sed -i "$waterUp" "${v}_control/$water"
    if cmp -s "${v}_control/$water" "$c/$water"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" $opt "${v}_control/$tEnd" "$c/$tEnd" "$g" $fields > "${v}_control/compare.txt"; then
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
# output); one ULP in the water density gives different bytes.
d="$WORK/bubbleColumn_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/bubbleColumnLinear_vela" "$d$k"
    find "$d$k" -maxdepth 1 -regex '.*/[0-9.e+-]+' ! -name 0 -exec rm -rf {} +
    rm -rf "$d$k"/log.* "$d$k"/compare_*
    fd -entry writeInterval -set 0.1 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *rho0  *\)1027;/\11027.0000000000002;/' "${d}ulp/$water"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (bubbleColumnLinear, 20 steps, binary output)"
files="alpha.air U.air U.water T.air T.water p_rgh p phi.air phi.water"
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
echo "== all reactingTwoPhaseEulerFoam gates passed"

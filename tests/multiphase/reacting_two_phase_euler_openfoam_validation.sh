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
#   bubbleColumnCN          as bubbleColumnLinear with CrankNicolson 0.5
#   bubbleColumnNoBlending  as bubbleColumnLinear with blending none (water
#                           continuous), 0.02 s: without blending the flow
#                           amplifies round-off quickly (OpenFOAM's own result
#                           moves by 2e-3 at 0.05 s when the water density
#                           changes by one unit in the last place)
#   bubbleColumnEnthalpy    as bubbleColumnLinear with sensible enthalpy
#                           (hRefConst, dpdt) for air and eRefConst water,
#                           0.05 s
#   bubbleColumnCyclic, bubbleColumnCyclicFace, bubbleColumnCyclicKEpsilon
#                           cyclic side walls (see below)
#   bubbleColumnSymmetry, bubbleColumnSymmetryFace
#                           the left side wall as a symmetryPlane (see below)
#   bubbleColumnDeposition, bubbleColumnDepositionFace
#                           deposition phase transfer (see below)
#   bubbleColumnMRF         as bubbleColumnLinear with an MRF rotor zone,
#                           six steps of 1e-3 s (L2 1e-6, see below);
#                           bubbleColumnMRFFace with faceMomentum yes;
#                           bubbleColumnCyclicMRF with cyclic side walls
#   steamInjection          thermal phase change (thermalPhaseChangeTwo-
#                           PhaseSystem, two-resistance heat transfer to the
#                           saturation temperature, interfacial mass
#                           transfer) on the steamInjection tutorial without
#                           its injection source and with faceMomentum no,
#                           from a seeded steam cloud in water around the
#                           saturation temperature, 30 steps
#   steamInjectionFace      the same with faceMomentum yes (face momentum
#                           equations, face drag and virtual mass), as the
#                           tutorial runs
#   steamInjectionTransonic(Face)  the same (pU and pUf) with PIMPLE transonic yes
#   steamInjectionTableFile the tutorial's setTimeStep with a tableFile deltaT
#   bubbleColumnLimitT      bubbleColumnLinear with phase limitTemperature options
#   bubbleColumnLTS(Face), bubbleColumnCyclicLTS
#                           bubbleColumnLinear with local time stepping
#                           (localEuler, maxCo 0.04), five pseudo-steps; pU
#                           and pUf; more LTS cases with other models below
#   injection               the laminar injection tutorial with its
#                           fvOptions sources from time 0 (see below)
#   steamInjectionSource, steamInjectionSourceFace
#                           those two with the tutorial's injection
#                           (fvOptions mass, energy and momentum sources of
#                           the steam) from time 0
#   bubbleColumnLiftSwappedFace, bubbleColumnWallDampedFace,
#   bubbleColumnDispersionSwappedFace
#                           (bubbleColumnLiftSwapped and
#                           bubbleColumnDispersionSwapped, and their Face
#                           forms, also compare the phaseForces fields)
#                           those cases with faceMomentum yes
#   fluidisedBed, fluidisedBedFace, fluidisedBedRAS, fluidisedBedRASFace,
#   fluidisedBedRASHrenyaSinclair
#                           granular particle phases (see below)
#   bubbleColumnEvaporatingReacting, bubbleColumnEvaporatingReactingLaminar,
#   bubbleColumnEvaporatingReactingEDC2005, bubbleColumnEvaporatingReactingEDC2016
#                           a reacting gas phase (see below)
#   LBend, LBendSeeded, LBendSeededPU, LBendFriction
#                           kinetic theory with Johnson-Jackson walls and
#                           Schaeffer friction (see below)
#   bubbleColumnPolydisperse, bubbleColumnPolydisperseRenorm,
#   bubbleColumnPolydisperseFace
#                           a population balance of air size groups (see
#                           below)
#   wallBoiling, wallBoiling1D, wallBoiling1DLinearTsub, wallBoiling1DKI,
#   wallBoiling1DPolynomialTsat
#                           the RAS wallBoiling tutorials with the heat flux
#                           of their second stage from time 0 (wall boiling,
#                           see below), 50 steps
#   wallBoiling1DPolydisperse(NW)
#                           wallBoiling1D with a population balance of the
#                           steam (phaseChange drift, wallBoiling nucleation)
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
of() { LD_PRELOAD="$PRELOAD${OFPRE:+ $OFPRE}" "$@"; }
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

# phaseForces function objects for both phases (the force fields are
# compared like the solution fields).
phaseForcesFOs() {  # case
    cat >> "$1/system/controlDict" <<'EOF2'
functions
{
    forcesAir { type phaseForces; libs (reactingEulerFoamFunctionObjects); phase air; writeControl writeTime; }
    forcesWater { type phaseForces; libs (reactingEulerFoamFunctionObjects); phase water; writeControl writeTime; }
}
EOF2
}
forceFields() {  # model names
    local m out=""
    for m in "$@"; do out+="${m}Force.air ${m}Force.water "; done
    echo "$out"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A gate extra base ctrl tfile ofpre fo

columnCase "$WORK/bubbleColumn" 0.1 0.025
cases+=("bubbleColumn 0.1")
gate[bubbleColumn]="--l2:1e-5"

c="$WORK/bubbleColumnLinear"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
cases+=("bubbleColumnLinear 0.1")

# fvOptions limitTemperature with phase (the air heats from 300 K and is held
# at 320 K; the water is held above 345 K).
c="$WORK/bubbleColumnLimitT"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
cat > "$c/constant/fvOptions" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvOptions; }
limitAir { type limitTemperature; selectionMode all; min 290; max 320; phase air; }
limitWater { type limitTemperature; selectionMode all; min 345; max 400; phase water; }
EOF2
cases+=("bubbleColumnLimitT 0.1")

# Local time stepping (ddt localEuler): rDeltaT from the phase fluxes with
# maxCo 0.04 (the default 0.2 gives pseudo-steps of 0.027 s, where OpenFOAM's
# own result moves by 2e-8 when the p_rgh tolerance changes), smoothed, then
# five pseudo-steps. The tutorial's symGaussSeidel e.water solve stops at
# maxIter in the first step: PBiCGStab converges it.
for n in bubbleColumnLTS bubbleColumnLTSFace; do
    c="$WORK/$n"
    columnCase "$c" 5 1
    linearEnergy "$c"
    sed -i 's/^\( *default  *\)Euler;/\1localEuler;/' "$c/system/fvSchemes"
    grep -q localEuler "$c/system/fvSchemes" || { echo "$c: localEuler edit failed"; exit 1; }
    fd -entry deltaT -set 1 "$c/system/controlDict"
    fd -entry PIMPLE/maxCo -add 0.04 "$c/system/fvSolution"
    fd -entry 'solvers/"e.*"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-30; relTol 0; maxIter 60; }' \
        "$c/system/fvSolution"
    cases+=("$n 5")
done
fd -entry PIMPLE/faceMomentum -add yes "$WORK/bubbleColumnLTSFace/system/fvSolution"
# ... with cyclic side walls (euler_cyclic_variant.py): fvc::smooth's wave
# crosses the cyclic halves as OpenFOAM's FaceCellWave does.
c="$WORK/bubbleColumnCyclicLTS"
rm -rf "$c" && cp -r "$WORK/bubbleColumnLTS" "$c"
python3 "$HERE/euler_cyclic_variant.py" "$c" && (cd "$c" && blockMesh > log.blockMesh 2>&1) ||
    { echo "$c: cyclic variant failed"; exit 1; }
cases+=("bubbleColumnCyclicLTS 5")

c="$WORK/bubbleColumnAdjustable"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry maxCo -set 0.1 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
cases+=("bubbleColumnAdjustable 0.1")

# Crank-Nicolson 0.5 (0.9 makes the column unstable in OpenFOAM itself):
# every ddt term of the phase models, the pressure equation and dpdt keeps
# a ddt0 field advanced at every use. OpenFOAM's own result moves by 2e-8
# in U in the second step when the p_rgh tolerance changes from 1e-13 to
# 1e-15 (the dpdt of the first step is large), so the gate is 1e-6.
c="$WORK/bubbleColumnCN"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$c/system/fvSchemes"
cases+=("bubbleColumnCN 0.1")
gate[bubbleColumnCN]=1e-6

# The laminar IATE tutorial: the air's diameter from the transported
# interfacial area concentration (wake entrainment; the random coalescence
# and turbulent break-up need the water's k, zero here). kappai is solved
# twice per outer corrector (fluid.correct() also ends EEqns.H) and
# convected linearly (vanLeer flips on round-off in the uniform kappai).
c="$WORK/bubbleColumnIATE"
columnCase "$c" 0.05 0.025 laminar/bubbleColumnIATE
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry 'solvers/"(U|kappai).*"' -set "$tight" "$c/system/fvSolution"
sed -i 's/div(phi.air,kappai.air) *Gauss vanLeer;/div(phi.air,kappai.air) Gauss linear;/' "$c/system/fvSchemes"
grep -q "kappai.air) Gauss linear;" "$c/system/fvSchemes" || { echo "$c: kappai scheme edit failed"; exit 1; }
cases+=("bubbleColumnIATE 0.05")
extra[bubbleColumnIATE]="kappai.air d.air"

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
phaseForcesFOs "$c"
extra[bubbleColumnLiftSwapped]="${extra[bubbleColumnLiftSwapped]:-} $(forceFields drag virtualMass lift wallLubrication)"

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

# The other v1912 drag models, the Tomiyama swarm correction and the aspect
# ratio models (no v1912 tutorial uses them), on bubbleColumnLinear to
# 0.02 s via interfacial_variant.py: bubbleColumnDragA..E (see that file);
# A and B add Tomiyama lift (air in water), whose EoH2 uses the aspect
# ratio (B: Tomiyama, from the meshWave wall distance).
for v in A B C D E F; do
    c="$WORK/bubbleColumnDrag$v"
    columnCase "$c" 0.02 0.01
    linearEnergy "$c"
    wallDistMeshWave "$c"
    python3 "$HERE/interfacial_variant.py" "$(echo "$v" | tr '[:upper:]' '[:lower:]')" "$c"
    case $v in A | B) setTable "$(pp "$c")" lift '    (air in water) { type Tomiyama; }' ;; esac
    cases+=("bubbleColumnDrag$v 0.02")
done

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
#   bubbleColumnKOmegaSST   kOmegaSST in both phases
#   bubbleColumnKOmegaSSTSato  kOmegaSSTSato in the water, kOmegaSST in the air
#   bubbleColumnKEqn        kEqn (water) and Smagorinsky (air)
#   bubbleColumnLahey       LaheyKEpsilon (water) and continuousGasKEpsilon
#                           (air) on bubbleColumnKEpsilon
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

c="$WORK/bubbleColumnLahey"
rm -rf "$c" && cp -r "$WORK/bubbleColumnKEpsilon" "$c"
sed -i 's/^\( *RASModel  *\)kEpsilon;.*/\1continuousGasKEpsilon;/' "$c/constant/turbulenceProperties.air"
sed -i 's/^\( *RASModel  *\)kEpsilon;.*/\1LaheyKEpsilon;/' "$c/constant/turbulenceProperties.water"
grep -q "RASModel  *LaheyKEpsilon;" "$c/constant/turbulenceProperties.water" ||
    { echo "$c: RASModel edit failed"; exit 1; }
# Lahey's bubble-induced k source, Cp |Ur|^3 alpha_gas/d_gas per unit liquid
# mass, is meant for bubbles in a continuous liquid: in the tutorial's air
# head space (water fraction 0.01, |Ur| 12 m/s) it drives nut.water to 1e7
# within a step, and neither code's k and energy solvers converge any more.
# So the air fraction is held within [0.01, 0.75] (the gas blend of
# continuousGasKEpsilon is still exercised above 0.5), with PBiCGStab for
# k, epsilon and energy and 1 ms steps.
python3 - "$c/0/alpha.air" <<'EOP'
import re, sys
f = sys.argv[1]
s = open(f).read()
m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", s)
body = s[m.end():]
j = body.find(")")
v = [min(max(float(x), 0.01), 0.75) for x in body[:j].split()]
assert len(v) == int(m.group(1))
open(f, "w").write(s[:m.end()] + "\n" + "\n".join(repr(x) for x in v) + "\n" + body[j:])
EOP
for e in '"(k|epsilon).*"' '"(h|e).*"'; do
    fd -entry "solvers/$e" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }' "$c/system/fvSolution"
done
fd -entry deltaT -set 0.001 "$c/system/controlDict"
fd -entry endTime -set 0.004 "$c/system/controlDict"
fd -entry writeInterval -set 0.002 "$c/system/controlDict"
cases+=("bubbleColumnLahey 0.004")
extra[bubbleColumnLahey]="${extra[bubbleColumnKEpsilon]} nutEff.air"

# Cyclic side walls (euler_cyclic_variant.py: the walls patch becomes the
# cyclic pair left/right):
#   bubbleColumnCyclic          bubbleColumnLinear's settings, 0.02 s
#   bubbleColumnCyclicFace      faceMomentum yes, ten steps of 1e-3 s
#   bubbleColumnCyclicKEpsilon  bubbleColumnKEpsilon, four steps of 1e-3 s
cyclicColumn() {
    python3 "$HERE/euler_cyclic_variant.py" "$1" && (cd "$1" && blockMesh > log.blockMesh 2>&1) ||
        { echo "$1: cyclic variant failed"; exit 1; }
}
c="$WORK/bubbleColumnCyclic"
columnCase "$c" 0.02 0.01
linearEnergy "$c"
cyclicColumn "$c"
cases+=("bubbleColumnCyclic 0.02")

# bubbleColumnAMI: as bubbleColumnCyclic with the walls kept and the column
# cut in two by a conformal cyclicAMI pair at x = 0.072 (ami_cut.sh): no
# ddt flux correction on the AMI faces, as v1912; bubbleColumnAMIFace with
# faceMomentum yes, ten steps of 1e-3 s.
c="$WORK/bubbleColumnAMI"
columnCase "$c" 0.02 0.01
linearEnergy "$c"
bash "$HERE/ami_cut.sh" "$c" 0.072 0.0015 || exit 1
cases+=("bubbleColumnAMI 0.02")
c="$WORK/bubbleColumnAMIFace"
columnCase "$c" 0.01 0.005
linearEnergy "$c"
bash "$HERE/ami_cut.sh" "$c" 0.072 0.0015 || exit 1
fd -entry PIMPLE/faceMomentum -set yes "$c/system/fvSolution"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
cases+=("bubbleColumnAMIFace 0.01")

c="$WORK/bubbleColumnCyclicFace"
columnCase "$c" 0.01 0.005
linearEnergy "$c"
cyclicColumn "$c"
fd -entry PIMPLE/faceMomentum -set yes "$c/system/fvSolution"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
cases+=("bubbleColumnCyclicFace 0.01")

# Symmetry plane (euler_cyclic_variant.py --symmetry: the left side wall
# becomes the symmetryPlane patch left). v1912's fvMatrix::H() and HbyA
# take the constraint condition there, so the H face values are mirrored
# and carry no flux: bubbleColumnSymmetry (pU, 0.05 s) and
# bubbleColumnSymmetryFace (pUf, ten steps of 1e-3 s like
# bubbleColumnCyclicFace: the face-momentum column is chaotic at 5e-3 s).
symmetryColumn() {
    python3 "$HERE/euler_cyclic_variant.py" --symmetry "$1" && (cd "$1" && blockMesh > log.blockMesh 2>&1) ||
        { echo "$1: symmetry variant failed"; exit 1; }
}
c="$WORK/bubbleColumnSymmetry"
columnCase "$c" 0.05 0.025
linearEnergy "$c"
symmetryColumn "$c"
cases+=("bubbleColumnSymmetry 0.05")
# The first step's e.water solve stops at maxIter 5000 above its 1e-13
# tolerance in OpenFOAM and Vela alike, so U.water carries the round-off of
# that unconverged sweep (1.1e-7 relative with 4 threads in natural order,
# 4e-8 in colour order); the density control moves it by 1e-3.
gate[bubbleColumnSymmetry]=1e-6
c="$WORK/bubbleColumnSymmetryFace"
columnCase "$c" 0.01 0.005
linearEnergy "$c"
symmetryColumn "$c"
fd -entry PIMPLE/faceMomentum -set yes "$c/system/fvSolution"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
cases+=("bubbleColumnSymmetryFace 0.01")

# Deposition of the air onto the water (phaseTransfer, with a linear
# blending of its own): the table names the pair (water and air) while
# the stored pair is (air and water), so v1912's rDmdt(key) flips the sign
# the momentum and energy equations see. bubbleColumnDepositionFace: the
# same with faceMomentum yes, ten steps of 1e-3 s.
depositionTable() {
    setTable "$(pp "$1")" phaseTransfer '    (water and air) { type deposition; droplet air; surface water; efficiency 1e-2; }'
    # Its own blending, with weight in the dilute cells too (the column has
    # no cells between 0.3 and 0.7).
    python3 - "$(pp "$1")" <<'EOP'
import sys
f = sys.argv[1]
s = open(f).read()
b = ("    phaseTransfer\n    {\n        type linear;\n"
     "        minFullyContinuousAlpha.air 1;\n        minPartlyContinuousAlpha.air 0.99;\n"
     "        minFullyContinuousAlpha.water 1;\n        minPartlyContinuousAlpha.water 0.99;\n    }\n")
t = s.replace("blending\n{\n", "blending\n{\n" + b, 1)
assert t != s
open(f, "w").write(t)
EOP
}
c="$WORK/bubbleColumnDeposition"
columnCase "$c" 0.05 0.025
linearEnergy "$c"
depositionTable "$c"
cases+=("bubbleColumnDeposition 0.05")

c="$WORK/bubbleColumnDepositionFace"
columnCase "$c" 0.01 0.005
linearEnergy "$c"
depositionTable "$c"
fd -entry PIMPLE/faceMomentum -set yes "$c/system/fvSolution"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
cases+=("bubbleColumnDepositionFace 0.01")

c="$WORK/bubbleColumnCyclicKEpsilon"
rm -rf "$c" && cp -r "$WORK/bubbleColumnKEpsilon" "$c"
cyclicColumn "$c"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
fd -entry endTime -set 0.004 "$c/system/controlDict"
fd -entry writeInterval -set 0.002 "$c/system/controlDict"
cases+=("bubbleColumnCyclicKEpsilon 0.004")
extra[bubbleColumnCyclicKEpsilon]="${extra[bubbleColumnKEpsilon]}"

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

# kOmegaSST in both phases (bubbleColumnKEpsilon with omega from epsilon,
# meshWave wall distance) and kEqn (water) with Smagorinsky (air) on the
# LES case with the fractions held within [0.01, 0.99], two steps each (one
# ULP moves OpenFOAM's own velocities by 1e-7 after four).
for v in KOmegaSST KEqn; do
    c="$WORK/bubbleColumn$v"
    rm -rf "$c"
    if [ $v = KOmegaSST ]; then cp -r "$WORK/bubbleColumnKEpsilon" "$c"; else cp -r "$WORK/bubbleColumnLES" "$c"; fi
    python3 "$HERE/euler_turbulence_variant.py" "${v/K/k}" "$c"
    fd -entry endTime -set 0.01 "$c/system/controlDict"
    fd -entry writeInterval -set 0.005 "$c/system/controlDict"
    cases+=("bubbleColumn$v 0.01")
done
extra[bubbleColumnKOmegaSST]="k.air k.water nut.air nut.water alphat.air alphat.water omega.air omega.water"
# kOmegaSSTSato in the water (Sato's bubble-induced viscosity from the
# air's diameter, fraction and velocity), kOmegaSST in the air.
c="$WORK/bubbleColumnKOmegaSSTSato"
rm -rf "$c"
cp -r "$WORK/bubbleColumnKOmegaSST" "$c"
sed -i 's/^\(\s*RASModel\s\+\)kOmegaSST;/\1kOmegaSSTSato;/' "$c/constant/turbulenceProperties.water"
grep -q kOmegaSSTSato "$c/constant/turbulenceProperties.water" || { echo "$c: RASModel edit failed"; exit 1; }
cases+=("bubbleColumnKOmegaSSTSato 0.01")
extra[bubbleColumnKOmegaSSTSato]="k.air k.water nut.air nut.water alphat.air alphat.water omega.air omega.water"
extra[bubbleColumnKEqn]="k.water nut.air nut.water alphat.air alphat.water"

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
extra[bubbleColumnDispersionSwapped]="${extra[bubbleColumnRAS]} $(forceFields drag virtualMass turbulentDispersion)"
phaseForcesFOs "$c"

c="$WORK/bubbleColumnEnthalpy"
columnCase "$c" 0.05 0.025
linearEnergy "$c"
fd -entry 'solvers/"e.*"' -remove "$c/system/fvSolution"
fd -entry 'solvers/"(e|h).*"' -set "$tight" "$c/system/fvSolution"
fd -entry thermoType/thermo -set hRefConst "$c/constant/thermophysicalProperties.air"
fd -entry thermoType/energy -set sensibleEnthalpy "$c/constant/thermophysicalProperties.air"
fd -entry mixture/thermodynamics/Tref -set 300 "$c/constant/thermophysicalProperties.air"
fd -entry mixture/thermodynamics/Href -set 1000 "$c/constant/thermophysicalProperties.air"
fd -entry thermoType/thermo -set eRefConst "$c/constant/thermophysicalProperties.water"
fd -entry mixture/thermodynamics/Tref -set 300 "$c/constant/thermophysicalProperties.water"
fd -entry mixture/thermodynamics/Eref -set 5000 "$c/constant/thermophysicalProperties.water"
cases+=("bubbleColumnEnthalpy 0.05")

# MRF: bubbleColumnLinear with a rotor zone (2 rad/s about z) across the
# middle of the water column, six steps of 1e-3 s. As in twoPhaseEulerFoam's
# bubbleColumnMRF gate, the rotating zone amplifies round-off quickly (in
# OpenFOAM alone, a tighter p_rgh tolerance moves the velocities by 2e-7
# within two tutorial steps), so the comparison is in the L2 norm.
c="$WORK/bubbleColumnMRF"
columnCase "$c" 0.006 0.003
fd -entry deltaT -set 0.001 "$c/system/controlDict"
linearEnergy "$c"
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
cases+=("bubbleColumnMRF 0.006")
gate[bubbleColumnMRF]="--l2:1e-6"
# The same with cyclic side walls and the zone against the left one: the
# cyclic faces next to the zone, on both halves, take the relative flux
# (OpenFOAM's excluded faces, synchronised across the pair).
c="$WORK/bubbleColumnCyclicMRF"
rm -rf "$c" && cp -r "$WORK/bubbleColumnMRF" "$c"
rm -rf "$c/constant/polyMesh"
cyclicColumn "$c"
sed -i 's/box (0.03 0.3 -1) (0.12 0.6 1);/box (-1 0.3 -1) (0.05 0.6 1);/' "$c/system/topoSetDict"
(cd "$c" && of topoSet > log.topoSet 2>&1 && of setsToZones -noFlipMap > log.setsToZones 2>&1) ||
    { echo "$c: zone generation failed"; exit 1; }
cases+=("bubbleColumnCyclicMRF 0.006")
gate[bubbleColumnCyclicMRF]="--l2:1e-6"

# Thermal phase change: the steamInjection tutorial without the injection
# (fvOptions) and the time-step table, with faceMomentum no, fixed deltaT
# 1e-3, upwind convection (limitedLinear switches on round-off in the
# uniform regions), a Gaussian steam cloud (alpha.steam 0.01 to 0.21) and
# smooth temperature variations around Tsat, so both evaporation and
# condensation occur.
c="$WORK/steamInjection"
rm -rf "$c"
cp -r "$TUT/multiphase/$APP/laminar/steamInjection" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/constant/fvOptions" "$c/system/deltaTvalues"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
fd -entry functions -remove "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry deltaT -set 1e-3 "$c/system/controlDict"
fd -entry endTime -set 0.03 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
fd -entry writeCompression -set off "$c/system/controlDict"
fd -entry PIMPLE/faceMomentum -set no "$c/system/fvSolution"
fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
fd -entry 'solvers/"(e|h).*"' -set "$tight" "$c/system/fvSolution"
sed -i 's/Gauss limitedLinearV 1;/Gauss upwind;/; s/Gauss limitedLinear 1;/Gauss upwind;/' "$c/system/fvSchemes"
python3 - "$c" <<'EOP'
import math, re, sys
c = sys.argv[1]
nx, ny = 25, 75  # blockMeshDict: 0.15 x 1 m, (25 75 1) cells
cs = [((i + 0.5) * 0.15 / nx, (j + 0.5) / ny) for j in range(ny) for i in range(nx)]
def setf(name, vals):
    f = c + "/0/" + name
    s = open(f).read()
    u = re.search(r"internalField\s+(uniform\s+[^;]+);", s).group(1)
    head, sep, tail = s.partition("boundaryField")
    s = head + sep + tail.replace("$internalField", u)
    body = "nonuniform List<scalar>\n%d\n(\n%s\n)" % (len(vals), "\n".join("%.17g" % v for v in vals))
    t = re.sub(r"internalField\s+uniform\s+[^;]+;", lambda m: "internalField   " + body + ";", s, count=1)
    assert t != s, name
    open(f, "w").write(t)
a = [0.01 + 0.2 * math.exp(-((x - 0.075) ** 2 + (y - 0.3) ** 2) / 0.01) for x, y in cs]
setf("alpha.steam", a)
setf("alpha.water", [1 - v for v in a])
setf("T.water", [371.5 + 3 * math.sin(9 * y + 20 * x) for x, y in cs])
setf("T.steam", [372.76 + 1.5 * math.cos(7 * y - 10 * x) for x, y in cs])
EOP
cases+=("steamInjection 0.03")
base[steamInjection]="alpha.steam p_rgh p U.steam U.water T.steam T.water phi.steam phi.water"
extra[steamInjection]="iDmdt.steamAndWater Tf.steamAndWater"
ctrl[steamInjection]='s/^\( *rho0  *\)959;/\1960;/'

# The same with faceMomentum yes, as the tutorial ships it (pUf: face
# momentum equations, face drag and virtual mass).
c2="$WORK/steamInjectionFace"
rm -rf "$c2"
cp -r "$c" "$c2"
fd -entry PIMPLE/faceMomentum -set yes "$c2/system/fvSolution"
cases+=("steamInjectionFace 0.03")
base[steamInjectionFace]=${base[steamInjection]}
extra[steamInjectionFace]=${extra[steamInjection]}
ctrl[steamInjectionFace]=${ctrl[steamInjection]}

# PIMPLE transonic yes (both phases compressible): the compressibility parts
# gain (alpha/rho)(div(phid, p_rgh) - Sp(div(phid), p_rgh)) inside
# correction(), relaxed as p_rgh; the pressure matrix is asymmetric.
for n in steamInjectionTransonic steamInjectionTransonicFace; do
    c2="$WORK/$n"
    rm -rf "$c2"
    cp -r "$c" "$c2"
    fd -entry PIMPLE/transonic -add yes "$c2/system/fvSolution"
    [ "$n" = steamInjectionTransonicFace ] && fd -entry PIMPLE/faceMomentum -set yes "$c2/system/fvSolution"
    for f in p_rgh p_rghFinal; do
        fd -entry "solvers/$f" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }' \
            "$c2/system/fvSolution"
    done
    for ph in steam water; do
        fd -entry "divSchemes/div(phid.$ph,p_rgh)" -add "Gauss upwind" "$c2/system/fvSchemes"
    done
    cases+=("$n 0.03")
    base[$n]=${base[steamInjection]}
    extra[$n]=${extra[steamInjection]}
    ctrl[$n]=${ctrl[steamInjection]}
done

# The tutorial's time-step table: the setTimeStep function object with a
# tableFile deltaT (system/deltaTvalues) and the tutorial's adjustable time
# step (maxCo 0.1) and write times. As v1912's setTimeStep acts once per
# time index and the solver's setInitialDeltaT already used index 0, the
# first step is the solver's (1.2 deltaT adjusted to the write time,
# 0.01/8), then 1e-3 from the table: writes at 0.01025 and 0.02025.
c2="$WORK/steamInjectionTableFile"
rm -rf "$c2"
cp -r "$c" "$c2"
cp "$TUT/multiphase/$APP/laminar/steamInjection/system/deltaTvalues" "$c2/system/"
fd -entry functions -add '{ timeStepping { type setTimeStep; libs ( utilityFunctionObjects ); enabled yes; deltaT tableFile; file "system/deltaTvalues"; } }' "$c2/system/controlDict"
fd -entry adjustTimeStep -set yes "$c2/system/controlDict"
fd -entry maxCo -set 0.1 "$c2/system/controlDict"
fd -entry endTime -set 0.02 "$c2/system/controlDict"
fd -entry writeControl -set adjustable "$c2/system/controlDict"
fd -entry writeInterval -set 0.01 "$c2/system/controlDict"
cases+=("steamInjectionTableFile 0.02025")
base[steamInjectionTableFile]=${base[steamInjection]}
extra[steamInjectionTableFile]=${extra[steamInjection]}
ctrl[steamInjectionTableFile]=${ctrl[steamInjection]}

# The tutorial's injection (fvOptions: semi-implicit mass, energy and the
# commented-out momentum source of the steam), started at 0 instead of 1 s,
# with faceMomentum no and yes.
for n in steamInjectionSource steamInjectionSourceFace; do
    c2="$WORK/$n"
    rm -rf "$c2"
    if [ "$n" = steamInjectionSource ]; then cp -r "$c" "$c2"; else cp -r "$WORK/steamInjectionFace" "$c2"; fi
    cp "$TUT/multiphase/$APP/laminar/steamInjection/constant/fvOptions" "$c2/constant/"
    chmod u+w "$c2/constant/fvOptions"
    python3 - "$c2/constant/fvOptions" <<'EOP'
import sys
p = sys.argv[1]
s = open(p).read()
t = s.replace("timeStart       1;", "timeStart       0;")
t = t.replace("/*\n    momentumSource1", "    momentumSource1").replace("    }\n*/\n", "    }\n")
assert t.count("timeStart       0;") == 1 and "/*" not in t.split("options", 1)[1], p
open(p, "w").write(t)
EOP
    cases+=("$n 0.03")
    base[$n]=${base[steamInjection]}
    extra[$n]=${extra[steamInjection]}
    ctrl[$n]=${ctrl[steamInjection]}
done

# steamInjection and steamInjectionSource with CrankNicolson 0.2 (thermal
# phase change adds no ddt terms of its own).
for n in steamInjection steamInjectionSource; do
    c2="$WORK/${n}CN"
    rm -rf "$c2"
    cp -r "$WORK/$n" "$c2"
    fd -entry ddtSchemes/default -set "CrankNicolson 0.2" "$c2/system/fvSchemes"
    cases+=("${n}CN 0.03")
    base[${n}CN]=${base[steamInjection]}
    extra[${n}CN]=${extra[steamInjection]}
    ctrl[${n}CN]=${ctrl[steamInjection]}
done

# The laminar injection tutorial (closed column, air injected through
# fvOptions point sources of mass, momentum and energy), the sources started
# at 0 instead of 0.1 s, linear convection and five steps of
# 1e-3 s (an energy source of 500 W in one cell heats the air there fast
# enough that both codes stop in the second step of the tutorial's 5e-3 s).
c="$WORK/injection"
columnCase "$c" 0.005 0.0025 laminar/injection
linearEnergy "$c"
sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/' "$c/system/fvSchemes"
sed -i 's/timeStart       0.1;/timeStart       0;/' "$c/constant/fvOptions"
grep -q "timeStart       0;" "$c/constant/fvOptions" || { echo "$c: fvOptions edit failed"; exit 1; }
fd -entry deltaT -set 0.001 "$c/system/controlDict"
cases+=("injection 0.005")

# Multi-component gas and interface-composition phase change, on the
# bubbleColumnEvaporating tutorial (gas: air and H2O, janaf/sutherland;
# water: eConst) with deltaT 0.0025, upwind convection, a seeded vapour
# fraction (0.005 to 0.035) and smooth temperature variations around 350 K:
#   bubbleColumnSpecies     as a basicTwoPhaseSystem (Ranz-Marshall heat
#                           transfer, no mass transfer): the vapour and air
#                           equations alone, 4 steps (without the mass
#                           transfer this flow is chaotic: OpenFOAM's own
#                           result moves by 2e-6 at step 8 when the water
#                           density changes in the 16th digit)
#   bubbleColumnEvaporating the tutorial's interfaceCompositionPhaseChange-
#                           TwoPhaseSystem: saturated H2O (Arden Buck) at
#                           the gas side, spherical/Frossling mass transfer,
#                           the Newton-corrected interface temperature;
#                           evaporation into the warm gas and condensation
#                           where the interface is colder, 12 steps
# evaporatingCase dst steps writeInterval basic(0|1)
evaporatingCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/laminar/bubbleColumnEvaporating" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && cp 0/alpha.gas.orig 0/alpha.gas && cp 0/alpha.liquid.orig 0/alpha.liquid &&
        blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry endTime -set "$(python3 -c "print($2*0.0025)")" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(e|h).*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"Yi.*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 5000; minIter 1; residualAlpha 1e-8; }' "$c/system/fvSolution"
    sed -i 's/Gauss limitedLinearV 1;/Gauss upwind;/; s/Gauss limitedLinear 1;/Gauss upwind;/' "$c/system/fvSchemes"
    python3 - "$c" "$4" <<'EOP'
import math, re, sys
c, basic = sys.argv[1], sys.argv[2] == "1"
if basic:
    f = c + "/constant/phaseProperties"
    s = open(f).read()
    s = s.replace("interfaceCompositionPhaseChangeTwoPhaseSystem", "basicTwoPhaseSystem")
    s = re.sub(r"\n    massTransfer\n    \{.*?\n    \}\n", "\n", s, flags=re.S)
    for k in ("interfaceComposition", "massTransfer\\.gas", "massTransfer\\.liquid", "heatTransfer\\.liquid"):
        s = re.sub(r"\n" + k + r"\n\(.*?\n\);", "\n", s, flags=re.S)
    t = re.sub(r"\nheatTransfer\.gas\n\(.*?\n\);",
               "\nheatTransfer\n(\n    (gas in liquid) { type RanzMarshall; residualAlpha 1e-4; }\n"
               "    (liquid in gas) { type RanzMarshall; residualAlpha 1e-4; }\n);", s, flags=re.S)
    assert t != s and "massTransfer" not in t and "interfaceComposition" not in t
    open(f, "w").write(t)
nx, ny = 25, 75  # blockMeshDict: 0.15 x 1 m, (25 75 1) cells
cs = [((i + 0.5) * 0.15 / nx, (j + 0.5) / ny) for j in range(ny) for i in range(nx)]
def setf(name, vals):
    f = c + "/0/" + name
    s = open(f).read()
    u = re.search(r"internalField\s+(uniform\s+[^;]+);", s).group(1)
    head, sep, tail = s.partition("boundaryField")
    s = head + sep + tail.replace("$internalField", u)
    body = "nonuniform List<scalar>\n%d\n(\n%s\n)" % (len(vals), "\n".join("%.17g" % v for v in vals))
    t = re.sub(r"internalField\s+uniform\s+[^;]+;", lambda m: "internalField   " + body + ";", s, count=1)
    assert t != s, name
    open(f, "w").write(t)
y = [0.02 + 0.015 * math.sin(8 * yy + 25 * x) for x, yy in cs]
setf("H2O.gas", y)
setf("air.gas", [1 - v for v in y])
setf("T.gas", [350 + 2 * math.cos(6 * yy - 12 * x) for x, yy in cs])
setf("T.liquid", [350 + 1.5 * math.sin(5 * yy + 15 * x) for x, yy in cs])
EOP
}
evapFields="alpha.gas p_rgh p U.gas U.liquid T.gas T.liquid phi.gas phi.liquid H2O.gas air.gas"

evaporatingCase "$WORK/bubbleColumnSpecies" 4 2 1
cases+=("bubbleColumnSpecies 0.01")
base[bubbleColumnSpecies]="$evapFields"
tfile[bubbleColumnSpecies]=constant/thermophysicalProperties.liquid

evaporatingCase "$WORK/bubbleColumnEvaporating" 12 4 0
cases+=("bubbleColumnEvaporating 0.03")
base[bubbleColumnEvaporating]="$evapFields"
extra[bubbleColumnEvaporating]="Tf.gasAndLiquid"
tfile[bubbleColumnEvaporating]=constant/thermophysicalProperties.liquid

# The same two with CrankNicolson 0.2 (with 0.5 OpenFOAM's species case
# diverges in its third step): fvm::ddt(alpha, rho, Yi) and the
# residual-alpha pair fvc::ddt(residualAlpha*rho, Yi) - fvm::ddt(...), which
# share one ddt0 field advanced by each, the fvm term first (the temporary
# density's old levels are itself). The order shows with the evaporation.
for n in bubbleColumnSpeciesCN bubbleColumnEvaporatingCN; do
    if [ $n = bubbleColumnSpeciesCN ]; then
        evaporatingCase "$WORK/$n" 4 2 1
        cases+=("$n 0.01")
    else
        evaporatingCase "$WORK/$n" 12 4 0
        cases+=("$n 0.03")
        extra[$n]="Tf.gasAndLiquid"
    fi
    fd -entry ddtSchemes/default -set "CrankNicolson 0.2" "$WORK/$n/system/fvSchemes"
    base[$n]="$evapFields"
    tfile[$n]=constant/thermophysicalProperties.liquid
done

# The bubbleColumnEvaporatingDissolving tutorial as it ships (multi-component
# const/eConst/perfectFluid liquid; saturated water vapour on the gas side,
# Henry air dissolution on the liquid side), upwind convection, 20 steps.
# The dissolved air is compared times the liquid fraction: in the pure gas
# (alpha.liquid ~ 1e-11) the liquid's mass fractions only follow round-off.
c="$WORK/bubbleColumnEvaporatingDissolving"
rm -rf "$c"
cp -r "$TUT/multiphase/$APP/laminar/bubbleColumnEvaporatingDissolving" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.*
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
fd -entry functions -remove "$c/system/controlDict"
fd -entry endTime -set 0.05 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
fd -entry writeCompression -set off "$c/system/controlDict"
fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
fd -entry 'solvers/"(e|h).*"' -set "$tight" "$c/system/fvSolution"
fd -entry 'solvers/"Yi.*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 5000; minIter 1; residualAlpha 1e-8; }' "$c/system/fvSolution"
sed -i 's/Gauss limitedLinearV 1;/Gauss upwind;/; s/Gauss limitedLinear 1;/Gauss upwind;/' "$c/system/fvSchemes"
cases+=("bubbleColumnEvaporatingDissolving 0.05")
base[bubbleColumnEvaporatingDissolving]="alpha.gas p_rgh p U.gas U.liquid T.gas T.liquid phi.gas phi.liquid water.gas air.gas water.liquid air.liquid*alpha.liquid"
extra[bubbleColumnEvaporatingDissolving]="Tf.gasAndLiquid"
tfile[bubbleColumnEvaporatingDissolving]=constant/thermophysicalProperties.liquid
# ... with Raoult instead of Henry on the liquid side (both phases rhoConst,
# the only thermo types v1912 builds Raoult's per-specie models for;
# tests/multiphase/raoult_variant.py).
c2="$WORK/bubbleColumnRaoult"
rm -rf "$c2"
cp -r "$c" "$c2"
python3 "$HERE/raoult_variant.py" "$c2"
cases+=("bubbleColumnRaoult 0.05")
base[bubbleColumnRaoult]="${base[bubbleColumnEvaporatingDissolving]}"
extra[bubbleColumnRaoult]="Tf.gasAndLiquid"
tfile[bubbleColumnRaoult]=constant/thermophysicalProperties.liquid
ctrl[bubbleColumnRaoult]='s/^\( *rho  *\)1027;/\11028;/'
# ... with nonRandomTwoLiquid (water and a trace specie N2) on the gas side
# (tests/multiphase/nrtl_variant.py).
c2="$WORK/bubbleColumnNRTL"
rm -rf "$c2"
cp -r "$c" "$c2"
python3 "$HERE/nrtl_variant.py" "$c2"
cases+=("bubbleColumnNRTL 0.05")
base[bubbleColumnNRTL]="${base[bubbleColumnEvaporatingDissolving]} N2.gas N2.liquid*alpha.liquid"
extra[bubbleColumnNRTL]="Tf.gasAndLiquid"
tfile[bubbleColumnNRTL]=constant/thermophysicalProperties.liquid

# Reacting gas phase: the RAS bubbleColumnEvaporatingReacting tutorial
# (reactingPhaseModel gas with the reversible water-gas shift, fractional
# orders, EulerImplicit chemistry and PaSR, kEpsilon gas, saturated water
# evaporation into the gas), upwind convection, 10 steps of its 1e-3 s;
# bubbleColumnEvaporatingReactingLaminar uses the laminar combustion model
# (5 steps).
reactingCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/RAS/bubbleColumnEvaporatingReacting" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && cp 0/alpha.gas.orig 0/alpha.gas && cp 0/alpha.liquid.orig 0/alpha.liquid &&
        blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry endTime -set "$(python3 -c "print($2*0.001)")" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(e|h).*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(k|epsilon).*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"Yi.*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 5000; minIter 1; residualAlpha 1e-8; }' "$c/system/fvSolution"
    sed -i 's/Gauss limitedLinearV 1;/Gauss upwind;/; s/Gauss limitedLinear 1;/Gauss upwind;/' "$c/system/fvSchemes"
}
reactFields="alpha.gas p_rgh p U.gas U.liquid T.gas T.liquid phi.gas phi.liquid CO.gas CO2.gas H2.gas H2O.gas AIR.gas"
reactingCase "$WORK/bubbleColumnEvaporatingReacting" 10 5
cases+=("bubbleColumnEvaporatingReacting 0.01")
base[bubbleColumnEvaporatingReacting]="$reactFields"
extra[bubbleColumnEvaporatingReacting]="k.gas epsilon.gas PaSR<rhoReactionThermo>:kappa.gas"
tfile[bubbleColumnEvaporatingReacting]=constant/thermophysicalProperties.liquid
c="$WORK/bubbleColumnEvaporatingReactingLaminar"
reactingCase "$c" 5 1
fd -entry combustionModel -set laminar "$c/constant/combustionProperties.gas"
fd -entry PaSRCoeffs -remove "$c/constant/combustionProperties.gas"
cases+=("bubbleColumnEvaporatingReactingLaminar 0.005")
base[bubbleColumnEvaporatingReactingLaminar]="$reactFields"
tfile[bubbleColumnEvaporatingReactingLaminar]=constant/thermophysicalProperties.liquid
# The same with the EDC combustion model (the gas's kEpsilon k and epsilon;
# the chemistry integrates over the fine-structure residence time): v2005
# and v2016 (Damkoehler and turbulence Reynolds number coefficients), 5 steps.
for v in v2005 v2016; do
    n=bubbleColumnEvaporatingReactingEDC${v#v}
    c="$WORK/$n"
    reactingCase "$c" 5 1
    fd -entry combustionModel -set EDC "$c/constant/combustionProperties.gas"
    fd -entry PaSRCoeffs -remove "$c/constant/combustionProperties.gas"
    fd -entry EDCCoeffs -set "{ version $v; }" "$c/constant/combustionProperties.gas"
    cases+=("$n 0.005")
    base[$n]="$reactFields"
    extra[$n]="EDC<rhoReactionThermo>:kappa.gas"
    tfile[$n]=constant/thermophysicalProperties.liquid
done

# Population balance: the bubbleColumnPolydisperse tutorial
# (populationBalanceTwoPhaseSystem, 22 air size groups, CoulaloglouTavlarides
# coalescence with the mixtureKEpsilon water epsilon, exponential breakup
# into uniformBinary daughters, densityChange drift), 10 steps of 1e-3 s
# with linear convection except the size groups' multivariate upwind
# (OpenFOAM's multivariate schemes have no linear, and the tutorial's
# multivariate limitedLinear depends on the last bits of the groups that
# are equal across a face: their limiter takes the sign of a round-off
# gradient, which moves the small groups by 1e-6 within one step):
#   bubbleColumnPolydisperse          the tutorial's bubbles controls, with sizeDistribution tables
#                                     (one iteration, final outer only)
#   bubbleColumnPolydisperseRenorm    two iterations every outer corrector,
#                                     sources every second iteration,
#                                     renormalized groups, 6 steps
#   bubbleColumnPolydisperseFace      faceMomentum yes, 5 steps
#   bubbleColumnPolydisperseModels    the other coalescence and breakup
#                                     models and daughter distribution,
#                                     5 steps (polydisperse_variant.py)
#   bubbleColumnPolydisperseBinary    binary breakup models, 5 steps
#   bubbleColumnPolydisperseDrift     constant drift and nucleation from an
#                                     air mass source, 5 steps
# polydisperseCase dst nSteps
polydisperseCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/RAS/bubbleColumnPolydisperse" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && cp 0/alpha.air.orig 0/alpha.air && blockMesh > log.blockMesh 2>&1 &&
        of topoSet > log.topoSet 2>&1 && of setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry deltaT -set 1e-3 "$c/system/controlDict"
    fd -entry endTime -set "$(python3 -c "print($2*0.001)")" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"e.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(k|epsilon|Theta).*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"f.*"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
    sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/; s/Gauss limitedLinear 1;/Gauss linear;/' "$c/system/fvSchemes"
    python3 -c 'import sys; f=sys.argv[1]; s=open(f).read(); o="\"div\\(alphaRhoPhi.*,(h|e|f).*\\)\"  Gauss linear;"; assert o in s, o; s=s.replace(o, "\"div\\(alphaRhoPhi.*,(h|e).*\\)\"  Gauss linear;\n    \"div\\(alphaRhoPhi.*,f\\)\" Gauss upwind;"); open(f,"w").write(s)' "$c/system/fvSchemes"
}
pbFields="d.air $(for i in $(seq 0 21); do printf 'f%d.air.bubbles ' "$i"; done)k.water epsilon.water km epsilonm"
polydisperseCase "$WORK/bubbleColumnPolydisperse" 10
cases+=("bubbleColumnPolydisperse 0.01")
extra[bubbleColumnPolydisperse]="$pbFields"
# The tutorial's sizeDistribution function object (number density over
# diameter in its cellZone, written every 5 ms here) and the other function
# and abscissa types, normalised or not, over all cells; the tables are
# compared with OpenFOAM's (rows within 1e-8).
cat >> "$WORK/bubbleColumnPolydisperse/system/controlDict" <<'EOF2'
functions
{
    numberDensity.diameter.bubbles
    {
        type sizeDistribution; libs (reactingEulerFoamFunctionObjects);
        writeControl runTime; writeInterval 0.005; log true;
        functionType numberDensity; abszissaType diameter;
        selectionMode cellZone; cellZone zone; populationBalance bubbles;
    }
    volumeDensity.volume
    {
        type sizeDistribution; libs (reactingEulerFoamFunctionObjects);
        functionType volumeDensity; abszissaType volume; normalize true;
        selectionMode all; populationBalance bubbles;
    }
    numberConcentration
    {
        type sizeDistribution; libs (reactingEulerFoamFunctionObjects);
        functionType numberConcentration; abszissaType diameter; normalize true;
        selectionMode all; populationBalance bubbles;
    }
    moments.diameter
    {
        type sizeDistribution; libs (reactingEulerFoamFunctionObjects);
        functionType moments; abszissaType diameter; momentOrder 3;
        selectionMode cellZone; cellZone zone; populationBalance bubbles;
    }
    moments.volume
    {
        type sizeDistribution; libs (reactingEulerFoamFunctionObjects);
        functionType moments; abszissaType volume; momentOrder 2;
        selectionMode all; populationBalance bubbles;
    }
}
EOF2
fo[bubbleColumnPolydisperse]=1
c="$WORK/bubbleColumnPolydisperseRenorm"
polydisperseCase "$c" 6
fd -entry solvers/bubbles -set '{ nCorr 2; tolerance 1e-30; renormalize true; solveOnFinalIterOnly false; sourceUpdateInterval 2; }' "$c/system/fvSolution"
cases+=("bubbleColumnPolydisperseRenorm 0.006")
extra[bubbleColumnPolydisperseRenorm]="$pbFields"
c="$WORK/bubbleColumnPolydisperseFace"
polydisperseCase "$c" 5
fd -entry PIMPLE/faceMomentum -add yes "$c/system/fvSolution"
cases+=("bubbleColumnPolydisperseFace 0.005")
extra[bubbleColumnPolydisperseFace]="$pbFields"
for v in Models Binary Drift; do
    c="$WORK/bubbleColumnPolydisperse$v"
    polydisperseCase "$c" 5
    python3 "$HERE/polydisperse_variant.py" "$(echo "$v" | tr '[:upper:]' '[:lower:]')" "$c"
    cases+=("bubbleColumnPolydisperse$v 0.005")
    extra[bubbleColumnPolydisperse$v]="$pbFields"
done

# Granular phases: the fluidisedBed tutorials (particles in air,
# GidaspowErgunWenYu drag, Ranz-Marshall heat transfer, implicit phase
# pressure), 5 steps, with faceMomentum no and yes (as they ship):
#   fluidisedBed     laminar air, phasePressure particles, virtual mass
#   fluidisedBedRAS  kEpsilon air, kineticTheory particles (Theta equation,
#                    Gidaspow viscosity, JohnsonJackson friction); its
#                    energy convection is linear like the laminar
#                    tutorial's (limitedLinear on the uniform energy above
#                    the bed depends on the last bit of each value)
# The RAS bed's friction stress amplifies round-off (OpenFOAM's own
# frictional viscosity moves by 7e-8 of its maximum at step 5 when the p_rgh
# tolerance changes), so the RAS cases are held to 1e-6.
# fluidisedBedCase dst tutorial
fluidisedBedCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/$2" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && for f in 0/*.orig; do cp "$f" "${f%.orig}"; done && blockMesh > log.blockMesh 2>&1 &&
        of setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry endTime -set 0.001 "$c/system/controlDict"
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set 0.0005 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry PIMPLE/faceMomentum -set no "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.*"/tolerance' -set 1e-13 "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.*"/maxIter' -set 5000 "$c/system/fvSolution"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(h|e).*"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }' "$c/system/fvSolution"
    fd -entry 'solvers/"Theta.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(k|epsilon).*"' -set "$tight" "$c/system/fvSolution"
    sed -i 's/^\( *"div\\(alpha\(Rho\)\?Phi\.\*,\((h|e)\.\*\|K\.\*\|p\)\\)" *\)Gauss limitedLinear 1;/\1Gauss linear;/' "$c/system/fvSchemes"
    [ "$(grep -cE '"div\\\(alpha(Rho)?Phi\.\*,(\(h\|e\)\.\*|K\.\*|p)\\\)" +Gauss linear;' "$c/system/fvSchemes")" = 3 ] ||
        { echo "$c: energy scheme edit failed"; exit 1; }
}
bedFields="alpha.particles p_rgh p U.air U.particles T.air T.particles phi.air phi.particles"
bedUp='s/^\( *rho  *\)2500;/\12502.5;/'
for n in fluidisedBed fluidisedBedRAS; do
    if [ $n = fluidisedBed ]; then tut=laminar/fluidisedBed; else tut=RAS/fluidisedBed; fi
    fluidisedBedCase "$WORK/$n" $tut
    rm -rf "$WORK/${n}Face"
    cp -r "$WORK/$n" "$WORK/${n}Face"
    fd -entry PIMPLE/faceMomentum -set yes "$WORK/${n}Face/system/fvSolution"
    for m in $n ${n}Face; do
        cases+=("$m 0.001")
        [ $n = fluidisedBed ] || gate[$m]=1e-6
        base[$m]=$bedFields
        ctrl[$m]=$bedUp
        tfile[$m]=constant/thermophysicalProperties.particles
        [ $n = fluidisedBed ] || extra[$m]="Theta.particles k.air epsilon.air nut.air alphat.air nut.particles"
    done
done
# The RAS bed with the other kineticTheory submodels (HrenyaSinclair
# viscosity and conductivity, LunSavage radial distribution,
# JohnsonJacksonSchaeffer friction), faceMomentum no.
c="$WORK/fluidisedBedRASHrenyaSinclair"
rm -rf "$c"
cp -r "$WORK/fluidisedBedRAS" "$c"
kt=RAS/kineticTheoryCoeffs
tp="$c/constant/turbulenceProperties.particles"
fd -entry $kt/viscosityModel -set HrenyaSinclair "$tp"
fd -entry $kt/conductivityModel -set HrenyaSinclair "$tp"
fd -entry $kt/radialModel -set LunSavage "$tp"
fd -entry $kt/frictionalStressModel -set JohnsonJacksonSchaeffer "$tp"
fd -entry $kt/HrenyaSinclairCoeffs -set '{ L 0.001; }' "$tp"
fd -entry $kt/JohnsonJacksonSchaefferCoeffs -set '{ Fr 0.05; eta 2; p 5; phi 28.5; alphaDeltaMin 0.05; }' "$tp"
fd -entry $kt/JohnsonJacksonCoeffs -remove "$tp"
m=fluidisedBedRASHrenyaSinclair
cases+=("$m 0.001")
gate[$m]=1e-6
base[$m]=$bedFields
ctrl[$m]=$bedUp
tfile[$m]=constant/thermophysicalProperties.particles
extra[$m]=${extra[fluidisedBedRAS]}

# Kinetic theory with Johnson-Jackson walls: the RAS LBend tutorial (solids
# entering a bend, faceMomentum, Syamlal viscosity and conductivity,
# SyamlalRogersOBrien granular pressure, CarnahanStarling radial
# distribution, Schaeffer friction, JohnsonJacksonParticleSlip and
# JohnsonJacksonParticleTheta walls, prghTotalPressure outlet):
#   LBend             tutorial start (no solids yet), 5 steps of 1e-4 s
#   LBendSeeded       solids fraction 0.1-0.3 and granular temperature
#                     seeded (tests/multiphase/lbend_seed.py), wall2 with
#                     restitutionCoefficient 1, 4 steps of 1e-5 s
#   LBendSeededPU     the same with faceMomentum no, 3 steps
#   LBendFriction     solids fraction 0.2-0.51 (Schaeffer friction acts),
#                     3 steps of 1e-6 s
# v1912's partialSlip constructor leaves refValue uninitialised and
# JohnsonJacksonParticleSlip evaluates with it (valueFraction times
# garbage), so OpenFOAM's result depends on the heap: its runs preload a
# zero-filling operator new. The energy solves take a fixed 10 sweeps (the
# codes normalise the residual of the uniform temperatures differently), and
# the settings neither code reads are removed (-strict).
LBEND_PRELOAD=""
mkdir -p "$WORK/shim"
printf '%s\n' '#include <cstdlib>' '#include <new>' \
    'void* operator new(std::size_t n) { void* p = std::calloc(n ? n : 1, 1); if (!p) throw std::bad_alloc(); return p; }' \
    'void* operator new[](std::size_t n) { return ::operator new(n); }' \
    'void operator delete(void* p) noexcept { std::free(p); }' \
    'void operator delete[](void* p) noexcept { std::free(p); }' \
    'void operator delete(void* p, std::size_t) noexcept { std::free(p); }' \
    'void operator delete[](void* p, std::size_t) noexcept { std::free(p); }' > "$WORK/shim/zeronew.cpp"
c++ -shared -fPIC -O2 -o "$WORK/shim/libzeronew.so" "$WORK/shim/zeronew.cpp"
LBEND_PRELOAD="$WORK/shim/libzeronew.so"
# lbendCase dst steps deltaT
lbendCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/RAS/LBend" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    fd -entry writeCompression -set off "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry deltaT -set "$3" "$c/system/controlDict"
    fd -entry endTime -set "$(python3 -c "print($2*$3)")" "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    local k
    for k in $(foamDictionary -keywords -entry solvers "$c/system/fvSolution" | grep -v 'p_rgh\|alpha\|(h|e)'); do
        fd -entry "solvers/$k" -set "$tight" "$c/system/fvSolution"
    done
    fd -entry 'solvers/"(h|e).*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-30; relTol 0; maxIter 10; minIter 1; }' "$c/system/fvSolution"
    # Entries neither code reads.
    for k in muF sigma; do
        fd -entry "boundaryField/wall.*/$k" -remove "$c/0/U.solids"
        fd -entry "boundaryField/wall.*/$k" -remove "$c/0/Theta.solids"
    done
    fd -entry 'boundaryField/wall.*/restitutionCoefficient' -remove "$c/0/U.solids"
    fd -entry blending/default/residualAlpha -remove "$(pp "$c")"
    fd -entry mixture/equationOfState -remove "$c/constant/thermophysicalProperties.gas"
}
lbendFields="alpha.solids p_rgh p U.gas U.solids T.gas T.solids phi.gas phi.solids"
lbendUp='s/^\( *rho  *\)2480;/\12482.48;/'
lbendCase "$WORK/LBend" 5 1e-4
cases+=("LBend 0.0005")
lbendCase "$WORK/LBendSeeded" 4 1e-5
python3 "$HERE/lbend_seed.py" "$WORK/LBendSeeded" 0.1 0.1 wall2
cases+=("LBendSeeded 4e-05")
lbendCase "$WORK/LBendSeededPU" 3 1e-5
python3 "$HERE/lbend_seed.py" "$WORK/LBendSeededPU" 0.1 0.1 wall2
fd -entry PIMPLE/faceMomentum -set no "$WORK/LBendSeededPU/system/fvSolution"
cases+=("LBendSeededPU 3e-05")
lbendCase "$WORK/LBendFriction" 3 1e-6
python3 "$HERE/lbend_seed.py" "$WORK/LBendFriction" 0.2 0.155
cases+=("LBendFriction 3e-06")
for m in LBend LBendSeeded LBendSeededPU LBendFriction; do
    base[$m]=$lbendFields
    extra[$m]="Theta.solids nut.solids k.gas epsilon.gas nut.gas alphat.gas"
    ctrl[$m]=$lbendUp
    tfile[$m]=constant/thermophysicalProperties.solids
    ofpre[$m]=$LBEND_PRELOAD
done

# faceMomentum yes variants of the interfacial-force cases (face lift, wall
# lubrication with the swapped pair orientation, wall-damped lift, face
# turbulent dispersion, MRF zones).
for n in bubbleColumnLiftSwapped bubbleColumnWallDamped bubbleColumnDispersionSwapped bubbleColumnMRF; do
    for e in "${cases[@]}"; do
        read -r name tEnd <<<"$e"
        [ "$name" = "$n" ] || continue
        rm -rf "$WORK/${n}Face"
        cp -r "$WORK/$n" "$WORK/${n}Face"
        fd -entry PIMPLE/faceMomentum -set yes "$WORK/${n}Face/system/fvSolution"
        cases+=("${n}Face $tEnd")
        [ -z "${base[$n]:-}" ] || base[${n}Face]=${base[$n]}
        [ -z "${extra[$n]:-}" ] || extra[${n}Face]=${extra[$n]}
        [ -z "${ctrl[$n]:-}" ] || ctrl[${n}Face]=${ctrl[$n]}
        [ -z "${gate[$n]:-}" ] || gate[${n}Face]=${gate[$n]}
        [ -z "${tfile[$n]:-}" ] || tfile[${n}Face]=${tfile[$n]}
    done
done

# Wall boiling: the RAS wallBoiling tutorial (steam and water, mapped
# inlet, faceMomentum, LaheyKEpsilon water and continuousGasKEpsilon steam,
# Burns turbulent dispersion, two-resistance heat transfer with a
# saturation temperature table, alphatPhaseChangeJayatilleke on the
# adiabatic wall and alphatWallBoiling (RPI partitioning) with
# fixedMultiPhaseHeatFlux on the heated one) with the heat flux of its second
# stage (q 1e5) from time 0, 50 steps of 1e-4 s. The tutorial starts with no
# steam, where OpenFOAM's own steam energy equation does not converge
# (smoothSolver at maxIter): the steam fraction is seeded to 0.01. The
# energy solves take a fixed 40 sweeps (the codes normalise the residual of
# the nearly uniform water energy differently), convection is linear
# (limitedLinear switches on round-off in the uniform fields), and the
# settings neither code reads are removed (-strict).
# wallBoilingCase name tutorial heated-walls q extra-fields [endTime (0.005)]
wallBoilingCase() {
    local c="$WORK/$1" w dm te=${6:-0.005}
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/RAS/$2" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry endTime -set "$te" "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry deltaT -set 1e-4 "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 10 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry solvers/p_rgh -set "${tightPCG/1e-13/1e-12}" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "${tightPCG/1e-13/1e-12}" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(k|epsilon|Theta).*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(e|h).*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-30; relTol 0; maxIter 40; minIter 1; }' "$c/system/fvSolution"
    sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/; s/Gauss limitedLinear 1;/Gauss linear;/' "$c/system/fvSchemes"
    for w in $3; do
        fd -entry "boundaryField/$w/q" -set "uniform $4" "$c/0/T.liquid"
        fd -entry "boundaryField/$w/phase" -remove "$c/0/T.liquid"
    done
    if [ -f "$c/0/kappai.gas" ]; then fd -entry 'solvers/"kappai.gas.*"' -set "$tight" "$c/system/fvSolution"; fi
    sed -i 's/^\( *"div\\(phi\.\*,kappai\.\*\\)" *\)Gauss vanLeer;/\1Gauss linear;/' "$c/system/fvSchemes"
    dm=$(foamDictionary -entry gas/diameterModel -value "$(pp "$c")")
    for w in constant isothermal; do
        if [ "$dm" != "$w" ] && foamDictionary -entry "gas/${w}Coeffs" "$(pp "$c")" > /dev/null 2>&1; then
            fd -entry "gas/${w}Coeffs" -remove "$(pp "$c")"
        fi
    done
    if [ "$(foamDictionary -entry thermoType/equationOfState -value "$c/constant/thermophysicalProperties.gas")" = perfectGas ]; then
        fd -entry mixture/equationOfState -remove "$c/constant/thermophysicalProperties.gas"
    fi
    fd -entry mixture/equationOfState/R -remove "$c/constant/thermophysicalProperties.liquid"
    fd -entry mixture/equationOfState/rho0 -remove "$c/constant/thermophysicalProperties.liquid"
    # phaseFraction partitioning reads no alphaCrit (wallBoiling1D has one).
    sed -i '/type *phaseFraction;/{n;/alphaCrit/d}' "$c"/0/alphat.*
    fd -entry internalField -set 'uniform 0.01' "$c/0/alpha.gas"
    fd -entry boundaryField/inlet/value -set 'uniform 0.01' "$c/0/alpha.gas"
    fd -entry internalField -set 'uniform 0.99' "$c/0/alpha.liquid"
    fd -entry boundaryField/inlet/value -set 'uniform 0.99' "$c/0/alpha.liquid"
    cases+=("$1 $te")
    base[$1]="alpha.gas p_rgh p U.gas U.liquid T.gas T.liquid phi.gas phi.liquid"
    extra[$1]="$5 iDmdt.gasAndLiquid wDmdt.gasAndLiquid wMDotL.gasAndLiquid Tf.gasAndLiquid"
    ctrl[$1]='s/^\( *rho  *\)959;/\1960;/'
    tfile[$1]=constant/thermophysicalProperties.liquid
}
wallBoilingCase wallBoiling wallBoiling wall2 1e5 \
    "k.gas k.liquid epsilon.gas epsilon.liquid nut.gas nut.liquid alphat.gas alphat.liquid"
# The 1D tutorial: both walls heated (q 5e5, its second stage), laminar
# steam and kEpsilon water, no turbulent dispersion.
wallBoilingCase wallBoiling1D wallBoiling1D "wall1 wall2" 5e5 "k.liquid epsilon.liquid nut.liquid alphat.liquid"
# ... with the steam's diameter from the water's subcooling (linearTsub:
# d1 0.1 mm at Tsub -10 K, d2 1 mm at Tsub 0, the water starts at -5 K).
wallBoilingCase wallBoiling1DLinearTsub wallBoiling1D "wall1 wall2" 5e5 "k.liquid epsilon.liquid nut.liquid alphat.liquid d.gas"
fd -entry gas/diameterModel -set linearTsub "$(pp "$WORK/wallBoiling1DLinearTsub")"
fd -entry gas/constantCoeffs -remove "$(pp "$WORK/wallBoiling1DLinearTsub")"
fd -entry gas/linearTsubCoeffs -set '{ liquidPhase liquid; d1 1e-4; Tsub1 -10; d2 1e-3; Tsub2 0; }' "$(pp "$WORK/wallBoiling1DLinearTsub")"
# ... with the KocamustafaogullariIshii departure diameter (contact angle
# 45 degrees; the tutorial has no surface tension, so the pair gets 0.07 N/m).
wallBoilingCase wallBoiling1DKI wallBoiling1D "wall1 wall2" 5e5 "k.liquid epsilon.liquid nut.liquid alphat.liquid"
fd -entry surfaceTension -set '( (gas and liquid) { type constant; sigma 0.07; } )' "$(pp "$WORK/wallBoiling1DKI")"
sed -i 's/type  *TolubinskiKostanchuk;/type KocamustafaogullariIshii; phi 45;/' "$WORK/wallBoiling1DKI/0/alphat.liquid"
[ "$(grep -c KocamustafaogullariIshii "$WORK/wallBoiling1DKI/0/alphat.liquid")" = 2 ] ||
    { echo "wallBoiling1DKI: departure model edit failed"; exit 1; }
# ... with a polynomial saturation temperature, Tsat = 372.9899 + 1e-7 p +
# 1e-14 p^2 (373 K at 1e5 Pa; a steeper Tsat(p) makes v1912's own run
# diverge within ten steps)
wallBoilingCase wallBoiling1DPolynomialTsat wallBoiling1D "wall1 wall2" 5e5 "k.liquid epsilon.liquid nut.liquid alphat.liquid"
fd -entry saturationModel -set '{ type polynomial; C<8> (372.9899 1e-7 1e-14 0 0 0 0 0); }' "$(pp "$WORK/wallBoiling1DPolynomialTsat")"
# Polydisperse wall boiling (thermalPhaseChangePopulationBalanceTwoPhaseSystem):
# wallBoiling1D with the steam as a velocityGroup of ten size groups that
# grow and shrink with the interfacial phase change (phaseChange drift) and
# are born at the departure diameters of the boiling walls (wallBoiling
# nucleation); tests/multiphase/wallboiling_polydisperse.py. The ...NW
# variant weights the drift by number.
wbpFields="k.liquid epsilon.liquid nut.liquid alphat.liquid d.gas $(for i in $(seq 0 9); do printf 'f%d.gas.bubbles ' "$i"; done)"
wallBoilingCase wallBoiling1DPolydisperse wallBoiling1D "wall1 wall2" 5e5 "$wbpFields"
python3 "$HERE/wallboiling_polydisperse.py" "$WORK/wallBoiling1DPolydisperse"
wallBoilingCase wallBoiling1DPolydisperseNW wallBoiling1D "wall1 wall2" 5e5 "$wbpFields"
python3 "$HERE/wallboiling_polydisperse.py" "$WORK/wallBoiling1DPolydisperseNW" numberWeighted
# wallBoiling with the steam's diameter from IATE: wake entrainment and
# random coalescence, turbulent break-up, the interfacial phase change and
# the wall boiling departure diameters as kappai sources. At this fixed
# time step the interfacial evaporation into the small bubbles makes the
# run itself unstable after 0.0024 s (in both codes): 0.002 s.
wallBoilingCase wallBoilingIATE wallBoilingIATE wall2 1e5 \
    "k.gas k.liquid epsilon.gas epsilon.liquid nut.gas nut.liquid alphat.gas alphat.liquid kappai.gas d.gas" 0.002
# wallBoiling with kOmegaSST in both phases: the mapped omega inlet samples
# the wall cells before the omegaWallFunction patches set them, as v1912
# updates the omega patches in order (without that the fields part at
# 5e-4 within 20 steps). 20 steps, held to 1e-6: the steam's k still moves
# by ~6e-8 in the two inlet corner cells from the second step.
wallBoilingCase wallBoilingKOmegaSST wallBoiling wall2 1e5 \
    "k.gas k.liquid omega.gas omega.liquid nut.gas nut.liquid alphat.gas alphat.liquid" 0.002
python3 "$HERE/euler_turbulence_variant.py" kOmegaSST "$WORK/wallBoilingKOmegaSST"
gate[wallBoilingKOmegaSST]=1e-6

# Local time stepping with the other models: copies of generated cases with
# ddt localEuler, three pseudo-steps (LBend two) at a maxCo that keeps the
# pseudo-steps near the cases' own deltaT (larger ones only raise the
# round-off growth both codes share):
#   bubbleColumnIATELTS             IATE (kappai's ddt)
#   bubbleColumnEvaporatingLTS      species and interface-composition
#                                   phase change
#   bubbleColumnPolydisperseLTS     population balance, mixtureKEpsilon
#   fluidisedBedLTS                 phasePressure, implicitPhasePressure
#   LBendLTS                        kineticTheory, Johnson-Jackson walls,
#                                   faceMomentum
#   bubbleColumnReactingLTS         laminar chemistry in the gas, each cell
#                                   integrated over min(1/rDeltaT,
#                                   maxIntegrationTime 1e-4)
ltsVariant() {  # source new steps maxCo
    local c="$WORK/$2"
    rm -rf "$c"
    mkdir -p "$c"
    cp -r "$WORK/$1"/{0,constant,system} "$c"/
    sed -i 's/^\( *default  *\)Euler;/\1localEuler;/' "$c/system/fvSchemes"
    grep -q localEuler "$c/system/fvSchemes" || { echo "$c: localEuler edit failed"; exit 1; }
    fd -entry deltaT -set 1 "$c/system/controlDict"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry PIMPLE/maxCo -add "$4" "$c/system/fvSolution"
    cases+=("$2 $3")
    gate[$2]=${gate[$1]:-}
    [ -n "${gate[$2]}" ] || unset 'gate[$2]'
    for a in extra base ctrl tfile ofpre; do
        local -n arr=$a
        if [ -n "${arr[$1]+x}" ]; then arr[$2]=${arr[$1]}; fi
    done
}
ltsVariant bubbleColumnIATE bubbleColumnIATELTS 3 0.04
ltsVariant bubbleColumnEvaporating bubbleColumnEvaporatingLTS 3 0.04
ltsVariant bubbleColumnPolydisperse bubbleColumnPolydisperseLTS 3 0.04
ltsVariant fluidisedBed fluidisedBedLTS 3 0.005
ltsVariant LBend LBendLTS 2 0.002
ltsVariant bubbleColumnEvaporatingReactingLaminar bubbleColumnReactingLTS 3 0.04
sed -i 's/^combustionModel laminar;/combustionModel laminar;\nlaminarCoeffs { maxIntegrationTime 1e-4; }/' \
    "$WORK/bubbleColumnReactingLTS/constant/combustionProperties.gas"
grep -q maxIntegrationTime "$WORK/bubbleColumnReactingLTS/constant/combustionProperties.gas" ||
    { echo "bubbleColumnReactingLTS: combustionProperties edit failed"; exit 1; }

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
    fields="${base[$name]:-$baseFields} ${extra[$name]:-}"
    opt=""
    if [[ $g == --l2:* ]]; then opt=--l2; g=${g#--l2:}; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && OFPRE=${ofpre[$name]:-} of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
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
    # Function-object tables (postProcessing) against OpenFOAM's.
    if [ -n "${fo[$name]:-}" ]; then
        python3 "$HERE/../functionObjects/compare_postprocessing.py" "$v" "$c" 1e-8 || fail=1
    fi
    # Must-fail control: water density x 1.001 (steamInjection: 959 -> 960).
    wf=${tfile[$name]:-$water}
    sed -i "${ctrl[$name]:-$waterUp}" "${v}_control/$wf"
    if cmp -s "${v}_control/$wf" "$c/$wf"; then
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

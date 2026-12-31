#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the Euler-Euler two-phase solver: VelaCFD (`vela`,
# twoPhaseEulerFoam cases) against a real OpenFOAM twoPhaseEulerFoam on the
# laminar bubbleColumn tutorial (air injected into a water column; 2D,
# 1875 cells; isothermal air bubbles and constant-diameter water droplets,
# SchillerNaumann + segregated drag, virtual mass and Ranz-Marshall heat
# transfer, all blended linearly), 0.1 s:
#   bubbleColumn            tutorial settings (3 outer correctors, 2 alpha
#                           sub-cycles)
#   bubbleColumnLinear      as bubbleColumn with linear convection of e, K
#                           and the pressure work
#   bubbleColumnEnthalpy    as bubbleColumnLinear with h phases (dpdt)
#   bubbleColumnTransonic   as bubbleColumnLinear with PIMPLE transonic yes
#   bubbleColumnLimitT      as bubbleColumnLinear with phase limitTemperature options
#   bubbleColumnAdjustable  as bubbleColumnLinear with maxCo 0.1 (the
#                           relative-velocity Courant number included): the
#                           deltaT sequence must be identical
#   bubbleColumnCN          as bubbleColumnLinear with the CrankNicolson
#                           0.5 ddt scheme, to 0.05 s
#   bubbleColumnSimple      one outer corrector, no alpha sub-cycles, two
#                           pressure correctors, constant air bubble
#                           diameter, no virtual mass and no segregated drag,
#                           to 0.03 s: with a single outer corrector the
#                           flow amplifies round-off, and OpenFOAM's own
#                           result moves by 5e-5 at 0.1 s when the water
#                           density changes by one unit in the last place
# and further variants for cyclic side walls, MRF, fvOptions, phase turbulence, IATE, fluidised
# beds and the lift, wall-lubrication and turbulent-dispersion forces (see
# each case below).
# The linear solvers are converged to 1e-13 so that the comparison checks
# the discretisation and the algorithm rather than solver iteration paths.
#
# Gates: every written time of the linear-energy cases must agree within
# 1e-7 of each field's largest reference value (alpha.air, p_rgh, p, U.air,
# U.water, T.air, T.water, phi.air, phi.water, dgdt). The air is light and
# the pressure 1e5 Pa, so the round-off of the pressure solution (1e-14)
# reaches the air velocity as about 1e-10 per step. In the tutorial case the
# air's energy starts uniform, and limitedLinear's limiter on a uniform field
# depends on the last bit of each value: OpenFOAM's own result moves by
# 1e-4 K from cell to cell there. That case is held to 1e-4 in the L2 norm.
# VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with the water density
# (rho0) raised by 0.1% in the VelaCFD copy, and that comparison must FAIL.
# A determinism gate runs bubbleColumn twice with binary output and requires
# identical bytes; its control changes that density by one unit in the last
# place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/two_phase_euler_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: two_phase_euler_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v twoPhaseEulerFoam >/dev/null || { echo "OpenFOAM is not sourced (twoPhaseEulerFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/twoPhaseEulerFoam/laminar/bubbleColumn" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v twoPhaseEulerFoam), tutorials: $TUT, work dir: $WORK"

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
water() { echo "$1/constant/thermophysicalProperties.water"; }

# columnCase dst endTime [tutorial]
columnCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/twoPhaseEulerFoam/laminar/${3:-bubbleColumn}" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && cp 0/alpha.air.orig 0/alpha.air && blockMesh > log.blockMesh 2>&1 &&
        of setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeInterval -set 0.025 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"e.*"' -set "$tight" "$c/system/fvSolution"
}
linearEnergy() { sed -i 's/Gauss limitedLinear 1;/Gauss linear;/' "$1/system/fvSchemes"; }
# Empties a phase-pair table of phaseProperties.
emptyTable() {
    python3 -c 'import re,sys; f,k=sys.argv[1],sys.argv[2]; s=open(f).read(); s=re.sub(r"\n"+k+r"\n\(.*?\n\);", "\n"+k+"\n(\n);", s, flags=re.S); open(f,"w").write(s)' "$1" "$2"
}

# Fills a phase-pair table of phaseProperties.
setTable() {
    python3 -c 'import re,sys; f,k,b=sys.argv[1:4]; s=open(f).read(); t=re.sub(r"\n"+k+r"\n\(.*?\n\);", lambda m: "\n"+k+"\n(\n"+b+"\n);", s, count=1, flags=re.S); assert t!=s, k; open(f,"w").write(t)' "$1" "$2" "$3"
}
wallDistMeshWave() { printf '\nwallDist\n{\n    method meshWave;\n    nRequired yes;\n}\n' >> "$1/system/fvSchemes"; }

# --- cases -------------------------------------------------------------------
cases=()
declare -A gate
# Per-case overrides: the fields compared, and the must-fail control's file
# (relative to the case) and its sed edit.
declare -A caseFields ctrlFile ctrlSed extraFields

columnCase "$WORK/bubbleColumn" 0.1
cases+=("bubbleColumn 0.1")
gate[bubbleColumn]="--l2:1e-4"

c="$WORK/bubbleColumnLinear"
columnCase "$c" 0.1
linearEnergy "$c"
cases+=("bubbleColumnLinear 0.1")

# Enthalpy (energy sensibleEnthalpy, - alpha dpdt in place of the pressure
# work): bubbleColumnEnthalpy, both phases h. v1912 keeps one dpdt field,
# computed at the end of pEqn when either thermo has dpdt, and both phases'
# h equations use it: the water's dpdt no does not remove its term.
c="$WORK/bubbleColumnEnthalpy"
columnCase "$c" 0.1
linearEnergy "$c"
for ph in air water; do
    sed -i 's/sensibleInternalEnergy;/sensibleEnthalpy;/' "$c/constant/thermophysicalProperties.$ph"
done
# v1912 has no eConst enthalpy liquid: the water becomes hConst (Cp = Cv).
sed -i -e 's/eConst;/hConst;/' -e 's/Cv  /Cp  /' "$(water "$c")"
grep -q "Cp  *4195;" "$(water "$c")" || { echo "$c: water Cp not set"; exit 1; }
fd -entry dpdt -add no "$(water "$c")"
sed -i 's/"e\.\*"/"(h|e).*"/' "$c/system/fvSolution"
grep -q '"(h|e).\*"' "$c/system/fvSolution" || { echo "$c: energy solver entry not renamed"; exit 1; }
cases+=("bubbleColumnEnthalpy 0.1")

# PIMPLE transonic yes: the compressibility parts gain
# (alpha/rho)(div(phid, p_rgh) - Sp(div(phid), p_rgh)), phid =
# interpolate(psi) phi_i, inside correction() and relaxed as p_rgh.
c="$WORK/bubbleColumnTransonic"
columnCase "$c" 0.1
linearEnergy "$c"
fd -entry PIMPLE/transonic -add yes "$c/system/fvSolution"
# (The pressure matrix is asymmetric.)
for f in p_rgh p_rghFinal; do
    fd -entry "solvers/$f" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
done
for ph in air water; do
    fd -entry "divSchemes/div(phid.$ph,p_rgh)" -add "Gauss upwind" "$c/system/fvSchemes"
done
cases+=("bubbleColumnTransonic 0.1")

# fvOptions limitTemperature with phase (the air heats from 300 K towards
# the water's 350 K and is held at 320 K; the water is held above 345 K).
c="$WORK/bubbleColumnLimitT"
columnCase "$c" 0.1
linearEnergy "$c"
cat > "$c/constant/fvOptions" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvOptions; }
limitAir { type limitTemperature; selectionMode all; min 290; max 320; phase air; }
limitWater { type limitTemperature; selectionMode all; min 345; max 400; phase water; }
EOF2
cases+=("bubbleColumnLimitT 0.1")

c="$WORK/bubbleColumnAdjustable"
columnCase "$c" 0.1
linearEnergy "$c"
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry maxCo -set 0.1 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
cases+=("bubbleColumnAdjustable 0.1")

c="$WORK/bubbleColumnSimple"
columnCase "$c" 0.03
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
linearEnergy "$c"
fd -entry PIMPLE/nOuterCorrectors -set 1 "$c/system/fvSolution"
fd -entry PIMPLE/nCorrectors -set 2 "$c/system/fvSolution"
fd -entry 'solvers/alpha.air/nAlphaSubCycles' -set 1 "$c/system/fvSolution"
fd -entry air/diameterModel -set constant "$(pp "$c")"
fd -entry air/constantCoeffs -add '{ d 3e-3; }' "$(pp "$c")"
fd -entry air/isothermalCoeffs -remove "$(pp "$c")"
emptyTable "$(pp "$c")" virtualMass
python3 -c 'import re,sys; f=sys.argv[1]; s=open(f).read(); s=re.sub(r"\n    \(air and water\)\n    \{.*?\n    \}", "", s, count=1, flags=re.S); open(f,"w").write(s)' "$(pp "$c")"
cases+=("bubbleColumnSimple 0.03")

# Crank-Nicolson (0.5; 0.9 makes the column unstable within 0.03 s in
# OpenFOAM itself), with the tutorial's two alpha sub-cycles: v1912's
# sub-cycle stores alpha.air's old levels again, so its old-old level is the
# old one.
c="$WORK/bubbleColumnCN"
columnCase "$c" 0.05
linearEnergy "$c"
fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$c/system/fvSchemes"
cases+=("bubbleColumnCN 0.05")

# fvOptions: the injection tutorial's point sources of air mass, momentum
# and energy, from t = 0.02 on (L2 gate). Once the source is on, round-off
# grows a few hundred-fold in the step after it starts, in the water above
# the plume, in both codes (in OpenFOAM alone, one ULP of the water density
# gives 2e-7 there), so the maximum difference compares round-off.
c="$WORK/bubbleColumnInjection"
columnCase "$c" 0.1
linearEnergy "$c"
sed 's/timeStart       0.1;/timeStart       0.02;/' "$TUT/multiphase/twoPhaseEulerFoam/laminar/injection/constant/fvOptions" \
    > "$c/constant/fvOptions"
grep -q "timeStart       0.02;" "$c/constant/fvOptions" || { echo "$c: fvOptions edit failed"; exit 1; }
cases+=("bubbleColumnInjection 0.1")
gate[bubbleColumnInjection]="--l2:2e-5"

# A rotating frame (MRF zone, omega 2 rad/s) on a box in the column, over
# two time steps (L2 gate): with the zone, round-off differences grow about
# 50-fold per step in both codes (in OpenFOAM alone, one ULP of the water
# density gives 4e-10 after one step and 6e-6 after three), so a longer
# window compares round-off rather than the method.
c="$WORK/bubbleColumnMRF"
columnCase "$c" 0.01
fd -entry writeInterval -set 0.005 "$c/system/controlDict"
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
cases+=("bubbleColumnMRF 0.01")
gate[bubbleColumnMRF]="--l2:1e-6"

# Lift and wall lubrication (no v1912 tutorial uses them): bubbleColumnLinear
# to 0.02 s with constantCoefficient lift and Antal wall lubrication on the
# air bubbles; bubbleColumnTomiyama with Tomiyama lift and Frank wall
# lubrication on the bubbles, and constantCoefficient lift and Tomiyama wall
# lubrication on the water droplets. Both change the velocities by 2-20%.
c="$WORK/bubbleColumnLift"
columnCase "$c" 0.02
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
linearEnergy "$c"
wallDistMeshWave "$c"
setTable "$(pp "$c")" lift '    (air in water) { type constantCoefficient; Cl 0.5; }'
setTable "$(pp "$c")" wallLubrication '    (air in water) { type Antal; Cw1 -0.01; Cw2 0.05; }'
cases+=("bubbleColumnLift 0.02")

c="$WORK/bubbleColumnTomiyama"
columnCase "$c" 0.02
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
linearEnergy "$c"
wallDistMeshWave "$c"
setTable "$(pp "$c")" lift '    (air in water) { type Tomiyama; } (water in air) { type constantCoefficient; Cl 0.25; }'
setTable "$(pp "$c")" wallLubrication '    (air in water) { type Frank; Cwd 10; Cwc 10; p 1.7; } (water in air) { type Tomiyama; Cwd 1; }'
cases+=("bubbleColumnTomiyama 0.02")

# The other v1912 drag models, the Tomiyama swarm correction and the aspect
# ratio models of twoPhaseEulerFoam's library (interfacial_variant.py a-c),
# with Tomiyama lift on the bubbles in A and B (EoH2 from the aspect ratio;
# B's Tomiyama aspect ratio uses the meshWave wall distance).
for v in A B C G; do
    c="$WORK/bubbleColumnDrag$v"
    columnCase "$c" 0.02
    fd -entry writeInterval -set 0.01 "$c/system/controlDict"
    linearEnergy "$c"
    wallDistMeshWave "$c"
    python3 "$HERE/interfacial_variant.py" "$(echo "$v" | tr '[:upper:]' '[:lower:]')" "$c"
    case $v in A | B) setTable "$(pp "$c")" lift '    (air in water) { type Tomiyama; }' ;; esac
    cases+=("bubbleColumnDrag$v 0.02")
done

# Phase turbulence: the RAS tutorial with plain kEpsilon in both phases.
# OpenFOAM's per-phase kEpsilon divides by zero where a phase is absent
# (its equation vanishes with alpha), so the column starts with 1% air in
# the water and 1% water in the air. Three steps: the tutorial's
# limitedLinearV momentum convection amplifies round-off as in bubbleColumn
# (one ULP of the water density moves OpenFOAM's own velocities by 5e-6 at
# t = 0.025).
c="$WORK/bubbleColumnKEpsilon"
rm -rf "$c"
cp -r "$TUT/multiphase/twoPhaseEulerFoam/RAS/bubbleColumn" "$c"
chmod -R u+w "$c"
sed -i 's/volScalarFieldValue alpha.air 1$/volScalarFieldValue alpha.air 0.99/; s/volScalarFieldValue alpha.air 0$/volScalarFieldValue alpha.air 0.01/' \
    "$c/system/setFieldsDict"
grep -q "alpha.air 0.01" "$c/system/setFieldsDict" || { echo "$c: setFieldsDict edit failed"; exit 1; }
(cd "$c" && cp 0/alpha.air.orig 0/alpha.air && blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
    { echo "$c: case generation failed"; exit 1; }
fd -entry endTime -set 0.015 "$c/system/controlDict"
fd -entry writeInterval -set 0.005 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
fd -entry functions -remove "$c/system/controlDict"
fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
for k in '"U.*"' '"e.*"' '"(k|epsilon|Theta).*"'; do fd -entry "solvers/$k" -set "$tight" "$c/system/fvSolution"; done
linearEnergy "$c"
for ph in air water; do sed -i 's/RASModel mixtureKEpsilon;/RASModel kEpsilon;/' "$c/constant/turbulenceProperties.$ph"; done
grep -q "RASModel kEpsilon;" "$c/constant/turbulenceProperties.water" || { echo "$c: model edit failed"; exit 1; }
cases+=("bubbleColumnKEpsilon 0.015")

# Cyclic side walls (euler_cyclic_variant.py: the walls patch becomes the
# cyclic pair left/right): bubbleColumnCyclic (bubbleColumnLinear's
# settings, 0.05 s) and bubbleColumnCyclicKEpsilon (bubbleColumnKEpsilon).
cyclicColumn() {
    python3 "$HERE/euler_cyclic_variant.py" "$1" && (cd "$1" && blockMesh > log.blockMesh 2>&1) ||
        { echo "$1: cyclic variant failed"; exit 1; }
}
c="$WORK/bubbleColumnCyclic"
columnCase "$c" 0.05
linearEnergy "$c"
cyclicColumn "$c"
cases+=("bubbleColumnCyclic 0.05")

# bubbleColumnAMI: as bubbleColumnCyclic with the walls kept and the column
# cut in two by a conformal cyclicAMI pair at x = 0.072 (ami_cut.sh): no
# ddt flux correction on the AMI faces, as v1912.
c="$WORK/bubbleColumnAMI"
columnCase "$c" 0.05
linearEnergy "$c"
bash "$HERE/ami_cut.sh" "$c" 0.072 0.0015 || exit 1
cases+=("bubbleColumnAMI 0.05")
# The left side wall as a symmetryPlane (euler_cyclic_variant.py --symmetry;
# v1912 mirrors H and HbyA there, so no flux): bubbleColumnSymmetry, and
# bubbleColumnSymmetryFace with faceMomentum (below).
c="$WORK/bubbleColumnSymmetry"
columnCase "$c" 0.05
linearEnergy "$c"
python3 "$HERE/euler_cyclic_variant.py" --symmetry "$c" && (cd "$c" && blockMesh > log.blockMesh 2>&1) ||
    { echo "$c: symmetry variant failed"; exit 1; }
cases+=("bubbleColumnSymmetry 0.05")
# transonic with the cyclic pair (the coupled coefficients of div(phid, p_rgh)).
c="$WORK/bubbleColumnCyclicTransonic"
rm -rf "$c" && cp -r "$WORK/bubbleColumnTransonic" "$c"
fd -entry endTime -set 0.05 "$c/system/controlDict"
cyclicColumn "$c"
cases+=("bubbleColumnCyclicTransonic 0.05")
c="$WORK/bubbleColumnCyclicKEpsilon"
rm -rf "$c" && cp -r "$WORK/bubbleColumnKEpsilon" "$c"
cyclicColumn "$c"
cases+=("bubbleColumnCyclicKEpsilon 0.015")

# LaheyKEpsilon (water) and continuousGasKEpsilon (air) on
# bubbleColumnKEpsilon. Lahey's bubble-induced k source is meant for
# bubbles in a continuous liquid: in the air head space (|Ur| near 12 m/s)
# it drives nut.water to 1e7 within a step and neither code's solvers
# converge any more, so the air fraction is held within [0.01, 0.75], with
# PBiCGStab for k, epsilon and energy and 1 ms steps.
c="$WORK/bubbleColumnLahey"
rm -rf "$c"
cp -r "$WORK/bubbleColumnKEpsilon" "$c"
sed -i 's/RASModel kEpsilon;/RASModel continuousGasKEpsilon;/' "$c/constant/turbulenceProperties.air"
sed -i 's/RASModel kEpsilon;/RASModel LaheyKEpsilon;/' "$c/constant/turbulenceProperties.water"
grep -q "RASModel LaheyKEpsilon;" "$c/constant/turbulenceProperties.water" || { echo "$c: model edit failed"; exit 1; }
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
for k in '"(k|epsilon|Theta).*"' '"e.*"'; do
    fd -entry "solvers/$k" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }' "$c/system/fvSolution"
done
fd -entry deltaT -set 0.001 "$c/system/controlDict"
fd -entry endTime -set 0.004 "$c/system/controlDict"
fd -entry writeInterval -set 0.002 "$c/system/controlDict"
cases+=("bubbleColumnLahey 0.004")
# nut.water ends near 5e-8 (it is 1e2 where k is 2e2).
gate[bubbleColumnLahey]=1e-6

# Turbulent dispersion (no v1912 tutorial uses it): bubbleColumnKEpsilon
# to 0.01 s with Burns on the air bubbles and LopezDeBertodano on the water
# droplets (bubbleColumnBurns), and Gosman and constantCoefficient
# (bubbleColumnGosman). Its diffusion of the phase fraction enters the
# pressure equation as the particle pressure does.
for td in Burns Gosman; do
    c="$WORK/bubbleColumn$td"
    rm -rf "$c"
    cp -r "$WORK/bubbleColumnKEpsilon" "$c"
    fd -entry endTime -set 0.01 "$c/system/controlDict"
    cases+=("bubbleColumn$td 0.01")
    extraFields[bubbleColumn$td]="k.air epsilon.air nut.air k.water epsilon.water nut.water"
done
setTable "$(pp "$WORK/bubbleColumnBurns")" turbulentDispersion \
    '    (air in water) { type Burns; sigma 0.7; } (water in air) { type LopezDeBertodano; Ctd 0.5; }'
setTable "$(pp "$WORK/bubbleColumnGosman")" turbulentDispersion \
    '    (air in water) { type Gosman; sigma 0.7; } (water in air) { type constantCoefficient; Ctd 1.0; }'

# The RAS tutorial's own model: mixtureKEpsilon (Behzadi et al.), one k and
# epsilon equation for the mixture, the phases' fields from it. Linear
# energy and tight solvers as above.
c="$WORK/bubbleColumnMixtureKEpsilon"
rm -rf "$c"
cp -r "$TUT/multiphase/twoPhaseEulerFoam/RAS/bubbleColumn" "$c"
chmod -R u+w "$c"
(cd "$c" && cp 0/alpha.air.orig 0/alpha.air && blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
    { echo "$c: case generation failed"; exit 1; }
fd -entry endTime -set 0.05 "$c/system/controlDict"
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
fd -entry functions -remove "$c/system/controlDict"
fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
for k in '"U.*"' '"e.*"' '"(k|epsilon|Theta).*"'; do fd -entry "solvers/$k" -set "$tight" "$c/system/fvSolution"; done
linearEnergy "$c"
grep -q "RASModel mixtureKEpsilon;" "$c/constant/turbulenceProperties.water" || { echo "$c: not mixtureKEpsilon"; exit 1; }
cases+=("bubbleColumnMixtureKEpsilon 0.05")

# mixtureKEpsilon with a dense-suspension drag (WenYu, air in water), the
# bubble-induced turbulence coefficient set only in the air's dictionary (the
# gas's model solves the mixture: v1912 reads Cp and Cmu there), and k and
# epsilon solved by PBiCGStab with minIter 1: v1912 never takes PBiCGStab's
# half-step exit on the first iteration then (it tests the iteration count
# before counting it), and the huge bubble source at the free surface makes
# the remaining weak cells follow the solver's exact iterate. Control: the
# air's Cp removed, which must change the result.
c="$WORK/bubbleColumnMixtureDense"
rm -rf "$c"
cp -r "$WORK/bubbleColumnMixtureKEpsilon" "$c"
setTable "$(pp "$c")" drag '    (air in water) { type WenYu; residualRe 1e-3; swarmCorrection { type none; } }
    (water in air) { type SchillerNaumann; residualRe 1e-3; swarmCorrection { type none; } }
    (air and water) { type segregated; m 0.5; n 8; swarmCorrection { type none; } }'
sed -i 's/^\( *RASModel  *mixtureKEpsilon;\).*$/\1\n    mixtureKEpsilonCoeffs { Cp 0.5; }/' "$c/constant/turbulenceProperties.air"
grep -q "Cp 0.5;" "$c/constant/turbulenceProperties.air" || { echo "$c: Cp edit failed"; exit 1; }
fd -entry 'solvers/"(k|epsilon|Theta).*"' -set \
    '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 1000; minIter 1; }' "$c/system/fvSolution"
# The bed of huge bubble sources makes the flow chaotic within a few steps
# (OpenFOAM's own result moves by 1e-5 at 0.02 s for a 1e-12 change of the
# mesh), so the first step is compared: at 0.01 s a 1e-13 change of T.air
# already moves OpenFOAM's epsilon by 5e-5 in the few cells near 2e11.
fd -entry endTime -set 0.005 "$c/system/controlDict"
fd -entry writeInterval -set 0.005 "$c/system/controlDict"
cases+=("bubbleColumnMixtureDense 0.005")
ctrlFile[bubbleColumnMixtureDense]="constant/turbulenceProperties.air"
ctrlSed[bubbleColumnMixtureDense]='/mixtureKEpsilonCoeffs { Cp 0.5; }/d'

# The LES tutorial: continuousGasKEqn for the air, NicenoKEqn for the water
# (bubble-induced k source and viscosity), each relaxing towards the other
# phase's k where its own fraction is low. Linear energy and k convection,
# tight solvers.
c="$WORK/bubbleColumnLES"
rm -rf "$c"
cp -r "$TUT/multiphase/twoPhaseEulerFoam/LES/bubbleColumn" "$c"
chmod -R u+w "$c"
(cd "$c" && cp 0/alpha.air.orig 0/alpha.air && blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
    { echo "$c: case generation failed"; exit 1; }
fd -entry endTime -set 0.05 "$c/system/controlDict"
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
fd -entry functions -remove "$c/system/controlDict"
fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
for k in '"U.*"' '"e.*"' '"(k|epsilon|Theta).*"'; do fd -entry "solvers/$k" -set "$tight" "$c/system/fvSolution"; done
linearEnergy "$c"
grep -q "NicenoKEqn;" "$c/constant/turbulenceProperties.water" || { echo "$c: not NicenoKEqn"; exit 1; }
cases+=("bubbleColumnLES 0.05")

# The LES tutorial's alternative models: Smagorinsky for the air,
# SmagorinskyZhang (Smagorinsky plus the bubble-induced viscosity) for the
# water.
c="$WORK/bubbleColumnSmagorinskyZhang"
rm -rf "$c"
cp -r "$WORK/bubbleColumnLES" "$c"
fd -entry LES/LESModel -set Smagorinsky "$c/constant/turbulenceProperties.air"
fd -entry LES/LESModel -set SmagorinskyZhang "$c/constant/turbulenceProperties.water"
cases+=("bubbleColumnSmagorinskyZhang 0.05")

# The generic models v1912 also offers phases: kOmegaSST in both phases
# (bubbleColumnKEpsilon with omega from epsilon, meshWave wall distance),
# and kEqn (water) with Smagorinsky (air) on the LES tutorial. kEqn's
# equation vanishes with the fraction as kEpsilon's does, so that case
# holds the fractions within [0.01, 0.99]; two steps, since one ULP moves
# OpenFOAM's own velocities by 1e-7 after four.
c="$WORK/bubbleColumnKOmegaSST"
rm -rf "$c"
cp -r "$WORK/bubbleColumnKEpsilon" "$c"
python3 "$HERE/euler_turbulence_variant.py" kOmegaSST "$c"
cases+=("bubbleColumnKOmegaSST 0.015")
extraFields[bubbleColumnKOmegaSST]="k.air omega.air nut.air k.water omega.water nut.water"
# kOmegaSSTSato in the water, kOmegaSST in the air.
c="$WORK/bubbleColumnKOmegaSSTSato"
rm -rf "$c"
cp -r "$WORK/bubbleColumnKOmegaSST" "$c"
sed -i 's/^\(\s*RASModel\s\+\)kOmegaSST;/\1kOmegaSSTSato;/' "$c/constant/turbulenceProperties.water"
grep -q kOmegaSSTSato "$c/constant/turbulenceProperties.water" || { echo "$c: RASModel edit failed"; exit 1; }
cases+=("bubbleColumnKOmegaSSTSato 0.015")
extraFields[bubbleColumnKOmegaSSTSato]="k.air omega.air nut.air k.water omega.water nut.water"
c="$WORK/bubbleColumnKEqn"
rm -rf "$c"
cp -r "$WORK/bubbleColumnLES" "$c"
python3 "$HERE/euler_turbulence_variant.py" kEqn "$c"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 0.005 "$c/system/controlDict"
cases+=("bubbleColumnKEqn 0.01")
extraFields[bubbleColumnKEqn]="k.water nut.air nut.water"

# The bubbleColumnIATE tutorial: the air's diameter from the transported
# interfacial area concentration kappai (IATE, wake-entrainment
# coalescence; v1912's randomCoalescence and turbulentBreakUp return zero).
# kappai is convected linearly: in the pure air at the top kappai is
# uniform across the column to round-off, and the tutorial's vanLeer
# limiter follows the last bits there (one ULP of the initial kappai moves
# OpenFOAM's own kappai by 5e-6 after one step).
c="$WORK/bubbleColumnIATE"
rm -rf "$c"
cp -r "$TUT/multiphase/twoPhaseEulerFoam/laminar/bubbleColumnIATE" "$c"
chmod -R u+w "$c"
(cd "$c" && cp 0/alpha.air.orig 0/alpha.air && blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
    { echo "$c: case generation failed"; exit 1; }
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry writeInterval -set 0.02 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
fd -entry functions -remove "$c/system/controlDict"
fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
for k in '"(U|kappai).*"' '"e.*"'; do fd -entry "solvers/$k" -set "$tight" "$c/system/fvSolution"; done
linearEnergy "$c"
sed -i 's/div(phi.air,kappai.air) *Gauss vanLeer;/div(phi.air,kappai.air) Gauss linear;/' "$c/system/fvSchemes"
grep -q "kappai.air) Gauss linear;" "$c/system/fvSchemes" || { echo "$c: scheme edit failed"; exit 1; }
cases+=("bubbleColumnIATE 0.1")

# The fluidisedBed tutorial (laminar): air blown up through a bed of 0.3 mm
# particles (2D, 6000 cells): the particles' phasePressure model with the
# implicit particle-pressure diffusion of the phase-fraction equation,
# GidaspowErgunWenYu drag, "none" blending (air continuous) and the
# interstitialInletVelocity inlet. To 0.002 s (10 steps): the bed amplifies
# round-off by about 3x per step, and one ULP of the particle density moves
# OpenFOAM's own result by 9e-6 at 0.004 s. The gate is 3e-7: dgdt, the
# pressure's rate of change, follows the round-off of p_rgh most closely
# (1.5e-7 at 0.002 s, 4e-9 at 0.001 s).
c="$WORK/fluidisedBed"
rm -rf "$c"
cp -r "$TUT/multiphase/twoPhaseEulerFoam/laminar/fluidisedBed" "$c"
chmod -R u+w "$c"
(cd "$c" && cp 0/alpha.particles.orig 0/alpha.particles && blockMesh > log.blockMesh 2>&1 &&
    of setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
fd -entry endTime -set 0.002 "$c/system/controlDict"
fd -entry writeInterval -set 0.001 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
fd -entry functions -remove "$c/system/controlDict"
fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
for k in '"U.*"' '"(h|e).*"'; do fd -entry "solvers/$k" -set "$tight" "$c/system/fvSolution"; done
fd -entry 'solvers/"alpha.*"/tolerance' -set 1e-13 "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/maxIter' -set 5000 "$c/system/fvSolution"
linearEnergy "$c"
grep -q "implicitPhasePressure *yes;" "$c/system/fvSolution" || { echo "$c: not implicitPhasePressure"; exit 1; }
cases+=("fluidisedBed 0.002")
gate[fluidisedBed]=3e-7
caseFields[fluidisedBed]="alpha.particles p_rgh p U.particles U.air T.particles T.air phi.particles phi.air dgdt"
# Must-fail control: the particle density x 1.001.
ctrlFile[fluidisedBed]="constant/thermophysicalProperties.particles"
ctrlSed[fluidisedBed]='s/^\( *rho  *\)2500;/\12502.5;/'

# The RAS fluidisedBed tutorial: the particles' kineticTheory model
# (granular temperature equation, Gidaspow viscosity and conductivity, Lun
# granular pressure, SinclairJackson radial distribution, JohnsonJackson
# friction) with implicitPhasePressure, kEpsilon in the air. Theta.particles
# has a referenceLevel (added to its values, as OpenFOAM reads it). Theta
# is solved to 1e-18: in the particle-free air its values are 1e-8 and the
# particles' velocity there follows them closely, so the solver's stopping
# point would otherwise show. To 0.001 s (5 steps): the frictional viscosity
# (nut.particles) grows 100x faster than the fraction it follows, and one
# ULP of the particle density moves OpenFOAM's own nut by 2e-7 at 0.002 s.
c="$WORK/fluidisedBedKineticTheory"
rm -rf "$c"
cp -r "$TUT/multiphase/twoPhaseEulerFoam/RAS/fluidisedBed" "$c"
chmod -R u+w "$c"
(cd "$c" && cp 0/alpha.particles.orig 0/alpha.particles && cp 0/alpha.air.orig 0/alpha.air &&
    blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
    { echo "$c: case generation failed"; exit 1; }
fd -entry endTime -set 0.001 "$c/system/controlDict"
fd -entry writeInterval -set 0.0002 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
fd -entry functions -remove "$c/system/controlDict"
fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
for k in '"U.*"' '"(h|e).*"' '"Theta.*"' '"(k|epsilon).*"'; do fd -entry "solvers/$k" -set "$tight" "$c/system/fvSolution"; done
fd -entry 'solvers/"Theta.*"/tolerance' -set 1e-18 "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/tolerance' -set 1e-13 "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/maxIter' -set 5000 "$c/system/fvSolution"
linearEnergy "$c"
grep -q "RASModel kineticTheory;" "$c/constant/turbulenceProperties.particles" || { echo "$c: not kineticTheory"; exit 1; }
cases+=("fluidisedBedKineticTheory 0.001")
caseFields[fluidisedBedKineticTheory]=${caseFields[fluidisedBed]}
extraFields[fluidisedBedKineticTheory]="Theta.particles nut.particles k.air epsilon.air nut.air alphat.air"
ctrlFile[fluidisedBedKineticTheory]=${ctrlFile[fluidisedBed]}
ctrlSed[fluidisedBedKineticTheory]=${ctrlSed[fluidisedBed]}
# The other kineticTheory submodels on the same bed:
#   fluidisedBedKTHrenyaSinclair  HrenyaSinclair viscosity and conductivity
#                                 (L 1 mm), LunSavage radial distribution,
#                                 JohnsonJacksonSchaeffer friction
#   fluidisedBedKTEquilibrium     equilibrium on (algebraic Theta)
kt=RAS/kineticTheoryCoeffs
c="$WORK/fluidisedBedKTHrenyaSinclair"
rm -rf "$c"
cp -r "$WORK/fluidisedBedKineticTheory" "$c"
tp="$c/constant/turbulenceProperties.particles"
fd -entry $kt/viscosityModel -set HrenyaSinclair "$tp"
fd -entry $kt/conductivityModel -set HrenyaSinclair "$tp"
fd -entry $kt/radialModel -set LunSavage "$tp"
fd -entry $kt/frictionalStressModel -set JohnsonJacksonSchaeffer "$tp"
fd -entry $kt/HrenyaSinclairCoeffs -set '{ L 0.001; }' "$tp"
fd -entry $kt/JohnsonJacksonSchaefferCoeffs -set '{ Fr 0.05; eta 2; p 5; phi 28.5; alphaDeltaMin 0.05; }' "$tp"
fd -entry $kt/JohnsonJacksonCoeffs -remove "$tp"
c="$WORK/fluidisedBedKTEquilibrium"
rm -rf "$c"
cp -r "$WORK/fluidisedBedKineticTheory" "$c"
tp="$c/constant/turbulenceProperties.particles"
fd -entry $kt/equilibrium -set on "$tp"
# The algebraic Theta is (t1 |trD|/(residualAlpha K4))^2 ~ alpha^2 in the
# nearly empty cells above the bed, where it reaches ~10 and drives the
# particle viscosity: the last-bit differences of those cells' fractions
# grow ~30x per step from the third, so the case stops after three steps
# (Theta and the formula agree cell by cell with each code's own fields).
fd -entry endTime -set 0.0006 "$c/system/controlDict"
cases+=("fluidisedBedKTHrenyaSinclair 0.001" "fluidisedBedKTEquilibrium 0.0006")
for n in fluidisedBedKTHrenyaSinclair fluidisedBedKTEquilibrium; do
    caseFields[$n]=${caseFields[fluidisedBedKineticTheory]}
    extraFields[$n]=${extraFields[fluidisedBedKineticTheory]}
    ctrlFile[$n]=${ctrlFile[fluidisedBed]}
    ctrlSed[$n]=${ctrlSed[fluidisedBed]}
done

# --- run and compare -----------------------------------------------------------
fields="alpha.air p_rgh p U.air U.water T.air T.water phi.air phi.water dgdt"
# Turbulent cases also compare the phases' model fields (alphat.<phase>: the
# EddyDiffusivity updates and writes it, though the energy equation takes mut).
extraFields[bubbleColumnKEpsilon]="k.air epsilon.air nut.air k.water epsilon.water nut.water alphat.air alphat.water"
extraFields[bubbleColumnLahey]="${extraFields[bubbleColumnKEpsilon]} nutEff.air"
extraFields[bubbleColumnCyclicKEpsilon]="${extraFields[bubbleColumnKEpsilon]}"
extraFields[bubbleColumnMixtureKEpsilon]="${extraFields[bubbleColumnKEpsilon]} km epsilonm Ct2 rhom"
extraFields[bubbleColumnMixtureDense]=${extraFields[bubbleColumnMixtureKEpsilon]}
extraFields[bubbleColumnLES]="k.air nut.air k.water nut.water"
extraFields[bubbleColumnSmagorinskyZhang]="nut.air nut.water"
extraFields[bubbleColumnIATE]="kappai.air d.air"
# faceMomentum yes (v1912's pUf corrector; no tutorial uses it): face
# variants of the column (the laminar settings to 0.025 s: round-off grows
# ~10x per step after that in OpenFOAM itself), lift and wall lubrication,
# turbulent dispersion with kEpsilon (seeded fractions: the face fluxes at
# the outlet take alpha's old boundary values), MRF and the fluidised beds
# (phase pressure, kinetic theory, implicitPhasePressure).
for entry in bubbleColumnLinear:0.025 bubbleColumnTransonic:0.025 bubbleColumnSymmetry:0.025 bubbleColumnTomiyama:0.02 bubbleColumnBurns:0.01 \
    bubbleColumnMRF:0.01 \
    fluidisedBed:0.002 fluidisedBedKineticTheory:0.001; do
    base=${entry%%:*}
    n=${base/Linear/}Face
    c="$WORK/$n"
    rm -rf "$c"
    cp -r "$WORK/$base" "$c"
    rm -rf "$c"/log.*
    fd -entry PIMPLE/faceMomentum -add yes "$c/system/fvSolution"
    fd -entry endTime -set "${entry#*:}" "$c/system/controlDict"
    cases+=("$n ${entry#*:}")
    [ -n "${gate[$base]:-}" ] && gate[$n]=${gate[$base]}
    [ -n "${caseFields[$base]:-}" ] && caseFields[$n]=${caseFields[$base]}
    [ -n "${extraFields[$base]:-}" ] && extraFields[$n]=${extraFields[$base]}
    [ -n "${ctrlFile[$base]:-}" ] && ctrlFile[$n]=${ctrlFile[$base]}
    [ -n "${ctrlSed[$base]:-}" ] && ctrlSed[$n]=${ctrlSed[$base]}
done
gate[bubbleColumnMRFFace]=1e-7
waterUp='s/^\( *rho0  *\)1027;/\11028;/'
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    g=${gate[$name]:-1e-7}
    cfields=${caseFields[$name]:-$fields}
    opt=""
    if [[ $g == --l2:* ]]; then opt=--l2; g=${g#--l2:}; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of twoPhaseEulerFoam > log.twoPhaseEulerFoam 2>&1) ||
        { echo "$name: twoPhaseEulerFoam failed"; tail "$c/log.twoPhaseEulerFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (twoPhaseEulerFoam)" "$v/log.vela" ||
        { echo "$name: vela did not run twoPhaseEulerFoam"; fail=1; }
    echo "== $name (gate ${opt:+L2 }$g)"
    for d in "$c"/[0-9]*; do
        t=$(basename "$d")
        [[ $t =~ ^[0-9.e+-]+$ ]] || continue
        [ "$t" = 0 ] && continue
        # shellcheck disable=SC2086
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" $opt "$v/$t" "$c/$t" "$g" $cfields ${extraFields[$name]:-} || fail=1
        else
            python3 "$COMPARE" $opt "$v/$t" "$c/$t" "$g" $cfields ${extraFields[$name]:-} > "$v/compare_$t.txt" ||
                { echo " t = $t"; cat "$v/compare_$t.txt"; fail=1; }
        fi
    done
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.twoPhaseEulerFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: water density x 1.001 (or the case's own).
    cf=${ctrlFile[$name]:-constant/thermophysicalProperties.water}
    sed -i "${ctrlSed[$name]:-$waterUp}" "${v}_control/$cf"
    if cmp -s "${v}_control/$cf" "$c/$cf"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" $opt "${v}_control/$tEnd" "$c/$tEnd" "$g" $cfields ${extraFields[$name]:-} > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% density change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# mixtureKEpsilon restart: v1912 constructs Ct2 READ_IF_PRESENT at the start
# time, so a restart uses the written Ct2 of the last step, not a fresh one
# (the two differ by 1e-3 a step later). OpenFOAM and VelaCFD restart from
# OpenFOAM's 0.02 directory and run to 0.04. Control: VelaCFD without that
# Ct2 file must not match.
c="$WORK/bubbleColumnMixtureKEpsilon"
if [ -d "$c/0.02" ]; then
    r="$WORK/bubbleColumnMixtureRestart"
    rm -rf "$r" "${r}_vela" "${r}_control"
    mkdir -p "$r"
    cp -r "$c/constant" "$c/system" "$c/0.02" "$r/"
    fd -entry startFrom -set latestTime "$r/system/controlDict"
    fd -entry endTime -set 0.04 "$r/system/controlDict"
    cp -r "$r" "${r}_vela"
    cp -r "$r" "${r}_control"
    rm -f "${r}_control/0.02/Ct2"
    (cd "$r" && of twoPhaseEulerFoam > log.twoPhaseEulerFoam 2>&1) ||
        { echo "bubbleColumnMixtureRestart: twoPhaseEulerFoam failed"; tail "$r/log.twoPhaseEulerFoam"; exit 1; }
    echo "== bubbleColumnMixtureRestart (gate 1e-7)"
    rfields="$fields ${extraFields[bubbleColumnMixtureKEpsilon]}"
    # shellcheck disable=SC2086
    if vela "${r}_vela" "${r}_vela/log.vela"; then
        python3 "$COMPARE" "${r}_vela/0.04" "$r/0.04" 1e-7 $rfields || fail=1
    else
        echo "  vela failed"; tail "${r}_vela/log.vela"; fail=1
    fi
    # shellcheck disable=SC2086
    if vela "${r}_control" "${r}_control/log.vela" &&
        python3 "$COMPARE" "${r}_control/0.04" "$r/0.04" 1e-7 $rfields > "${r}_control/compare.txt"; then
        echo "  must-fail control: PASSED without the written Ct2, so the gate cannot see whether it is read"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
fi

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
    fd -entry writeInterval -set 0.1 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *rho0  *\)1027;/\11027.0000000000002;/' "$(water "${d}ulp")"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (bubbleColumn, 20 steps, binary output)"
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
echo "== all twoPhaseEulerFoam validation gates passed"

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the reactingMultiphaseEulerFoam mode of the
# Euler-Euler solver: VelaCFD (`vela`, reactingMultiphaseEulerFoam cases)
# against a real OpenFOAM reactingMultiphaseEulerFoam on the laminar
# bubbleColumn tutorial (basicMultiphaseSystem of pure air and water phases,
# both phase fractions transported with MULES and limitSum, isothermal air
# bubbles, SchillerNaumann + segregated drag, virtual mass and Ranz-Marshall
# heat transfer, linear blending with its own drag blending, prghTotalPressure
# outlet):
#   bubbleColumn            tutorial settings (two alpha sub-cycles), 0.1 s
#   bubbleColumnLinear      linear convection of e, K and the pressure work,
#                           0.1 s
#   bubbleColumnCyclic, bubbleColumnCyclicFace
#                           cyclic side walls, 0.02 s (faceMomentum: ten
#                           steps of 1e-3 s)
#   bubbleColumnSymmetry, bubbleColumnSymmetryFace
#                           the left side wall as a symmetryPlane, likewise
#   bubbleColumnOneCycle    as bubbleColumnLinear with one alpha sub-cycle
#                           (OpenFOAM v1912's sub-cycled time re-stores the
#                           phase fractions' old level, which the tutorial
#                           settings exercise; this case does not)
#   bubbleColumnSource      bubbleColumnOneCycle with fvOptions mass,
#                           momentum and energy sources of the air
#   bubbleColumnKEpsilon, bubbleColumnKOmegaSST, bubbleColumnLES
#                           phase turbulence: kEpsilon, kOmegaSST, and kEqn
#                           (water) with Smagorinsky (air)
#   bubbleColumnDispersion, bubbleColumnDispersionGosman
#                           bubbleColumnKEpsilon with turbulent dispersion
#   bubbleColumnLiftForces  lift and wall lubrication with the surface tension
#                           pair named (water and air); with
#                           bubbleColumnDispersionGosman it compares the
#                           phaseForces fields
#   bubbleColumnAdjustable  as bubbleColumnLinear with maxCo 0.1: the deltaT
#                           sequence must be identical
#   column3Phase            bubbleColumnLinear with a third phase (oil, a
#                           fifth of the liquid): all six ordered drag,
#                           virtual mass and heat transfer pairs, surface
#                           tension, a trace of air in the liquid; 0.02 s
#   column3PhasePartialElimination
#                           column3Phase with partialElimination yes
#   column3PhaseTransonic(Face)  column3Phase (pU and pUf) with transonic yes
#   column3PhaseLTS         column3Phase with local time stepping (localEuler,
#                           maxCo 0.04), three pseudo-steps
#   bubbleColumnLimitT      bubbleColumnLinear with phase limitTemperature options
#   column3PhaseStationary(PE)  column3Phase with a stationary oil bed
#                     (pureStationaryIsothermalPhaseModel), and with
#                     partialElimination; (PE)Face: with faceMomentum
#   column3PhaseDeposition  column3Phase with deposition of the oil onto
#                           the water (phaseTransfer)
#   column3PhaseLift        column3Phase with lift and wall lubrication on
#                           every pair
#   column3PhaseAttou       column3Phase with the AttouFerschneider drag
#   column3PhaseSpecies     column3Phase with a multi-component air (H2O)
#   column3PhaseIsothermal  column3PhaseSpecies with isothermal air and water
#   column3PhaseEvaporating column3PhaseSpecies with interface-composition
#                           phase change (water evaporating into the air),
#                           pU and faceMomentum
#   column3PhaseCompression column3Phase with interface compression
#   bubbleColumnCN, bubbleColumnCNOneCycle, column3PhaseCN
#                           bubbleColumnLinear (two or one alpha sub-cycles)
#                           and column3Phase with CrankNicolson 0.5
#   column3PhaseMRF         column3Phase with an MRF zone (omega 5) in the
#                           middle of the column; 0.06 s
#   wallBoiling1D_2phase, wallBoiling1D_3phase, wallBoiling1D_2phaseLinearTsub,
#   wallBoiling1D_2phaseKI
#                           the RAS wall-boiling tutorials
#                           (thermalPhaseChangeMultiphaseSystem; one and two
#                           boiling pairs), both walls heated, 4 ms (see
#                           nphaseBoilingCase)
#   bubbleColumnPolydisperseN
#                           the bubbleColumnPolydisperse tutorial as three
#                           phases with two velocity groups (see below)
#   mixerVessel2D           the four-phase MRF tutorial (water, oil, mercury,
#                           air; rotor zone at 10.472 rad/s), 3 steps of 1e-5
#                           (see the aliasing note below)
# The tutorial writes every 10 s, so each case sets its own write interval.
# The linear solvers are converged to 1e-13.
#
# Gates: every written time must agree within 1e-7 of each field's largest
# reference value (every phase's alpha, U, T and phi, p_rgh, p), with these
# exceptions. bubbleColumnLinear and bubbleColumnAdjustable: 5e-7, because
# v1912's sub-cycled alpha re-advection amplifies round-off. bubbleColumn:
# the energy starts uniform, and limitedLinear's limiter on a uniform field
# depends on the last bit of each value, so it is held to 1e-4 in the L2
# norm. column3Phase and column3PhaseLift: 3e-7 at 0.02 s; from there
# OpenFOAM's own result moves chaotically (a one-ulp change in the water
# density grows ~16x per step). column3PhaseCompression: 1e-6 at 0.01 s.
# VelaCFD runs with -strict (no ignored or unread settings).
#
# The Debian OpenFOAM v1912 build computes fvc::reconstruct with a defective
# tensor & vector product (in every odd cell the y component uses the new
# x). On the Cartesian columns the tensor is diagonal and nothing changes;
# on mixerVessel2D's curved mesh it drives OpenFOAM to blow up within a few
# steps. That case runs VelaCFD with VELA_EMULATE_V1912_ALIASING=1
# (validation only) over the first three steps, and a control run without
# it must differ.
#
# Must-fail controls: each comparison is repeated with the water density
# (rho0) raised by 0.1% in the VelaCFD copy, and that comparison must FAIL.
# A determinism gate runs bubbleColumnLinear twice with binary output and
# requires identical bytes; its control changes that density by one unit in
# the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/reacting_multiphase_euler_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reacting_multiphase_euler_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
APP=reactingMultiphaseEulerFoam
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

# columnCase dst endTime writeInterval [three-phase [mrf]]
columnCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/laminar/bubbleColumn" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && { [ ! -f 0/alpha.air.orig ] || cp 0/alpha.air.orig 0/alpha.air; } &&
        { [ ! -f 0/alpha.water.orig ] || cp 0/alpha.water.orig 0/alpha.water; }) || { echo "$c: case copy failed"; exit 1; }
    [ -z "${4:-}" ] || threePhase "$c" "${5:-}"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && { [ -z "${5:-}" ] || of topoSet > log.topoSet 2>&1; } &&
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
}
# threePhase case-dir [mrf]: turns a bubbleColumn copy (before setFields)
# into an air/water/oil column (oil as a fifth of the water), optionally
# with an MRF zone in its middle.
threePhase() {
    local c=$1 f src p
    for f in alpha U T; do
        src=$c/0/$f.water; [ ! -f "$src.orig" ] || src=$src.orig
        sed -e 's/water/oil/g' "$src" > "$c/0/$f.oil"
    done
    # The oil enters with none at the inlet, and as a fifth of the water's
    # initial column.
    sed -i '/inlet/,/}/ s/uniform 0.5;/uniform 0;/' "$c/0/alpha.oil"
    sed -i 's/volScalarFieldValue alpha.water 0$/volScalarFieldValue alpha.water 0\n    volScalarFieldValue alpha.oil 0/;
            s/volScalarFieldValue alpha.water 1$/volScalarFieldValue alpha.water 0.79\n            volScalarFieldValue alpha.oil 0.2/' \
        "$c/system/setFieldsDict"
    # A trace of air in the liquid: where a fraction is exactly zero, v1912's
    # dilatation terms (divU/max(alpha, 1e-4)) amplify the round-off of
    # that phase's divU.
    sed -i 's/volScalarFieldValue alpha.air 0$/volScalarFieldValue alpha.air 0.01/' "$c/system/setFieldsDict"
    grep -q "alpha.oil 0.2" "$c/system/setFieldsDict" && grep -q "alpha.air 0.01" "$c/system/setFieldsDict" ||
        { echo "$c: setFieldsDict edit failed"; exit 1; }
    sed -i 's/^\( *div(phir,alpha.air,alpha.water) *Gauss vanLeer;\)$/\1\n    div(phi,alpha.oil) Gauss vanLeer;\n    "div\\(phir,alpha.*,alpha.oil\\)" Gauss vanLeer;\n    "div\\(phir,alpha.oil,alpha.*\\)" Gauss vanLeer;/' "$c/system/fvSchemes"
    grep -q "div(phi,alpha.oil)" "$c/system/fvSchemes" || { echo "$c: fvSchemes edit failed"; exit 1; }
    cp "$c/constant/turbulenceProperties.water" "$c/constant/turbulenceProperties.oil"
    sed -e 's/molWeight *18;/molWeight   160;/; s/rho0 *1027;/rho0        900;/; s/Cv *4195;/Cv          2000;/;
            s/mu *3.645e-4;/mu          5e-4;/; s/Pr *2.289;/Pr          5;/' \
        "$c/constant/thermophysicalProperties.water" > "$c/constant/thermophysicalProperties.oil"
    grep -q "rho0        900;" "$c/constant/thermophysicalProperties.oil" || { echo "$c: oil thermo edit failed"; exit 1; }
    local blend=""
    for p in air water oil; do
        blend="$blend        minFullyContinuousAlpha.$p 0.7;\n        minPartlyContinuousAlpha.$p 0.5;\n"
    done
    sn() { printf '    (%s in %s)\n    {\n        type SchillerNaumann;\n        residualRe 1e-3;\n        swarmCorrection { type none; }\n    }\n' "$1" "$2"; }
    vm() { printf '    (%s in %s)\n    {\n        type constantCoefficient;\n        Cvm 0.5;\n    }\n' "$1" "$2"; }
    ht() { printf '    (%s in %s)\n    {\n        type RanzMarshall;\n        residualAlpha 1e-4;\n    }\n' "$1" "$2"; }
    st() { printf '    (%s and %s)\n    {\n        type constant;\n        sigma %s;\n    }\n' "$1" "$2" "$3"; }
    {
        printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    location "constant";\n    object phaseProperties;\n}\n\n'
        printf 'type basicMultiphaseSystem;\n\nphases (air water oil);\n\n'
        printf 'air\n{\n    type purePhaseModel;\n    diameterModel isothermal;\n    isothermalCoeffs { d0 3e-3; p0 1e5; }\n    residualAlpha 1e-6;\n}\n\n'
        printf 'water\n{\n    type purePhaseModel;\n    diameterModel constant;\n    constantCoeffs { d 1e-4; }\n    residualAlpha 1e-6;\n}\n\n'
        printf 'oil\n{\n    type purePhaseModel;\n    diameterModel constant;\n    constantCoeffs { d 5e-4; }\n    residualAlpha 1e-6;\n}\n\n'
        printf 'blending\n{\n    default\n    {\n        type linear;\n%b    }\n}\n\n' "$blend"
        printf 'surfaceTension\n(\n'; st air water 0.07; st air oil 0.03; st water oil 0.02; printf ');\n\n'
        printf 'interfaceCompression\n(\n    (air and water) 0\n    (air and oil) 0\n    (water and oil) 0\n);\n\n'
        printf 'aspectRatio\n(\n);\n\n'
        printf 'drag\n(\n'; sn air water; sn water air; sn air oil; sn oil air; sn oil water; sn water oil
        printf '    (air and water)\n    {\n        type segregated;\n        m 0.5;\n        n 8;\n        swarmCorrection { type none; }\n    }\n);\n\n'
        printf 'virtualMass\n(\n'; vm air water; vm air oil; vm oil water; printf ');\n\n'
        printf 'heatTransfer\n(\n'; ht air water; ht water air; ht air oil; ht oil air; ht oil water; ht water oil; printf ');\n\n'
        printf 'phaseTransfer\n(\n);\n\nlift\n(\n);\n\nwallLubrication\n(\n);\n\nturbulentDispersion\n(\n);\n\n'
        printf 'pMin 10000;\n'
    } > "$c/constant/phaseProperties"
    if [ -n "${2:-}" ]; then
        printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object topoSetDict;\n}\n\nactions\n(\n    { name rotor; type cellSet; action new; source boxToCell; box (0.03 0.2 -1) (0.12 0.5 1); }\n    { name rotor; type cellZoneSet; action new; source setToCellZone; set rotor; }\n);\n' > "$c/system/topoSetDict"
        printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    location "constant";\n    object MRFProperties;\n}\n\nMRF1\n{\n    cellZone rotor;\n    active yes;\n    nonRotatingPatches ();\n    origin (0.075 0.35 0);\n    axis (0 0 1);\n    omega constant 5;\n}\n' > "$c/constant/MRFProperties"
    fi
}
setTable() {  # file key body: replace the table "key ( ... );"
    python3 -c 'import re,sys; f,k,b=sys.argv[1:4]; s=open(f).read(); t=re.sub(r"\n"+k+r"\n\(.*?\n\);", lambda m: "\n"+k+"\n(\n"+b+"\n);", s, count=1, flags=re.S); assert t!=s, k; open(f,"w").write(t)' "$1" "$2" "$3"
}
setEmptyTable() {  # file key body: fill the empty table "key ();"
    python3 -c 'import re,sys; f,k,b=sys.argv[1:4]; s=open(f).read(); t=re.sub(r"\n"+k+r"\s*\(\s*\);", lambda m: "\n"+k+"\n(\n"+b+"\n);", s, count=1); assert t!=s, k; open(f,"w").write(t)' "$1" "$2" "$3"
}
wallDistMeshWave() { printf '\nwallDist\n{\n    method meshWave;\n    nRequired yes;\n}\n' >> "$1/system/fvSchemes"; }
linearEnergy() {
    sed -i 's/Gauss limitedLinear 1;/Gauss linear;/' "$1/system/fvSchemes"
    ! grep -q "limitedLinear 1;" "$1/system/fvSchemes" || { echo "$1: linearEnergy edit failed"; exit 1; }
}

# phaseForces function objects for the given phases (the force fields are
# compared like the solution fields).
phaseForcesFOs() {  # case phases...
    local c=$1 ph
    shift
    {
        echo "functions"
        echo "{"
        for ph in "$@"; do
            echo "    forces_$ph { type phaseForces; libs (reactingEulerFoamFunctionObjects); phase $ph; writeControl writeTime; }"
        done
        echo "}"
    } >> "$c/system/controlDict"
}
forceFields() {  # "phases" model names
    local m ph out=""
    for m in "${@:2}"; do for ph in $1; do out+="${m}Force.$ph "; done; done
    echo "$out"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A gate fieldsOf velaEnv ctrlOf tfileOf ofpre

columnCase "$WORK/bubbleColumn" 0.1 0.025
cases+=("bubbleColumn 0.1")
# limitedLinear on the uniform initial energy follows the last bit of each
# value, and v1912's repeated alpha re-advection amplifies it: ~4e-5 in L2,
# flat in time; the density control below is ~9e-4.
gate[bubbleColumn]="--l2:1e-4"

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

# bubbleColumnCyclic: cyclic side walls (euler_cyclic_variant.py: the walls
# patch becomes the cyclic pair left/right), 0.02 s; also with faceMomentum
# (bubbleColumnCyclicFace, below).
c="$WORK/bubbleColumnCyclic"
columnCase "$c" 0.02 0.01
linearEnergy "$c"
python3 "$HERE/euler_cyclic_variant.py" "$c" && (cd "$c" && blockMesh > log.blockMesh 2>&1) ||
    { echo "$c: cyclic variant failed"; exit 1; }
cases+=("bubbleColumnCyclic 0.02")

# bubbleColumnAMI: as bubbleColumnCyclic with the walls kept and the column
# cut in two by a conformal cyclicAMI pair at x = 0.072 (ami_cut.sh): no
# ddt flux correction on the AMI faces, as v1912.
c="$WORK/bubbleColumnAMI"
columnCase "$c" 0.02 0.01
linearEnergy "$c"
bash "$HERE/ami_cut.sh" "$c" 0.072 0.0015 || exit 1
cases+=("bubbleColumnAMI 0.02")
# bubbleColumnSymmetry: the left side wall as a symmetryPlane
# (euler_cyclic_variant.py --symmetry; v1912 mirrors H and HbyA there, so no
# flux), 0.02 s; also with faceMomentum (bubbleColumnSymmetryFace, below).
c="$WORK/bubbleColumnSymmetry"
columnCase "$c" 0.02 0.01
linearEnergy "$c"
python3 "$HERE/euler_cyclic_variant.py" --symmetry "$c" && (cd "$c" && blockMesh > log.blockMesh 2>&1) ||
    { echo "$c: symmetry variant failed"; exit 1; }
cases+=("bubbleColumnSymmetry 0.02")
# Round-off growth, not a gap: one ulp more water density (rho0 1027 +
# 2.3e-13) moves OpenFOAM v1912's own U.air by 7.5e-8 at 0.02 s (1.8e-8 at
# 0.01 s), and Vela's results at 1, 2 and 4 threads (different summation
# orders) lie 4e-8, 1.6e-7 and 4e-8 from the reference. The must-fail
# control (0.1% water density) is 1e-5 off in alpha.
gate[bubbleColumnSymmetry]=5e-7
# v1912 re-advects alpha from the previous outer corrector on every
# sub-cycle (see the header), which amplifies round-off: phi.water and
# U.water sit near 1e-7 relative with 2 sub-cycles, 2e-9 with one.
gate[bubbleColumnLinear]=5e-7

c="$WORK/bubbleColumnAdjustable"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry maxCo -set 0.1 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
cases+=("bubbleColumnAdjustable 0.1")
gate[bubbleColumnAdjustable]=5e-7

c="$WORK/bubbleColumnOneCycle"
columnCase "$c" 0.1 0.025
linearEnergy "$c"
sed -i 's/nAlphaSubCycles 2;/nAlphaSubCycles 1;/' "$c/system/fvSolution"
grep -q "nAlphaSubCycles 1;" "$c/system/fvSolution" || { echo "$c: sub-cycle edit failed"; exit 1; }
cases+=("bubbleColumnOneCycle 0.1")

# fvOptions: semi-implicit mass, momentum and energy sources of the air at
# one point (pEqnComp, continuity error, UEqn, EEqn).
c2="$WORK/bubbleColumnSource"
rm -rf "$c2"
cp -r "$c" "$c2"
cat > "$c2/constant/fvOptions" <<'EOF2'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvOptions;
}

injector1
{
    timeStart       0;
    duration        500;
    selectionMode   points;
    points          ((0.075 0.3 0.05));
}

options
{
    massSource1
    {
        type            scalarSemiImplicitSource;
        $injector1;
        volumeMode      absolute;
        injectionRateSuSp { thermo:rho.air (1e-4 0); }
    }
    momentumSource1
    {
        type            vectorSemiImplicitSource;
        $injector1;
        volumeMode      absolute;
        injectionRateSuSp { U.air ((0 1e-3 0) 0); }
    }
    energySource1
    {
        type            scalarSemiImplicitSource;
        $injector1;
        volumeMode      absolute;
        injectionRateSuSp { e.air (30 0); }
    }
}
EOF2
cases+=("bubbleColumnSource 0.1")

# Crank-Nicolson 0.5 (0.9 makes the column unstable in OpenFOAM itself):
# every ddt term of the phase models, the pressure equation and dpdt keeps
# a ddt0 field. With two sub-cycles every store of alpha's old level (one
# per sub-cycle, one at clip) also moves it to the old-old level, so the
# off-centring sees the result of sub-cycle n - 1; bubbleColumnCNOneCycle
# and column3PhaseCN take one sub-cycle and three phases.
# (The cases below copy "$c", bubbleColumnOneCycle, so this loop uses cn.)
for n in bubbleColumnCN bubbleColumnCNOneCycle; do
    cn="$WORK/$n"
    columnCase "$cn" 0.1 0.025
    linearEnergy "$cn"
    fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$cn/system/fvSchemes"
    cases+=("$n 0.1")
    gate[$n]=1e-6
done
# Two sub-cycles amplify round-off: OpenFOAM against itself with the p_rgh
# tolerance at 1e-15 instead of 1e-13 differs by 5e-6 in U.air (max) and
# 8e-7 in L2 at 0.05 s; VelaCFD is 1.1e-6 in L2 (one sub-cycle: 2e-8 max).
gate[bubbleColumnCN]="--l2:5e-6"
sed -i 's/nAlphaSubCycles 2;/nAlphaSubCycles 1;/' "$WORK/bubbleColumnCNOneCycle/system/fvSolution"
grep -q "nAlphaSubCycles 1;" "$WORK/bubbleColumnCNOneCycle/system/fvSolution" ||
    { echo "bubbleColumnCNOneCycle: sub-cycle edit failed"; exit 1; }

# Phase turbulence (v1912's N-phase library: kEpsilon, kOmegaSST,
# Smagorinsky, kEqn): bubbleColumnOneCycle with the k, epsilon, nut and
# alphat fields of reactingTwoPhaseEulerFoam's RAS (or LES) bubbleColumn
# tutorial, the fractions held within [0.01, 0.99] (the per-phase k
# equations vanish with the fraction and OpenFOAM divides by zero where a
# phase is absent), six steps of 1e-3 s (the start is violent: one ULP
# moves OpenFOAM's own air velocity by 1e-7 after four steps of 5e-3 s).
for v in KEpsilon KOmegaSST LES; do
    c2="$WORK/bubbleColumn$v"
    rm -rf "$c2"
    cp -r "$c" "$c2"
    src=$TUT/multiphase/reactingTwoPhaseEulerFoam/RAS/bubbleColumn
    [ $v != LES ] || src=$TUT/multiphase/reactingTwoPhaseEulerFoam/LES/bubbleColumn
    fs="k epsilon nut alphat"
    [ $v != LES ] || fs="k nut alphat"
    for f in $fs; do cp "$src"/0/$f.air "$src"/0/$f.water "$c2/0/"; done
    cp "$src"/constant/turbulenceProperties.* "$c2/constant/"
    chmod -R u+w "$c2"
    if [ $v = LES ]; then
        python3 "$HERE/euler_turbulence_variant.py" kEqn "$c2"
    else
        sed -i 's/^\( *RASModel  *\)mixtureKEpsilon;.*/\1kEpsilon;/' "$c2"/constant/turbulenceProperties.*
        [ "$(cat "$c2"/constant/turbulenceProperties.* | grep -c 'RASModel  *kEpsilon;')" = 2 ] ||
            { echo "$c2: RASModel edit failed"; exit 1; }
        python3 "$HERE/euler_turbulence_variant.py" clamp "$c2"
    fi
    sed -i 's/^\( *"div\\(\\(\\(\\(alpha\)/    "div\\(alphaRhoPhi.*,(k|epsilon).*\\)"  Gauss linear;\n\1/' "$c2/system/fvSchemes"
    grep -q 'alphaRhoPhi.\*,(k|epsilon)' "$c2/system/fvSchemes" || { echo "$c2: k scheme edit failed"; exit 1; }
    fd -entry 'solvers/"(k|epsilon).*"' -set "$tight" "$c2/system/fvSolution"
    [ $v != KOmegaSST ] || python3 "$HERE/euler_turbulence_variant.py" kOmegaSST "$c2"
    fd -entry deltaT -set 1e-3 "$c2/system/controlDict"
    fd -entry endTime -set 0.006 "$c2/system/controlDict"
    fd -entry writeInterval -set 0.003 "$c2/system/controlDict"
    cases+=("bubbleColumn$v 0.006")
done
fieldsOf[bubbleColumnKEpsilon]="alpha.air alpha.water p_rgh p U.air U.water T.air T.water phi.air phi.water k.air k.water epsilon.air epsilon.water nut.air nut.water alphat.air alphat.water"
fieldsOf[bubbleColumnKOmegaSST]="alpha.air alpha.water p_rgh p U.air U.water T.air T.water phi.air phi.water k.air k.water omega.air omega.water nut.air nut.water alphat.air alphat.water"
# Turbulent dispersion on bubbleColumnKEpsilon: Burns (air in water) with
# LopezDeBertodano (water in air), and Gosman (air in water) with
# constantCoefficient (water in air) listed first.
for td in Dispersion DispersionGosman; do
    c2="$WORK/bubbleColumn$td"
    rm -rf "$c2"
    cp -r "$WORK/bubbleColumnKEpsilon" "$c2"
    cases+=("bubbleColumn$td 0.006")
done
setEmptyTable "$WORK/bubbleColumnDispersion/constant/phaseProperties" turbulentDispersion \
    '    (air in water) { type Burns; sigma 0.7; residualAlpha 1e-3; }
    (water in air) { type LopezDeBertodano; Ctd 0.5; }'
setEmptyTable "$WORK/bubbleColumnDispersionGosman/constant/phaseProperties" turbulentDispersion \
    '    (water in air) { type constantCoefficient; Ctd 1.0; }
    (air in water) { type Gosman; sigma 0.7; }'
fieldsOf[bubbleColumnDispersion]=${fieldsOf[bubbleColumnKEpsilon]}
fieldsOf[bubbleColumnDispersionGosman]="${fieldsOf[bubbleColumnKEpsilon]} $(forceFields "air water" drag virtualMass turbulentDispersion)"
phaseForcesFOs "$WORK/bubbleColumnDispersionGosman" air water

# phaseForces with lift and wall lubrication, the surface tension pair named
# (water and air) so that the stored pair's first phase is the water (the
# lift and wall-lubrication fields keep the stored pair's orientation).
# OpenFOAM writes zero fields for a phase in more than one pair, so the
# function object is only compared on two-phase columns.
c="$WORK/bubbleColumnLiftForces"
columnCase "$c" 0.02 0.01
linearEnergy "$c"
wallDistMeshWave "$c"
sed -i 's/^    (air and water)$/    (water and air)/' "$c/constant/phaseProperties"
grep -q "^    (water and air)$" "$c/constant/phaseProperties" || { echo "$c: surfaceTension edit failed"; exit 1; }
setEmptyTable "$c/constant/phaseProperties" lift '    (air in water) { type Tomiyama; }
    (water in air) { type wallDamped; lift { type LegendreMagnaudet; residualRe 1e-3; } wallDamping { type sine; Cd 2; } }'
setEmptyTable "$c/constant/phaseProperties" wallLubrication '    (air in water) { type Frank; Cwd 10; Cwc 10; p 1.7; }
    (water in air) { type Tomiyama; Cwd 1; }'
phaseForcesFOs "$c" air water
cases+=("bubbleColumnLiftForces 0.02")
fieldsOf[bubbleColumnLiftForces]="alpha.air alpha.water p_rgh p U.air U.water T.air T.water phi.air phi.water $(forceFields "air water" drag virtualMass lift wallLubrication)"
fieldsOf[bubbleColumnLES]="alpha.air alpha.water p_rgh p U.air U.water T.air T.water phi.air phi.water k.water nut.air nut.water alphat.air alphat.water"

threeFields="alpha.air alpha.water alpha.oil alphas p_rgh p U.air U.water U.oil T.air T.water T.oil
    phi.air phi.water phi.oil"
c="$WORK/column3Phase"
columnCase "$c" 0.02 0.01 3
linearEnergy "$c"
cases+=("column3Phase 0.02")
# OpenFOAM's own round-off growth (see the header) puts U.air near 1e-7
# relative at 0.02 s; the density control is ~1e-3.
gate[column3Phase]=3e-7
fieldsOf[column3Phase]=$threeFields

# Crank-Nicolson 0.5 with three phases (virtual mass in several pairs).
c="$WORK/column3PhaseCN"
columnCase "$c" 0.02 0.01 3
linearEnergy "$c"
fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$c/system/fvSchemes"
cases+=("column3PhaseCN 0.02")
gate[column3PhaseCN]=1e-6
fieldsOf[column3PhaseCN]=$threeFields

# column3Phase with PIMPLE partialElimination (the drag system solved for
# the velocities and fluxes after the pressure corrector).
c="$WORK/column3PhasePartialElimination"
rm -rf "$c"
cp -r "$WORK/column3Phase" "$c"
fd -entry PIMPLE/partialElimination -set yes "$c/system/fvSolution"
cases+=("column3PhasePartialElimination 0.02")
gate[column3PhasePartialElimination]=3e-7
fieldsOf[column3PhasePartialElimination]=$threeFields

# Local time stepping (ddt localEuler, maxCo 0.04; see the reacting two-phase
# script). v1912 seeds maxPhi with the oriented mixture phi and takes max()
# with the unoriented |phi_i|, which aborts: OpenFOAM runs with the
# orientedType check disabled (as for the stationary cases below).
c="$WORK/column3PhaseLTS"
rm -rf "$c"
cp -r "$WORK/column3Phase" "$c"
sed -i 's/^\( *default  *\)Euler;/\1localEuler;/' "$c/system/fvSchemes"
grep -q localEuler "$c/system/fvSchemes" || { echo "$c: localEuler edit failed"; exit 1; }
fd -entry deltaT -set 1 "$c/system/controlDict"
fd -entry endTime -set 3 "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
fd -entry PIMPLE/maxCo -add 0.04 "$c/system/fvSolution"
fd -entry 'solvers/"e.*"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-30; relTol 0; maxIter 60; }' \
    "$c/system/fvSolution"
cases+=("column3PhaseLTS 3")
fieldsOf[column3PhaseLTS]=$threeFields

# PIMPLE transonic yes (pU and pUf): each compressible phase's part gains
# (alpha/rho)(div(phid, p_rgh) - Sp(div(phid), p_rgh)) inside correction(),
# relaxed as p_rgh; the pressure matrix is asymmetric.
for n in column3PhaseTransonic column3PhaseTransonicFace; do
    c="$WORK/$n"
    rm -rf "$c"
    cp -r "$WORK/column3Phase" "$c"
    fd -entry PIMPLE/transonic -add yes "$c/system/fvSolution"
    for f in p_rgh p_rghFinal; do
        fd -entry "solvers/$f" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
    done
    for ph in air water oil; do
        fd -entry "divSchemes/div(phid.$ph,p_rgh)" -add "Gauss upwind" "$c/system/fvSchemes"
    done
    fieldsOf[$n]=$threeFields
    gate[$n]=3e-7
done
cases+=("column3PhaseTransonic 0.02")
c="$WORK/column3PhaseTransonicFace"
fd -entry PIMPLE/faceMomentum -set yes "$c/system/fvSolution"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 0.005 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
cases+=("column3PhaseTransonicFace 0.01")

# v1912 cannot build a stationary phase next to moving ones:
# phaseSystem::calcPhi adds the stationary phase's zero flux (an unoriented
# field) to the oriented mixture flux, and orientedType's check aborts. That
# check only compares the fields' orientation flags (no values), so the
# stationary-phase OpenFOAM runs preload a shim that lets it pass.
mkdir -p "$WORK/shim"
printf '%s\n' 'extern "C" bool _ZN4Foam12orientedType9checkTypeERKS0_S2_(const void*, const void*) { return true; }' \
    > "$WORK/shim/oriented.cpp"
c++ -shared -fPIC -O2 -o "$WORK/shim/liboriented.so" "$WORK/shim/oriented.cpp"
ORIENTED_PRELOAD="$WORK/shim/liboriented.so"
ofpre[column3PhaseLTS]=$ORIENTED_PRELOAD

# column3Phase with a stationary oil (pureStationaryIsothermalPhaseModel):
# a fixed porous bed in the liquid. The moving phases' fractions are limited
# by the void fraction 1 - alpha.oil (MULES limit and limitSum with the oil's
# correction fixed), and the oil has no momentum equation (its U and phi are
# zero and not written) and no energy equation. (The anisothermal
# pureStationaryPhaseModel crashes v1912: EEqns.H binds a reference to the
# temporary its U() returns.)
c="$WORK/column3PhaseStationary"
rm -rf "$c"
cp -r "$WORK/column3Phase" "$c"
python3 -c 'import sys; f=sys.argv[1]; s=open(f).read(); o="oil\n{\n    type purePhaseModel;"; assert o in s; open(f,"w").write(s.replace(o, "oil\n{\n    type pureStationaryIsothermalPhaseModel;"))' "$c/constant/phaseProperties"
rm -f "$c/0/U.oil" "$c/constant/turbulenceProperties.oil"
# (the oil has no flux for an inletOutlet outlet to look up)
fd -entry boundaryField/outlet -set '{ type zeroGradient; }' "$c/0/alpha.oil"
fd -entry boundaryField/outlet -set '{ type zeroGradient; }' "$c/0/T.oil"
ofpre[column3PhaseStationary]=$ORIENTED_PRELOAD
cases+=("column3PhaseStationary 0.02")
gate[column3PhaseStationary]=3e-7
fieldsOf[column3PhaseStationary]="alpha.air alpha.water alpha.oil p_rgh p U.air U.water T.air T.water phi.air phi.water"
# ... with partialElimination (the stationary rows are not solved).
c="$WORK/column3PhaseStationaryPE"
rm -rf "$c"
cp -r "$WORK/column3PhaseStationary" "$c"
fd -entry PIMPLE/partialElimination -set yes "$c/system/fvSolution"
ofpre[column3PhaseStationaryPE]=$ORIENTED_PRELOAD
cases+=("column3PhaseStationaryPE 0.02")
gate[column3PhaseStationaryPE]=3e-7
fieldsOf[column3PhaseStationaryPE]=${fieldsOf[column3PhaseStationary]}
# ... with faceMomentum (pUf): the stationary oil has no face momentum
# equation (rAUf and phiHbyA zero). v1912's momentumTransferf() reads an
# unset UgradU for a stationary phase in a virtual mass pair, so this variant
# keeps only the air-water virtual mass (Vela refuses the others: v1912
# aborts on them). Ten steps of 1e-3 s, as the other
# faceMomentum columns.
c="$WORK/column3PhaseStationaryFace"
rm -rf "$c"
cp -r "$WORK/column3PhaseStationary" "$c"
python3 -c 'import re,sys; f=sys.argv[1]; s=open(f).read(); i=s.index("\nvirtualMass"); j=s.index("\n);", i); b=re.sub(r"\n *\((air in oil|oil in water)\)\s*\{[^}]*\}(?=\n|\Z)", "", s[i:j]); assert b.count("{")==1, b; open(f,"w").write(s[:i]+b+s[j:])' "$c/constant/phaseProperties"
fd -entry PIMPLE/faceMomentum -set yes "$c/system/fvSolution"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 0.005 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
ofpre[column3PhaseStationaryFace]=$ORIENTED_PRELOAD
cases+=("column3PhaseStationaryFace 0.01")
gate[column3PhaseStationaryFace]=3e-7
fieldsOf[column3PhaseStationaryFace]=${fieldsOf[column3PhaseStationary]}
# ... and with partialElimination (partialEliminationf skips the stationary rows).
c="$WORK/column3PhaseStationaryPEFace"
rm -rf "$c"
cp -r "$WORK/column3PhaseStationaryFace" "$c"
fd -entry PIMPLE/partialElimination -set yes "$c/system/fvSolution"
ofpre[column3PhaseStationaryPEFace]=$ORIENTED_PRELOAD
cases+=("column3PhaseStationaryPEFace 0.01")
gate[column3PhaseStationaryPEFace]=3e-7
fieldsOf[column3PhaseStationaryPEFace]=${fieldsOf[column3PhaseStationary]}

# column3Phase with deposition of the oil onto the water (phaseTransfer;
# PhaseTransferPhaseSystem). The table names the pair (oil and water) while
# the stored pair (from surfaceTension) is (water and oil): v1912's
# rDmdt(key) then flips the sign the momentum and energy equations see.
c="$WORK/column3PhaseDeposition"
columnCase "$c" 0.02 0.01 3
linearEnergy "$c"
setEmptyTable "$c/constant/phaseProperties" phaseTransfer "    (oil and water)
    {
        type deposition;
        droplet oil;
        surface water;
        efficiency 1;
    }"
cases+=("column3PhaseDeposition 0.02")
gate[column3PhaseDeposition]=3e-7
fieldsOf[column3PhaseDeposition]=$threeFields

# column3Phase with lift and wall lubrication on every pair: Tomiyama,
# constantCoefficient and cosine-damped LegendreMagnaudet lift; Antal,
# Frank and Tomiyama wall lubrication.
c="$WORK/column3PhaseLift"
columnCase "$c" 0.02 0.01 3
linearEnergy "$c"
wallDistMeshWave "$c"
setTable "$c/constant/phaseProperties" aspectRatio '    (air in water) { type constant; E0 1.0; }'
setTable "$c/constant/phaseProperties" lift '    (air in water) { type Tomiyama; }
    (air in oil) { type constantCoefficient; Cl 0.3; }
    (oil in water) { type wallDamped; lift { type LegendreMagnaudet; residualRe 1e-3; } wallDamping { type cosine; Cd 2; } }'
setTable "$c/constant/phaseProperties" wallLubrication '    (air in water) { type Antal; Cw1 -0.01; Cw2 0.05; }
    (air in oil) { type Frank; Cwd 10; Cwc 10; p 1.7; }
    (oil in water) { type Tomiyama; Cwd 1; }'
cases+=("column3PhaseLift 0.02")
gate[column3PhaseLift]=3e-7
fieldsOf[column3PhaseLift]=$threeFields

# column3Phase with the AttouFerschneider drag (gas air, liquid water,
# solid oil) on four ordered pairs covering all three of its pair forms
# (water in air keeps SchillerNaumann, air and water keeps segregated).
c="$WORK/column3PhaseAttou"
columnCase "$c" 0.02 0.01 3
linearEnergy "$c"
af='{ type AttouFerschneider; gas air; liquid water; solid oil; E1 180; E2 1.8; swarmCorrection { type none; } }'
setTable "$c/constant/phaseProperties" drag "    (air in water) $af
    (water in air) { type SchillerNaumann; residualRe 1e-3; swarmCorrection { type none; } }
    (air in oil) $af
    (oil in air) $af
    (oil in water) $af
    (air and water) { type segregated; m 0.5; n 8; swarmCorrection { type none; } }"
cases+=("column3PhaseAttou 0.02")
gate[column3PhaseAttou]=3e-7
fieldsOf[column3PhaseAttou]=$threeFields

# column3Phase with a multi-component air (air and H2O, the gas mixture of
# the reactingTwoPhaseEulerFoam bubbleColumnEvaporating tutorial) and a
# seeded vapour fraction: the species equation of a multiComponentPhaseModel
# in a multiphase system (euler_species_variant.py). With the variable gas
# density the column is chaotic sooner: a tighter p_rgh tolerance moves
# OpenFOAM's own U.air by 1.5e-7 relative at 0.01 s and 1e-5 at 0.02 s, so
# the case stops at 0.01 s.
c="$WORK/column3PhaseSpecies"
columnCase "$c" 0.01 0.005 3
linearEnergy "$c"
python3 "$HERE/euler_species_variant.py" "$c" "$TUT/multiphase/reactingTwoPhaseEulerFoam/laminar/bubbleColumnEvaporating"
cases+=("column3PhaseSpecies 0.01")
# OpenFOAM against itself with the pressure tolerance 1e-15 instead of 1e-13
# already moves U.water by 2.3e-7 at 0.01 s (Vela: 4.2e-7 to the reference,
# 1.9e-7 to the tighter run).
gate[column3PhaseSpecies]=1e-6
fieldsOf[column3PhaseSpecies]="$threeFields H2O.air air.air"

# column3PhaseSpecies with isothermal phase models: the air a
# multiComponentIsothermalPhaseModel, the water a pureIsothermalPhaseModel
# (no energy equations; their temperatures stay at the start values while
# the oil exchanges heat with them).
c="$WORK/column3PhaseIsothermal"
rm -rf "$c"
cp -r "$WORK/column3PhaseSpecies" "$c"
sed -i 's/type multiComponentPhaseModel;/type multiComponentIsothermalPhaseModel;/' "$c/constant/phaseProperties"
python3 - "$c/constant/phaseProperties" <<'EOP'
import re, sys
f = sys.argv[1]
s = open(f).read()
t = re.sub(r"(\nwater\n\{\n\s*type\s+)purePhaseModel;", r"\1pureIsothermalPhaseModel;", s, count=1)
assert t != s and t.count("IsothermalPhaseModel") == 2
open(f, "w").write(t)
EOP
cases+=("column3PhaseIsothermal 0.01")
gate[column3PhaseIsothermal]=3e-7
fieldsOf[column3PhaseIsothermal]="$threeFields H2O.air air.air"

# column3PhaseSpecies as an interfaceCompositionPhaseChangeMultiphaseSystem
# (euler_species_variant.py evaporating): two-resistance heat transfer on
# all three pairs, saturated H2O (Arden Buck) on the air side of the
# air-water pair, so the water evaporates into the unsaturated air; traces
# of 0.01 of every phase everywhere. 6 steps of 1e-3 s, pU and faceMomentum:
# the evaporation drives the gas to 20 m/s within two steps, and from there
# the column is chaotic (a tighter Yi tolerance moves OpenFOAM's own U.air
# by 2e-8 relative at 0.008 s and 4e-7 at 0.01 s).
c="$WORK/column3PhaseEvaporating"
columnCase "$c" 0.006 0.002 3
linearEnergy "$c"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
python3 "$HERE/euler_species_variant.py" "$c" "$TUT/multiphase/reactingTwoPhaseEulerFoam/laminar/bubbleColumnEvaporating" evaporating
cases+=("column3PhaseEvaporating 0.006")
fieldsOf[column3PhaseEvaporating]="$threeFields H2O.air air.air"
rm -rf "$WORK/column3PhaseEvaporatingFace"
cp -r "$c" "$WORK/column3PhaseEvaporatingFace"
fd -entry PIMPLE/faceMomentum -set yes "$WORK/column3PhaseEvaporatingFace/system/fvSolution"
cases+=("column3PhaseEvaporatingFace 0.006")
fieldsOf[column3PhaseEvaporatingFace]="$threeFields H2O.air air.air"

# The other v1912 drag models, the Tomiyama swarm correction and the aspect
# ratio models on the two-phase column (interfacial_variant.py a, b, d, f),
# with Tomiyama lift on the bubbles in A and B.
# F (Lamb virtual mass, spherical/constantNu heat transfer, hyperbolic
# blending) runs 0.01 s: by 0.02 s a tighter p_rgh tolerance moves
# OpenFOAM's own velocities by 2e-6.
for v in A B D F; do
    c="$WORK/bubbleColumnDrag$v"
    tEnd=0.02
    [ $v != F ] || tEnd=0.01
    columnCase "$c" $tEnd 0.005
    linearEnergy "$c"
    wallDistMeshWave "$c"
    python3 "$HERE/interfacial_variant.py" "$(echo "$v" | tr '[:upper:]' '[:lower:]')" "$c"
    sed -i '/^lift$/{n;s/^();$/(\n);/}' "$c/constant/phaseProperties"
    case $v in A | B) setTable "$c/constant/phaseProperties" lift '    (air in water) { type Tomiyama; }' ;; esac
    cases+=("bubbleColumnDrag$v $tEnd")
done

# column3Phase with interface compression (cAlpha 0.5 air/water, 1
# water/oil), two steps: compression sharpens OpenFOAM's own round-off
# growth (one ulp of the water density moves its fractions by 2e-8 after
# two steps and 7e-7 after four), so it is held to 1e-6 at t = 0.01.
c="$WORK/column3PhaseCompression"
columnCase "$c" 0.01 0.005 3
linearEnergy "$c"
setTable "$c/constant/phaseProperties" interfaceCompression '    (air and water) 0.5
    (air and oil) 0
    (water and oil) 1'
cases+=("column3PhaseCompression 0.01")
gate[column3PhaseCompression]=1e-6
fieldsOf[column3PhaseCompression]=$threeFields

c="$WORK/column3PhaseMRF"
columnCase "$c" 0.06 0.02 3 mrf
linearEnergy "$c"
cases+=("column3PhaseMRF 0.06")
fieldsOf[column3PhaseMRF]=$threeFields

c="$WORK/mixerVessel2D"
rm -rf "$c"
cp -r "$TUT/multiphase/$APP/laminar/mixerVessel2D" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.*
(cd "$c" && m4 system/blockMeshDict.m4 > system/blockMeshDict && blockMesh > log.blockMesh 2>&1 &&
    of topoSet > log.topoSet 2>&1 && of setsToZones -noFlipMap > log.setsToZones 2>&1) ||
    { echo "$c: case generation failed"; exit 1; }
fd -entry endTime -set 3e-05 "$c/system/controlDict"
fd -entry deltaT -set 1e-05 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
tightGAMG='{ solver GAMG; smoother GaussSeidel; tolerance 1e-13; relTol 0; maxIter 1000; }'
for s in p_rgh p_rghFinal '"pcorr.*"'; do fd -entry "solvers/$s" -set "$tightGAMG" "$c/system/fvSolution"; done
fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
fd -entry 'solvers/"e.*"' -set "$tight" "$c/system/fvSolution"
cases+=("mixerVessel2D 3e-05")
fieldsOf[mixerVessel2D]="alpha.water alpha.oil alpha.mercury alpha.air p_rgh p
    U.water U.oil U.mercury U.air T.water T.oil T.mercury T.air phi.water phi.oil phi.mercury phi.air"
velaEnv[mixerVessel2D]="VELA_EMULATE_V1912_ALIASING=1"

# Wall boiling (thermalPhaseChangeMultiphaseSystem, RAS tutorials): both
# walls heated (q 5e5, the tutorials' second stage) from t = 0 with a seeded
# vapour fraction (exact-zero fractions amplify round-off) and every phase
# at the saturation temperature (373 K; the tutorials' subcooled 368 K
# condenses the seeded vapour to nothing within a few cells and drives
# OpenFOAM's own vapour temperature negative), 40 steps of 1e-4 s (in the
# next millisecond the wall boiling switches on along the wall, and that
# switch amplifies round-off by orders of magnitude). Energy solves take a fixed 40 sweeps (the codes normalise the
# residual of the nearly uniform water energy differently), convection is
# linear (limitedLinear switches on round-off in uniform fields), and the
# settings neither code reads are removed (-strict).
# nphaseBoilingCase name tutorial vapour-phases fields
nphaseBoilingCase() {
    local c="$WORK/$1" w v
    rm -rf "$c"
    cp -r "$TUT/multiphase/$APP/RAS/$2" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry endTime -set 0.004 "$c/system/controlDict"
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
    fd -entry 'solvers/"(k|epsilon).*"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(e|h).*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-30; relTol 0; maxIter 40; minIter 1; }' "$c/system/fvSolution"
    sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/; s/Gauss limitedLinear 1;/Gauss linear;/' "$c/system/fvSchemes"
    for w in wall1 wall2; do
        fd -entry "boundaryField/$w/q" -set "uniform 5e5" "$c/0/T.liquid"
        fd -entry "boundaryField/$w/phase" -remove "$c/0/T.liquid"
    done
    sed -i 's/uniform 368;/uniform 373;/g' "$c"/0/T.*
    # A constant saturation model reads no function1 settings.
    if foamDictionary -entry saturationModel/function "$c/constant/phaseProperties" > /dev/null 2>&1; then
        fd -entry saturationModel/function -remove "$c/constant/phaseProperties"
        fd -entry saturationModel/functionCoeffs -remove "$c/constant/phaseProperties"
    fi
    # Pure phases read no Sc (the 3-phase tutorial's liquid has one).
    if foamDictionary -entry liquid/Sc "$c/constant/phaseProperties" > /dev/null 2>&1; then
        fd -entry liquid/Sc -remove "$c/constant/phaseProperties"
    fi
    # phaseFraction partitioning reads no alphaCrit.
    sed -i '/type *phaseFraction;/{n;/alphaCrit/d}' "$c"/0/alphat.*
    for v in $3; do
        fd -entry internalField -set 'uniform 0.01' "$c/0/alpha.$v"
        fd -entry boundaryField/inlet/value -set 'uniform 0.01' "$c/0/alpha.$v"
    done
    w=$(awk -v n="$(echo $3 | wc -w)" 'BEGIN { printf "%.2f", 1 - 0.01 * n }')
    fd -entry internalField -set "uniform $w" "$c/0/alpha.liquid"
    fd -entry boundaryField/inlet/value -set "uniform $w" "$c/0/alpha.liquid"
    cases+=("$1 0.004")
    fieldsOf[$1]=$4
    ctrlOf[$1]='s/^\( *rho  *\)959;/\1960;/'
    tfileOf[$1]=constant/thermophysicalProperties.liquid
}
nphaseBoilingCase wallBoiling1D_2phase wallBoiling1D_2phase gas \
    "alpha.gas alpha.liquid p_rgh p U.gas U.liquid T.gas T.liquid phi.gas phi.liquid
    k.liquid epsilon.liquid nut.liquid alphat.liquid
    iDmdt.gasAndLiquid wDmdt.gasAndLiquid wMDotL.gasAndLiquid Tf.gasAndLiquid"
# ... with the steam's diameter from the water's subcooling (linearTsub,
# d1 0.1 mm at Tsub 2 K and d2 1 mm at -2 K: 0.45 mm at saturation),
# recomputed after every energy corrector (fluid.correct() in EEqns.H).
nphaseBoilingCase wallBoiling1D_2phaseLinearTsub wallBoiling1D_2phase gas \
    "alpha.gas alpha.liquid p_rgh p U.gas U.liquid T.gas T.liquid phi.gas phi.liquid
    k.liquid epsilon.liquid nut.liquid alphat.liquid d.gas
    iDmdt.gasAndLiquid wDmdt.gasAndLiquid wMDotL.gasAndLiquid Tf.gasAndLiquid"
fd -entry gas/diameterModel -set linearTsub "$WORK/wallBoiling1D_2phaseLinearTsub/constant/phaseProperties"
fd -entry gas/constantCoeffs -remove "$WORK/wallBoiling1D_2phaseLinearTsub/constant/phaseProperties"
fd -entry gas/linearTsubCoeffs -set '{ liquidPhase liquid; d1 1e-4; Tsub1 2; d2 1e-3; Tsub2 -2; }' \
    "$WORK/wallBoiling1D_2phaseLinearTsub/constant/phaseProperties"
# The interface mass transfer is near saturation round-off in step 1: OpenFOAM
# against itself with every tolerance at 1e-15 moves iDmdt by 1.1e-7 at
# 0.001 s (Vela 2.4e-7), and both settle to ~1e-8 by 0.002 s.
gate[wallBoiling1D_2phaseLinearTsub]=1e-6
# ... with the KocamustafaogullariIshii departure diameter (contact angle
# 45 degrees, the pair's surface tension 0.07 N/m).
nphaseBoilingCase wallBoiling1D_2phaseKI wallBoiling1D_2phase gas "${fieldsOf[wallBoiling1D_2phase]}"
sed -i 's/type  *TolubinskiKostanchuk;/type KocamustafaogullariIshii; phi 45;/' "$WORK/wallBoiling1D_2phaseKI/0/alphat.liquid"
[ "$(grep -c KocamustafaogullariIshii "$WORK/wallBoiling1D_2phaseKI/0/alphat.liquid")" = 2 ] ||
    { echo "wallBoiling1D_2phaseKI: departure model edit failed"; exit 1; }
# ... with a population balance of the steam
# (thermalPhaseChangePopulationBalanceMultiphaseSystem: phaseChange drift,
# wallBoiling nucleation; tests/multiphase/wallboiling_polydisperse.py).
nphaseBoilingCase wallBoiling1D_2phasePolydisperse wallBoiling1D_2phase gas \
    "alpha.gas alpha.liquid p_rgh p U.gas U.liquid T.gas T.liquid phi.gas phi.liquid
    k.liquid epsilon.liquid nut.liquid alphat.liquid
    iDmdt.gasAndLiquid wDmdt.gasAndLiquid wMDotL.gasAndLiquid Tf.gasAndLiquid
    d.gas $(for i in $(seq 0 9); do printf 'f%d.gas.bubbles ' "$i"; done)"
python3 "$HERE/wallboiling_polydisperse.py" "$WORK/wallBoiling1D_2phasePolydisperse"
# The interface temperature sits on the saturation temperature to the last
# bit, so its round-off moves iDmdt by 1e-11 relative in the first step; the
# boiling start amplifies that to ~1e-7 by the third step (then it holds):
# 3e-7.
gate[wallBoiling1D_2phasePolydisperse]=3e-7
nphaseBoilingCase wallBoiling1D_3phase wallBoiling1D_3phase "gas gas2" \
    "alpha.gas alpha.gas2 alpha.liquid p_rgh p U.gas U.gas2 U.liquid T.gas T.gas2 T.liquid
    phi.gas phi.gas2 phi.liquid k.liquid epsilon.liquid nut.liquid alphat.liquid
    iDmdt.gasAndLiquid wDmdt.gasAndLiquid wMDotL.gasAndLiquid Tf.gasAndLiquid
    iDmdt.gas2AndLiquid wDmdt.gas2AndLiquid wMDotL.gas2AndLiquid Tf.gas2AndLiquid"
# ... with both vapour phases velocity groups of one population balance
# (gas the smaller five size groups, gas2 the larger five): bubbles drifting
# across the boundary carry mass between them (pDmdt of (gas and gas2), in
# the momentum, energy and pressure equations alongside the phase change).
nphaseBoilingCase wallBoiling1D_3phasePolydisperse wallBoiling1D_3phase "gas gas2" \
    "alpha.gas alpha.gas2 alpha.liquid p_rgh p U.gas U.gas2 U.liquid T.gas T.gas2 T.liquid
    phi.gas phi.gas2 phi.liquid k.liquid epsilon.liquid nut.liquid alphat.liquid
    iDmdt.gasAndLiquid wDmdt.gasAndLiquid wMDotL.gasAndLiquid Tf.gasAndLiquid
    iDmdt.gas2AndLiquid Tf.gas2AndLiquid pDmdt.gasAndGas2 d.gas d.gas2
    $(for i in $(seq 0 4); do printf 'f%d.gas.bubbles ' "$i"; done)
    $(for i in $(seq 5 9); do printf 'f%d.gas2.bubbles ' "$i"; done)"
python3 "$HERE/wallboiling_polydisperse.py" "$WORK/wallBoiling1D_3phasePolydisperse"
# Three steps: the interface temperatures sit on the saturation temperature
# to the last bit, and the round-off moves iDmdt by ~1e-9 within the first
# step; drift and pDmdt carry it into every field, ~1e-7 by the third step
# and 1e-5 by the tenth (a 3e-10 K change of OpenFOAM's own initial gas2
# temperature moves its iDmdt by 1e-6).
fd -entry endTime -set 0.0003 "$WORK/wallBoiling1D_3phasePolydisperse/system/controlDict"
fd -entry writeInterval -set 1 "$WORK/wallBoiling1D_3phasePolydisperse/system/controlDict"
cases[${#cases[@]}-1]="wallBoiling1D_3phasePolydisperse 0.0003"
gate[wallBoiling1D_3phasePolydisperse]=3e-7

# faceMomentum yes variants (pUf/UEqns.H and pUf/pEqn.H): face drag and
# virtual mass, face lift, turbulent dispersion and MRF zones.
for n in bubbleColumnLinear bubbleColumnCyclic bubbleColumnSymmetry column3Phase column3PhaseLift column3PhaseMRF column3PhaseAttou column3PhaseSpecies \
    column3PhasePartialElimination column3PhaseDeposition; do
    for e in "${cases[@]}"; do
        read -r name tEnd <<<"$e"
        [ "$name" = "$n" ] || continue
        rm -rf "$WORK/${n}Face"
        cp -r "$WORK/$n" "$WORK/${n}Face"
        fd -entry PIMPLE/faceMomentum -set yes "$WORK/${n}Face/system/fvSolution"
        # Ten steps of 1e-3 s: with faceMomentum the column's start is
        # chaotic (at 5e-3 s steps, a tighter p_rgh tolerance moves
        # OpenFOAM's own velocities by 1e-7 within three steps).
        fd -entry deltaT -set 0.001 "$WORK/${n}Face/system/controlDict"
        fd -entry endTime -set 0.01 "$WORK/${n}Face/system/controlDict"
        fd -entry writeInterval -set 0.005 "$WORK/${n}Face/system/controlDict"
        fd -entry adjustTimeStep -set no "$WORK/${n}Face/system/controlDict"
        cases+=("${n}Face 0.01")
        [ -z "${gate[$n]:-}" ] || gate[${n}Face]=${gate[$n]}
        [ -z "${fieldsOf[$n]:-}" ] || fieldsOf[${n}Face]=${fieldsOf[$n]}
        [ -z "${velaEnv[$n]:-}" ] || velaEnv[${n}Face]=${velaEnv[$n]}
    done
done

# Population balance with two velocity groups (populationBalanceMultiphaseSystem):
# the reactingTwoPhaseEulerFoam bubbleColumnPolydisperse tutorial turned into
# three phases by polydisperse_nphase.py (air1 holds size groups f0..f13,
# air2 f14..f21, both laminar; kEpsilon water), so coalescence and breakup
# move mass between the air phases (pDmdt in the pressure, momentum and
# energy equations). Linear convection except the size groups' multivariate
# upwind (as the two-phase gate), 2 steps of 1e-3 s. The energy is solved to
# 1e-14: Vela's Gauss-Seidel sweeps run in colour order, so fixed sweeps of
# this case's poorly conditioned air1 energy leave a different remainder.
# The start is violent (air at 10 m/s within a step): a tighter p_rgh
# tolerance moves OpenFOAM's own U.air1 by 1e-7 relative at the second step
# and 2e-6 at the third, so the case is held to 1e-6 in the L2 norm.
c="$WORK/bubbleColumnPolydisperseN"
rm -rf "$c"
cp -r "$TUT/multiphase/reactingTwoPhaseEulerFoam/RAS/bubbleColumnPolydisperse" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.*
(cd "$c" && cp 0/alpha.air.orig 0/alpha.air && blockMesh > log.blockMesh 2>&1 &&
    of topoSet > log.topoSet 2>&1 && of setFields > log.setFields 2>&1) ||
    { echo "$c: case generation failed"; exit 1; }
fd -entry functions -remove "$c/system/controlDict"
fd -entry deltaT -set 1e-3 "$c/system/controlDict"
fd -entry endTime -set 0.002 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
fd -entry writeCompression -set off "$c/system/controlDict"
fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
fd -entry 'solvers/"U.*"' -set "$tight" "$c/system/fvSolution"
fd -entry 'solvers/"e.*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 3000; minIter 1; }' "$c/system/fvSolution"
fd -entry 'solvers/"(k|epsilon|Theta).*"' -set "$tight" "$c/system/fvSolution"
fd -entry 'solvers/"f.*"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
sed -i 's/Gauss limitedLinearV 1;/Gauss linear;/; s/Gauss limitedLinear 1;/Gauss linear;/' "$c/system/fvSchemes"
python3 -c 'import sys; f=sys.argv[1]; s=open(f).read(); o="\"div\\(alphaRhoPhi.*,(h|e|f).*\\)\"  Gauss linear;"; assert o in s, o; s=s.replace(o, "\"div\\(alphaRhoPhi.*,(h|e).*\\)\"  Gauss linear;\n    \"div\\(alphaRhoPhi.*,f\\)\" Gauss upwind;"); open(f,"w").write(s)' "$c/system/fvSchemes"
python3 "$HERE/polydisperse_nphase.py" "$c" 14
fd -entry application -set "$APP" "$c/system/controlDict"
cases+=("bubbleColumnPolydisperseN 0.002")
gate[bubbleColumnPolydisperseN]="--l2:1e-6"
fieldsOf[bubbleColumnPolydisperseN]="alpha.air1 alpha.air2 alpha.water p_rgh p U.air1 U.air2 U.water
    T.air1 T.air2 T.water phi.air1 phi.air2 phi.water d.air1 d.air2 pDmdt.air1AndAir2 alpha.bubbles d.bubbles
    U.bubbles k.water epsilon.water $(for i in $(seq 0 13); do printf 'f%d.air1.bubbles ' "$i"; done)
    $(for i in $(seq 14 21); do printf 'f%d.air2.bubbles ' "$i"; done)"

# --- run and compare -----------------------------------------------------------
# alphas: multiphaseSystem::calcAlphas (sum of i alpha_i), written by v1912.
bubbleFields="alpha.air alpha.water alphas p_rgh p U.air U.water T.air T.water phi.air phi.water"
waterUp='s/^\( *rho0  *\)1027;/\11028;/'
water=constant/thermophysicalProperties.water
fail=0
vela() {  # case-dir log-file [env assignments]
    env ${3:-} "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    g=${gate[$name]:-1e-7}
    fields=${fieldsOf[$name]:-$bubbleFields}
    opt=""
    if [[ $g == --l2:* ]]; then opt=--l2; g=${g#--l2:}; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && OFPRE=${ofpre[$name]:-} of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    vela "$v" "$v/log.vela" "${velaEnv[$name]:-}" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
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
    tf=${tfileOf[$name]:-$water}
    sed -i "${ctrlOf[$name]:-$waterUp}" "${v}_control/$tf"
    if cmp -s "${v}_control/$tf" "$c/$tf"; then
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
        rm -rf "$e" && cp -r "$WORK/$name" "$e"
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
files="alpha.air alpha.water U.air U.water T.air T.water p_rgh p phi.air phi.water"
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
echo "== all reactingMultiphaseEulerFoam gates passed"

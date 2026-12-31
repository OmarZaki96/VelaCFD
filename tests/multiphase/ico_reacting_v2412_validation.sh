#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of icoReactingMultiphaseInterFoam in the OpenFOAM v2412
# dialect: the alpha sub-cycles around the whole phase-system solve (rhoPhi
# averaged over them), the PIMPLE loop without a continuity solve and with
# the energy equation before the momentum equation, the v2412 heat
# transfer of the mass-transfer models, kineticGasEvaporation (interface
# area from the cut cells at isoAlpha), includeVolChange false, and the
# tabulated (nonUniformTable) thermo: icoTabulated density, hTabulated Cp,
# tabulated mu and kappa. OpenFOAM v1912, which CI installs, has none of
# these, so the case is compared with the results that OpenFOAM v2412's
# icoReactingMultiphaseInterFoam computed for the same case, stored in
# tests/multiphase/data/icoReactingV2412/<case> (17 digits).
#
# Case "mixer": the mesh of the v1912 multiphaseInterDyMFoam
# mixerVesselAMI2D tutorial (m4 blockMesh, topoSet: rotor and stator
# cellZones, cyclicAMI between them; 3072 cells), the rotor turning at
# 1.2832 rad/s (solidBody), four phases: liquid (rhoConst, x > 0, y > 0,
# 374 K), oil (icoTabulated, x > 0, y < 0), mercury (all tabulated,
# x < 0, y < 0) and gas (incompressiblePerfectGas, the rest), 300 K but the
# liquid; constant surface tension 0.005 for every pair; evaporation of
# the liquid into the gas (kineticGasEvaporation, C 0.1, isoAlpha 0.7,
# Tactivate 370) where they meet along x = 0. 3 sub-cycles, 2 alpha
# correctors, 2 outer and 3 pressure correctors, 3 fixed time steps of
# 1e-5 s. Every phase fraction, U, p_rgh, T and dmdt must agree within 1e-8
# of their largest reference value; they agree to ~1e-10.
# Must-fail controls: the evaporation coefficient C 0.1 -> 0.11, and
# nAlphaSubCycles 3 -> 1, must FAIL against the references.
#
# Case "mixerPar": the same case with the rotor at rest on 4 processors
# (vela decomposePar, simple 2 2 1: the AMI pair split, the liquid-gas
# interface on processor faces; a decomposed run; vela reconstructPar)
# against v2412's decomposed run: the cut cells' point values across
# processors and the split AMI (v2412 keeps the lowest processor's copy of
# a shared point; the two coincident sides of the AMI stay apart). With the
# rotor turning, v2412's decomposed run leaves its serial results at the
# fourth step (U 17% off), so the gate stops at three steps, at rest.
# Must-fail controls: the evaporation coefficient C 0.1 -> 0.11, and
# nAlphaSubCycles 3 -> 1, must FAIL against the references.
# Case "gn": the same mixer, its mesh at rest, with the laminar generalizedNewtonian model
# (powerLaw: nu = max(nuMin, min(nuMax, nu pow(max(strain rate, SMALL),
# n - 1)))), as inertMultiphaseMultiComponent uses it: the momentum
# equation's viscosity is the model's, not the mixture's. Must-fail control:
# n 0.4 -> 1 (the mixture viscosity) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (the mesh still comes from the v1912 tutorial: set TUTORIALS to its
# examples directory, e.g. /usr/share/doc/openfoam-examples/examples).
#
# Usage: source <OpenFOAM v1912>/etc/bashrc;
#        tests/multiphase/ico_reacting_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "ico_reacting_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: ico_reacting_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/icoReactingV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_IRV_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v m4 >/dev/null || { echo "m4 is needed for the mixerVesselAMI2D mesh"; exit 1; }
TUT=${TUTORIALS:-${FOAM_TUTORIALS:-/usr/share/doc/openfoam-examples/examples}}
MIXER="$TUT/multiphase/multiphaseInterDyMFoam/laminar/mixerVesselAMI2D"
[ -d "$MIXER" ] || { echo "OpenFOAM v1912 tutorial $MIXER not found"; exit 1; }
echo "== tutorial mesh: $MIXER, work dir: $WORK"

PHASES="gas mercury oil liquid"
FIELDLIST="alpha.gas alpha.mercury alpha.oil alpha.liquid U p_rgh T dmdt.liquidToGas"
TEND=3e-05

header() {  # class object
    printf '/*\n| Version:  v2412 |\n*/\nFoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# Boundary conditions of the scalar fields: walls, AMI, empty front/back.
scalarBoundary() {  # wall-type
    cat <<EOF
boundaryField
{
    "(rotor|stator)" { type $1; value \$internalField; }
    "(front|back)" { type empty; }
    "AMI.*" { type cyclicAMI; value \$internalField; }
}
EOF
}

thermoDict() {  # phase
    local transport=const thermo=hConst eos mixture
    case $1 in
        gas) eos=incompressiblePerfectGas
             mixture="specie { nMoles 1; molWeight 28.9; }
    equationOfState { pRef 1e5; }
    thermodynamics { Hf 0; Cp 900; }
    transport { mu 1.8e-05; Pr 0.7; }" ;;
        liquid) eos=rhoConst
             mixture="specie { nMoles 1; molWeight 18.9; }
    equationOfState { rho 1000; }
    thermodynamics { Cp 4181; Hf -2.45e6; }
    transport { mu 9.59e-4; Pr 6.62; }" ;;
        oil) eos=icoTabulated
             mixture="specie { nMoles 1; molWeight 300.9; }
    equationOfState { rho ((200 1010) (350 1000) (400 980)); }
    thermodynamics { Cp 1670; Hf 0; }
    transport { mu 0.079; Pr 0.8; }" ;;
        mercury) eos=icoTabulated transport=tabulated thermo=hTabulated
             mixture="specie { nMoles 1; molWeight 200.9; }
    equationOfState { rho ((200 13525) (350 13529) (400 13520)); }
    thermodynamics { Hf 0; Sf 0; Cp ((200 139) (350 140) (400 145)); }
    transport { mu ((200 0.0015) (350 0.002) (400 0.0025)); kappa ((200 2.56e-2) (350 3.33e-2) (400 4.72e-2)); }" ;;
    esac
    header dictionary "thermophysicalProperties.$1"
    cat <<EOF
thermoType
{
    type heRhoThermo; mixture pureMixture; transport $transport; thermo $thermo;
    equationOfState $eos; specie specie; energy sensibleEnthalpy;
}
mixture
{
    $mixture
}
EOF
}

makeCase() {  # dir [gn]
    local c=$1
    rm -rf "${c:?}"; mkdir -p "$c/0" "$c/constant" "$c/system"
    cp "$MIXER/system/blockMeshDict.m4" "$MIXER/system/topoSetDict" "$c/system/"
    { header dictionary controlDict
      cat <<EOF
application icoReactingMultiphaseInterFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime $TEND; deltaT 1e-05;
writeControl timeStep; writeInterval 3; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 8; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(rhoPhi,U) Gauss limitedLinearV 1;
    "div\(phi,alpha.*\)" Gauss vanLeer;
    "div\(phir,alpha.*\)" Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    div(phi,T) Gauss limitedLinear 1;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { default no; p_rgh; "alpha.*"; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.*"
    {
        solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000;
        cAlphas ((liquid and gas) 1 (mercury and gas) 1 (oil and gas) 1
                 (mercury and liquid) 1 (mercury and oil) 1 (liquid and oil) 1);
        nAlphaCorr 2;
        nAlphaSubCycles 3;
    }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "T.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p_rgh|pcorr).*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE
{
    correctPhi false;
    momentumPredictor false;
    nOuterCorrectors 2;
    nCorrectors 3;
    nNonOrthogonalCorrectors 0;
    pRefCell 0;
    pRefValue 1e5;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultFieldValues
(
    volScalarFieldValue alpha.gas 1 volScalarFieldValue alpha.liquid 0
    volScalarFieldValue alpha.oil 0 volScalarFieldValue alpha.mercury 0
    volScalarFieldValue T 300
);
regions
(
    boxToCell { box (0 0 -1) (1 1 1); fieldValues (volScalarFieldValue alpha.gas 0
        volScalarFieldValue alpha.liquid 1 volScalarFieldValue T 374); }
    boxToCell { box (0 -1 -1) (1 0 1); fieldValues (volScalarFieldValue alpha.gas 0
        volScalarFieldValue alpha.oil 1); }
    boxToCell { box (-1 -1 -1) (0 0 1); fieldValues (volScalarFieldValue alpha.gas 0
        volScalarFieldValue alpha.mercury 1); }
);
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary dynamicMeshDict
      cat <<'EOF'
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolver solidBody;
cellZone rotor;
solidBodyMotionFunction rotatingMotion;
origin (0 0 0);
axis (0 0 1);
omega 1.2832;
EOF
    } > "$c/constant/dynamicMeshDict"
    # gn: a static mesh (Vela refuses generalizedNewtonian on a moving one).
    [ "${2:-}" = gn ] && rm -f "$c/constant/dynamicMeshDict"
    { header dictionary phaseProperties
      cat <<'EOF'
type massTransferMultiphaseSystem;
phases (gas mercury oil liquid);
gas { type pureMovingPhaseModel; }
mercury { type pureMovingPhaseModel; }
oil { type pureMovingPhaseModel; }
liquid { type pureMovingPhaseModel; }
surfaceTension
(
    (gas and liquid) { type constant; sigma 0.005; }
    (gas and mercury) { type constant; sigma 0.005; }
    (gas and oil) { type constant; sigma 0.005; }
    (mercury and oil) { type constant; sigma 0.005; }
    (mercury and liquid) { type constant; sigma 0.005; }
    (oil and liquid) { type constant; sigma 0.005; }
);
massTransferModel
(
    (liquid to gas)
    {
        type kineticGasEvaporation;
        C 0.1;
        isoAlpha 0.7;
        Tactivate 370;
        includeVolChange false;
    }
);
EOF
    } > "$c/constant/phaseProperties"
    for p in $PHASES; do thermoDict "$p" > "$c/constant/thermophysicalProperties.$p"; done
    { header dictionary turbulenceProperties; echo "simulationType laminar;"
      [ "${2:-}" = gn ] && echo "laminar { model generalizedNewtonian; viscosityModel powerLaw;
    powerLawCoeffs { n 0.4; nuMin 1e-7; nuMax 1e-2; } }"; } > "$c/constant/turbulenceProperties"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"; } > "$c/constant/g"
    for p in $PHASES; do
        { header volScalarField "alpha.$p"
          echo "dimensions [0 0 0 0 0 0 0]; internalField uniform 0;"
          scalarBoundary zeroGradient; } > "$c/0/alpha.$p"
    done
    { header volScalarField T
      echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300;"
      scalarBoundary zeroGradient; } > "$c/0/T"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;"
      scalarBoundary fixedFluxPressure; } > "$c/0/p_rgh"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;"
      scalarBoundary calculated; } > "$c/0/p"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField
{
    "(rotor|stator)" { type movingWallVelocity; value uniform (0 0 0); }
    "(front|back)" { type empty; }
    "AMI.*" { type cyclicAMI; value $internalField; }
}
EOF
    } > "$c/0/U"
    (cd "$c" && m4 system/blockMeshDict.m4 > system/blockMeshDict &&
        "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" topoSet > log.topoSet 2>&1 &&
        "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}

makeCase "$WORK/mixer"
makeCase "$WORK/gn" gn
# Case "mixerPar": the same case with the rotor at rest (omega 0, so the
# two sides of the AMI coincide) on 4 processors (simple 2 2 1: the AMI pair
# is split, and the liquid-gas interface along x = 0 lies on processor
# faces, where the cut cells take the point values of both sides).
makePar() {  # dir
    local c=$1
    rm -rf "${c:?}"; mkdir -p "$c"
    cp -r "$WORK/mixer/0" "$WORK/mixer/constant" "$WORK/mixer/system" "$c/"
    sed -i 's/^omega 1.2832;/omega 0;/' "$c/constant/dynamicMeshDict"
    grep -q '^omega 0;' "$c/constant/dynamicMeshDict" || { echo "$c: omega not set"; exit 1; }
    { header dictionary decomposeParDict
      echo 'numberOfSubdomains 4; method simple; coeffs { n (2 2 1); }'
    } > "$c/system/decomposeParDict"
}
makePar "$WORK/mixerPar"
MPIRUN=${MPIRUN:-mpirun --oversubscribe}


if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v icoReactingMultiphaseInterFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    rm -rf "${REF:?}"
    for k in mixer gn; do
        of="$WORK/${k}_v2412"
        rm -rf "${of:?}"; cp -r "$WORK/$k" "$of"
        (cd "$of" && icoReactingMultiphaseInterFoam > log.icoReactingMultiphaseInterFoam 2>&1)
        mkdir -p "$REF/$k"
        for f in $FIELDLIST; do gzip -c "$of/$TEND/$f" > "$REF/$k/$f.gz"; done
    done
    of="$WORK/mixerPar_v2412"
    rm -rf "${of:?}"; cp -r "$WORK/mixerPar" "$of"
    (cd "$of" && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 icoReactingMultiphaseInterFoam -parallel > log.icoReactingMultiphaseInterFoam 2>&1 &&
        reconstructPar > log.reconstructPar 2>&1) || { echo "$of: OpenFOAM failed"; exit 1; }
    mkdir -p "$REF/mixerPar"
    for f in $FIELDLIST; do gzip -c "$of/$TEND/$f" > "$REF/mixerPar/$f.gz"; done
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

for k in mixer gn mixerPar; do
    rm -rf "${WORK:?}/ref_$k"; mkdir -p "$WORK/ref_$k"
    for f in $FIELDLIST; do gunzip -c "$REF/$k/$f.gz" > "$WORK/ref_$k/$f"; done
done
ref="$WORK/ref_mixer"

fail=0
vela() {  # case-dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
    grep -q "^VelaCFD .* vela (icoReactingMultiphaseInterFoam)" "$1/log.vela" ||
        { echo "$1: vela did not run icoReactingMultiphaseInterFoam"; return 1; }
}
compare() {  # label time-dir [reference-dir]
    echo "-- $1"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$2" "${3:-$ref}" "$TOL" $FIELDLIST; then echo "$1: PASS"; else echo "$1: FAIL"; return 1; fi
}

if vela "$WORK/mixer"; then
    compare mixer "$WORK/mixer/$TEND" || fail=1
    # The evaporation must have happened, or the gate does not test it.
    python3 - "$WORK/mixer/$TEND/dmdt.liquidToGas" <<'PY' || fail=1
import re, sys
s = open(sys.argv[1]).read()
m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\d+\s*\(([^)]*)\)", s)
if not m or max(abs(float(x)) for x in m.group(1).split()) == 0:
    sys.exit("mixer: no evaporation (dmdt.liquidToGas is zero)")
print("mixer: evaporation present")
PY
else
    fail=1
fi

# mixerPar: decomposed with vela decomposePar, run on 4 processes,
# reconstructed with vela reconstructPar.
runPar() {  # dir
    (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 "$BUILD/vela" -case . -parallel -strict > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) || { echo "$1: vela failed"; tail -20 "$1"/log.*; return 1; }
}
if runPar "$WORK/mixerPar"; then
    compare mixerPar "$WORK/mixerPar/$TEND" "$WORK/ref_mixerPar" || fail=1
else
    fail=1
fi
# Must-fail control of the decomposed case: C 0.1 -> 0.11.
ctlPar=$WORK/mixerPar_control
makePar "$ctlPar"
sed -i 's/C 0.1;/C 0.11;/' "$ctlPar/constant/phaseProperties"
if runPar "$ctlPar" && compare "control (mixerPar, C x 1.1)" "$ctlPar/$TEND" "$WORK/ref_mixerPar" > "$ctlPar/compare.log" 2>&1; then
    cat "$ctlPar/compare.log"; echo "must-fail control (mixerPar, C x 1.1) PASSED: the comparison cannot see it"; fail=1
else
    echo "must-fail control (mixerPar, C x 1.1): FAIL as required"
fi

control() {  # sed-expression file label [case]
    local src=${4:-mixer}
    local ctl=$WORK/${src}_control
    rm -rf "${ctl:?}"; mkdir -p "$ctl"
    cp -r "$WORK/$src/constant" "$WORK/$src/system" "$WORK/$src/0" "$ctl/"
    cp "$ctl/$2" "$ctl/$2.orig"
    sed -i "$1" "$ctl/$2"
    if cmp -s "$ctl/$2" "$ctl/$2.orig"; then
        echo "must-fail control ($3): the perturbation did not apply"; fail=1; return
    fi
    rm -f "$ctl/$2.orig"
    vela "$ctl" || { fail=1; return; }
    if compare "control ($3)" "$ctl/$TEND" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control ($3) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control ($3): FAIL as required"
    fi
}
control 's/C 0.1;/C 0.11;/' constant/phaseProperties "evaporation C x 1.1"
control 's/nAlphaSubCycles 3;/nAlphaSubCycles 1;/' system/fvSolution "1 alpha sub-cycle"

ref="$WORK/ref_gn"
if vela "$WORK/gn"; then
    grep -q "generalizedNewtonian" "$WORK/gn/log.vela" ||
        { echo "gn: the log does not name the generalizedNewtonian model"; fail=1; }
    compare "gn (generalizedNewtonian powerLaw)" "$WORK/gn/$TEND" || fail=1
else
    fail=1
fi
control 's/n 0.4;/n 1;/' constant/turbulenceProperties "powerLaw n 0.4 -> 1" gn

[ $fail = 0 ] && echo "icoReactingMultiphaseInterFoam (v2412) validation: PASS" ||
    { echo "icoReactingMultiphaseInterFoam (v2412) validation: FAIL"; exit 1; }

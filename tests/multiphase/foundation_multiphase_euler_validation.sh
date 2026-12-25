#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's own multiphaseEuler algorithm (the
# solver module, not v1912's reactingMultiphaseEulerFoam):
#   - the phase fractions by phaseSystem::solve (MULES with the bounded
#     predictor, sub-cycled, dilatation sources), the reference phase's
#     fraction 1 - the others on every face (OpenFOAM does not read it);
#   - the momentum matrices without the interfacial terms, which enter the
#     pressure corrector through the implicit drag and virtual-mass
#     elimination (invADVs) with dragCorrection and VmDdtCorrection;
#   - OpenFOAM 13 blending (linear, a segregated blending for the
#     segregated drag), SchillerNaumann both ways, constant virtual mass,
#     RanzMarshall heat transfer;
#   - the energy equations with the heat transfer computed first, then the
#     compressibility equations of the perfect-gas air.
# OpenFOAM v1912, which CI installs, has no such module, so the case is
# compared with results OpenFOAM 13's foamRun computed for it, stored
# gzipped in tests/multiphase/data/foundationMultiphaseEuler.
#
# Case: a 2-D column of 6 x 20 cells, water with a gas pocket below an
# air layer, air bubbling in through the floor; the air at 300 K, the
# water at 350 K; 4 steps of 5 ms, 3 outer correctors. Convection is
# upwind: OpenFOAM's TVD limiters tie at r = 0/0 on uniform starts, which
# makes both codes pick sides by round-off.
# Must-fail control: a virtual-mass coefficient 1% higher must not match.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/multiphase/foundation_multiphase_euler_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_multiphase_euler_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_multiphase_euler_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationMultiphaseEuler"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_EULER_TOL:-1e-8}
END_TIME=0.02
COMPARE="alpha.air U.air U.water p_rgh p T.air@300 T.water@350"
STORE="alpha.air U.air U.water p_rgh p T.air T.water"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

writeCase() {  # dir
    local c=$1
    mkdir -p "$c/constant" "$c/system" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.15 0 0) (0.15 0.5 0) (0 0.5 0)
    (0 0 0.025) (0.15 0 0.025) (0.15 0.5 0.025) (0 0.5 0.025)
);
blocks ( hex (0 1 2 3 4 5 6 7) (6 20 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((1 5 4 0)); }
    outlet { type patch; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver multiphaseEuler;
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 0.005;
writeControl timeStep; writeInterval 4;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable no; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,alpha) Gauss vanLeer;
    div(phir,alpha,alpha) Gauss vanLeer;
    div(alphaRhoPhi,U) Gauss upwind;
    div(phi,U) Gauss upwind;
    "div\(alphaRhoPhi,(h|e)\)" Gauss upwind;
    div(alphaRhoPhi,K) Gauss upwind;
    div(alphaRhoPhi,(p|rho)) Gauss upwind;
    div((((alpha*rho)*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.*" { nCorrectors 1; nSubCycles 2; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    p_rghFinal { $p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    "e.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE
{
    nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
    faceMomentum no; VmDdtCorrection yes; dragCorrection yes;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary fvConstraints
      echo "limitp { type limitPressure; min 1e4; }"
    } > "$c/system/fvConstraints"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary phaseProperties
      cat <<'EOF'
phases (air water);
referencePhase water;
air
{
    type purePhaseModel;
    diameterModel isothermal;
    isothermalCoeffs { d0 4e-3; p0 1e5; }
    residualAlpha 1e-6;
}
water
{
    type purePhaseModel;
    diameterModel constant;
    constantCoeffs { d 1e-4; }
    residualAlpha 1e-6;
}
blending
{
    default
    {
        type linear;
        minFullyContinuousAlpha.air 0.7; minPartlyContinuousAlpha.air 0.3;
        minFullyContinuousAlpha.water 0.7; minPartlyContinuousAlpha.water 0.3;
    }
    segregated
    {
        type linear;
        minFullyContinuousAlpha.air 0.7; minPartlyContinuousAlpha.air 0.5;
        minFullyContinuousAlpha.water 0.7; minPartlyContinuousAlpha.water 0.5;
    }
}
surfaceTension { air_water { type constant; sigma 0.07; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<'EOF'
drag
{
    blending segregated;
    air_dispersedIn_water { type SchillerNaumann; }
    water_dispersedIn_air { type SchillerNaumann; }
    air_segregatedWith_water { type segregated; m 0.5; n 8; }
}
virtualMass
{
    air_dispersedIn_water { type constantCoefficient; Cvm 0.5; }
    water_dispersedIn_air { type constantCoefficient; Cvm 0.5; }
}
lift {}
wallLubrication {}
turbulentDispersion {}
EOF
    } > "$c/constant/momentumTransfer"
    { header dictionary heatTransfer
      cat <<'EOF'
blending
{
    type linear;
    minPartlyContinuousAlpha.air 0; minFullyContinuousAlpha.air 1;
    minPartlyContinuousAlpha.water 0; minFullyContinuousAlpha.water 1;
}
air_dispersedIn_water { type RanzMarshall; residualAlpha 1e-4; }
water_dispersedIn_air { type RanzMarshall; residualAlpha 1e-4; }
EOF
    } > "$c/constant/heatTransfer"
    for ph in air water; do
        { header dictionary "momentumTransport.$ph"; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.$ph"
    done
    { header dictionary physicalProperties.air
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1007; hf 0; }
    transport { mu 1.84e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/physicalProperties.air"
    { header dictionary physicalProperties.water
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState rPolynomial; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18; }
    equationOfState { C (0.001278 -2.1055e-06 3.9689e-09 4.3772e-13 -2.0225e-16); }
    thermodynamics { Cv 4195; hf 0; }
    transport { mu 3.645e-4; Pr 2.289; }
}
EOF
    } > "$c/constant/physicalProperties.water"

    # Fields. The air fraction: 1 above y = 0.35 and in a pocket
    # (0.05 < x < 0.1, 0.1 < y < 0.2), 0 elsewhere (cells i fastest).
    local fb="frontAndBack { type empty; }"
    local alpha
    alpha=$(python3 -c '
v=[]
for j in range(20):
    for i in range(6):
        x=(i+0.5)*0.025; y=(j+0.5)*0.025
        v.append("1" if y>0.35 or (0.05<x<0.1 and 0.1<y<0.2) else "0")
print("nonuniform List<scalar> 120 (" + " ".join(v) + ")")')
    { header volScalarField alpha.air
      echo "dimensions []; internalField $alpha; boundaryField {"
      echo "inlet { type fixedValue; value uniform 0.5; }"
      echo "outlet { type inletOutlet; phi phi.air; inletValue uniform 1; value uniform 1; }"
      echo "walls { type zeroGradient; } $fb }"
    } > "$c/0/alpha.air"
    # The reference phase's file: OpenFOAM 13 does not read it.
    { header volScalarField alpha.water
      echo "dimensions []; internalField uniform 0; boundaryField {"
      echo "inlet { type calculated; value uniform 0.5; } outlet { type calculated; value uniform 0; }"
      echo "walls { type calculated; value uniform 0; } $fb }"
    } > "$c/0/alpha.water"
    for ph in air water; do
        local u="(0 0 0)"
        [ $ph = air ] && u="(0 0.1 0)"
        { header volVectorField "U.$ph"
          echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform $u; boundaryField {"
          echo "inlet { type fixedValue; value uniform $u; }"
          echo "outlet { type pressureInletOutletVelocity; phi phi.$ph; value uniform $u; }"
          echo "walls { type fixedValue; value uniform (0 0 0); } $fb }"
        } > "$c/0/U.$ph"
        local t=300
        [ $ph = water ] && t=350
        { header volScalarField "T.$ph"
          echo "dimensions [0 0 0 1 0 0 0]; internalField uniform $t; boundaryField {"
          echo "inlet { type fixedValue; value uniform $t; }"
          echo "outlet { type inletOutlet; phi phi.$ph; inletValue uniform $t; value uniform $t; }"
          echo "walls { type zeroGradient; } $fb }"
        } > "$c/0/T.$ph"
    done
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "inlet { type calculated; value uniform 1e5; } outlet { type calculated; value uniform 1e5; }"
      echo "walls { type calculated; value uniform 1e5; } $fb }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "inlet { type fixedFluxPressure; value uniform 1e5; }"
      echo "outlet { type prghTotalPressure; p0 uniform 1e5; U U.air; phi phi.air; rho rho.air; value uniform 1e5; }"
      echo "walls { type fixedFluxPressure; value uniform 1e5; } $fb }"
    } > "$c/0/p_rgh"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    c=$WORK/case
    rm -rf "${c:?}"; writeCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $STORE; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

ref=$WORK/ref
rm -rf "${ref:?}"; mkdir -p "$ref"
for f in $STORE; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done

c=$WORK/case
rm -rf "${c:?}"; writeCase "$c"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed"; exit 1; }
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed"; tail -20 "$c/log.vela"; exit 1; }
if grep -q "approximated" "$c/log.vela" && ! grep -q "0 approximated" "$c/log.vela"; then
    echo "FAIL: the case ran approximated (not OpenFOAM 13's algorithm)"; grep -i "notice" "$c/log.vela" | head; exit 1
fi
compare() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$ref" "$TOL" $COMPARE
}
fail=0
if compare "$c"; then echo "PASS case"; else echo "FAIL case"; fail=1; fi

# Must-fail control: the air-in-water virtual-mass coefficient 1% higher.
ctl=$WORK/control
rm -rf "${ctl:?}"; cp -r "$c" "$ctl"; rm -rf "${ctl:?}/$END_TIME"
sed -i 's/air_dispersedIn_water { type constantCoefficient; Cvm 0.5; }/air_dispersedIn_water { type constantCoefficient; Cvm 0.505; }/' \
    "$ctl/constant/momentumTransfer"
grep -q "Cvm 0.505" "$ctl/constant/momentumTransfer" || { echo "control edit failed"; exit 1; }
(cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for control"; exit 1; }
if compare "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the virtual mass"; fail=1
else
    echo "PASS must-fail control (Cvm +1%)"
fi

[ $fail = 0 ] && echo "foundationMultiphaseEuler: all cases passed" || { echo "foundationMultiphaseEuler: FAILED"; exit 1; }

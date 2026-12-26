#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's massDiffusionLimitedPhaseChange fvModel
# and multi-component phases in the multiphaseEuler module (OpenFOAM 13's
# own algorithm):
#   - the species equations of a multicomponentPhaseModel (compositionPredictor:
#     ddt, div, -laplacian(alpha kappa/Cp, Yi) of unityLewisFourier, the
#     residual-alpha correction, then normaliseY with defaultSpecie);
#   - the saturated interface composition (Yf = Wi/W/p pSat(Ts), ArdenBuck
#     or Antoine), spherical and Frossling diffusive mass transfer under
#     linear blending, the interface temperature Ts by nIter Newton steps,
#     the specie sources Su + fvm::Sp(Sp, Yi) and mDot = sum s (Su + Sp Y);
#   - Henry's law in a multi-component liquid, several transferring species;
#   - a reacting gas: chemistry once per step, R(Yi) and Qdot (laminar);
#   - the energy sources at Ts with the specie's own enthalpy, mDot from
#     the mass fractions just solved, the latent heat split by
#     H2/(H1 + H2); the Cp and conductivity of the last thermo correct.
# OpenFOAM v1912, which CI installs, has no such module, so the cases are
# compared with results OpenFOAM 13's foamRun computed for them, stored
# gzipped in tests/multiphase/data/of13EulerEvaporation.
#
# Case: a 2-D column of 8 x 16 cells, warm water (352 K) with 2 % air
# bubbles below y = 0.25, humid air (Y_H2O 0.05, 356 K) above, air
# entering through the floor; 6 steps of 2 ms, 3 outer correctors.
# Case linear: energySemiImplicit yes, ArdenBuck, nIter 1, Frossling for
# drops in the air, the heatAndDiffusiveMassTransfer blending.
# Case antoine: energySemiImplicit no, Antoine, nIter 2, Frossling Le 0.9,
# the default blending.
# Case henry: as linear, with a multi-component liquid (H2O, dissolved
# air; rPolynomial species mixed by their coefficients) and Henry's law
# for the air in the liquid (Yf = k Y_air,gas rho_gas/rho_liquid):
# transfer of two species in one model, per-specie energy sources.
# Case reacting: as linear, with a reacting gas (reactingPhaseModel: CO,
# CO2, H2 added, the water-gas shift reaction CO + H2O = CO2 + H2 by
# EulerImplicit chemistry, combustion model laminar): the reaction rates in
# the species equations and alpha Qdot in the energy.
# Case keps: as reacting, with kEpsilon in the gas and a laminar liquid:
# the phase change enters k.gas and epsilon.gas through their `sources`
# entries (uniformInletOutlet, uniformFixedValue), since the liquid has no
# such fields.
# Must-fail controls: Lewis number 1.05 (linear), nIter 1 (antoine),
# Henry constant 0.018 for 0.015 (henry), rate constant A 1.1e11 for 1e11
# (reacting), epsilon.gas source value 1.5e-3 for 1.5e-4 (keps).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/multiphase/of13_euler_evaporation_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_evaporation_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_evaporation_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerEvaporation"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_EVAPORATION_TOL:-1e-8}
END_TIME=0.012
STORE="alpha.gas U.gas U.liquid p_rgh T.gas T.liquid H2O.gas phaseChange:mDot phaseChange:Ts"
COMPARE="alpha.gas U.gas U.liquid p_rgh T.gas@356 T.liquid@352 H2O.gas phaseChange:mDot phaseChange:Ts@350"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

writeCase() {  # dir semiImplicit pSat nIter LeComposition dmtLiquidInGas blending
    local c=$1 semi=$2 psat=$3 niter=$4 le=$5 dmt=$6 blend=$7
    mkdir -p "$c/constant" "$c/system" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.1 0 0) (0.1 0.4 0) (0 0.4 0)
    (0 0 0.025) (0.1 0 0.025) (0.1 0.4 0.025) (0 0.4 0.025)
);
blocks ( hex (0 1 2 3 4 5 6 7) (8 16 1) simpleGrading (1 1 1) );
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
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 0.002;
writeControl timeStep; writeInterval 6;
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
    div(alphaRhoPhi,Yi) Gauss upwind;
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
    "(e|h).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    "Yi.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE
{
    nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
    faceMomentum no; VmDdtCorrection yes; dragCorrection yes;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary phaseProperties
      cat <<'EOF'
phases (gas liquid);
gas
{
    type multicomponentPhaseModel;
    diameterModel isothermal;
    isothermalCoeffs { d0 2.5e-3; p0 1e5; }
    residualAlpha 1e-6;
}
liquid
{
    type purePhaseModel;
    diameterModel constant;
    constantCoeffs { d 2e-4; }
    residualAlpha 1e-6;
}
blending
{
    default
    {
        type linear;
        minFullyContinuousAlpha.gas 0.7; minPartlyContinuousAlpha.gas 0.3;
        minFullyContinuousAlpha.liquid 0.7; minPartlyContinuousAlpha.liquid 0.3;
    }
    heatAndDiffusiveMassTransfer
    {
        type linear;
        minFullyContinuousAlpha.gas 0.98; minPartlyContinuousAlpha.gas 0.05;
        minFullyContinuousAlpha.liquid 0.98; minPartlyContinuousAlpha.liquid 0.05;
    }
}
surfaceTension { gas_liquid { type constant; sigma 0.065; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<'EOF'
drag
{
    gas_dispersedIn_liquid { type SchillerNaumann; }
    liquid_dispersedIn_gas { type SchillerNaumann; }
}
virtualMass
{
    gas_dispersedIn_liquid { type constantCoefficient; Cvm 0.5; }
    liquid_dispersedIn_gas { type constantCoefficient; Cvm 0.5; }
}
lift {}
wallLubrication {}
turbulentDispersion {}
EOF
    } > "$c/constant/momentumTransfer"
    { header dictionary heatTransfer
      echo "blending $blend;"
      echo "gas_dispersedIn_liquid_inThe_gas { type spherical; residualAlpha 1e-4; }"
      echo "gas_dispersedIn_liquid_inThe_liquid { type RanzMarshall; residualAlpha 1e-4; }"
      echo "liquid_dispersedIn_gas_inThe_gas { type RanzMarshall; residualAlpha 1e-4; }"
      echo "liquid_dispersedIn_gas_inThe_liquid { type spherical; residualAlpha 1e-4; }"
    } > "$c/constant/heatTransfer"
    for ph in gas liquid; do
        { header dictionary "momentumTransport.$ph"; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.$ph"
    done
    # NASA polynomial coefficients of air and water vapour (public data).
    { header dictionary physicalProperties.gas
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture multicomponentMixture; transport sutherland; thermo janaf;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
defaultSpecie air;
species (air H2O);
H2O
{
    specie { molWeight 18.0153; }
    thermodynamics
    {
        Tlow 200; Thigh 3500; Tcommon 1000;
        highCpCoeffs (3.03399 0.00217692 -1.64073e-07 -9.7042e-11 1.68201e-14 -30004.3 4.96677);
        lowCpCoeffs (4.19864 -0.00203643 6.5204e-06 -5.48797e-09 1.77198e-12 -30293.7 -0.849032);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
air
{
    specie { molWeight 28.9596; }
    thermodynamics
    {
        Tlow 200; Thigh 3000; Tcommon 1000;
        highCpCoeffs (3.05809 0.00133634 -4.73394e-07 7.38653e-11 -3.34205e-15 -972.89 6.09034);
        lowCpCoeffs (3.393 0.000544363 -1.24622e-06 2.65579e-09 -1.35538e-12 -1029.28 4.43259);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
EOF
    } > "$c/constant/physicalProperties.gas"
    { header dictionary physicalProperties.liquid
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState rPolynomial; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18.0153; }
    equationOfState { C (0.001278 -2.1055e-06 3.9689e-09 4.3772e-13 -2.0225e-16); }
    thermodynamics { Cv 4180; hf -1.5879e+07; }
    transport { mu 3.5e-4; Pr 2.2; }
}
EOF
    } > "$c/constant/physicalProperties.liquid"
    cat > "$c/constant/fvModels" <<EOF
FoamFile { format ascii; class dictionary; object fvModels; }
phaseChange
{
    type massDiffusionLimitedPhaseChange;
    libs ("libmultiphaseEulerFvModels.so");
    phases (gas liquid);
    energySemiImplicit $semi;
    nIter $niter;
    interfaceComposition
    {
        gas_liquid_inThe_gas { type saturated; species (H2O); Le $le; $psat }
    }
    diffusiveMassTransfer
    {
        blending $blend;
        gas_dispersedIn_liquid_inThe_gas { type spherical; }
        liquid_dispersedIn_gas_inThe_gas { $dmt }
    }
}
EOF

    # Fields (cells i fastest): liquid with 2 % gas below y = 0.25, gas
    # above; a gas pocket at 0.0375 < x < 0.0625, 0.1 < y < 0.15.
    local fb="frontAndBack { type empty; }"
    local ag al tg tl yh
    cells() {  # python expression of x, y -> value
        python3 -c "
v=[]
for j in range(16):
    for i in range(8):
        x=(i+0.5)*0.0125; y=(j+0.5)*0.025
        v.append(repr(float($1)))
print('nonuniform List<scalar> 128 (' + ' '.join(v) + ')')"
    }
    ag=$(cells '1 if y > 0.25 or (0.0375 < x < 0.0625 and 0.1 < y < 0.15) else 0.02')
    al=$(cells '0 if y > 0.25 or (0.0375 < x < 0.0625 and 0.1 < y < 0.15) else 0.98')
    tg=$(cells '356 if y > 0.25 else 352')
    yh=$(cells '0.05 if y > 0.25 else 0.2')
    { header volScalarField alpha.gas
      echo "dimensions []; internalField $ag; boundaryField {"
      echo "inlet { type fixedValue; value uniform 0.5; }"
      echo "outlet { type inletOutlet; phi phi.gas; inletValue uniform 1; value uniform 1; }"
      echo "walls { type zeroGradient; } $fb }"
    } > "$c/0/alpha.gas"
    { header volScalarField alpha.liquid
      echo "dimensions []; internalField $al; boundaryField {"
      echo "inlet { type fixedValue; value uniform 0.5; }"
      echo "outlet { type inletOutlet; phi phi.liquid; inletValue uniform 0; value uniform 0; }"
      echo "walls { type zeroGradient; } $fb }"
    } > "$c/0/alpha.liquid"
    for ph in gas liquid; do
        local u="(0 0 0)"
        [ $ph = gas ] && u="(0 0.1 0)"
        { header volVectorField "U.$ph"
          echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform $u; boundaryField {"
          echo "inlet { type fixedValue; value uniform $u; }"
          echo "outlet { type pressureInletOutletVelocity; phi phi.$ph; value uniform $u; }"
          echo "walls { type fixedValue; value uniform (0 0 0); } $fb }"
        } > "$c/0/U.$ph"
    done
    { header volScalarField T.gas
      echo "dimensions [0 0 0 1 0 0 0]; internalField $tg; boundaryField {"
      echo "inlet { type fixedValue; value uniform 350; }"
      echo "outlet { type inletOutlet; phi phi.gas; inletValue uniform 356; value uniform 356; }"
      echo "walls { type zeroGradient; } $fb }"
    } > "$c/0/T.gas"
    { header volScalarField T.liquid
      echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 352; boundaryField {"
      echo "inlet { type fixedValue; value uniform 352; }"
      echo "outlet { type inletOutlet; phi phi.liquid; inletValue uniform 352; value uniform 352; }"
      echo "walls { type zeroGradient; } $fb }"
    } > "$c/0/T.liquid"
    { header volScalarField H2O.gas
      echo "dimensions []; internalField $yh; boundaryField {"
      echo "inlet { type fixedValue; value uniform 0.01; }"
      echo "outlet { type inletOutlet; phi phi.gas; inletValue uniform 0.05; value uniform 0.05; }"
      echo "walls { type zeroGradient; } $fb }"
    } > "$c/0/H2O.gas"
    { header volScalarField air.gas
      echo "dimensions []; internalField uniform 0.9; boundaryField {"
      echo "inlet { type fixedValue; value uniform 0.99; }"
      echo "outlet { type inletOutlet; phi phi.gas; inletValue uniform 0.95; value uniform 0.95; }"
      echo "walls { type zeroGradient; } $fb }"
    } > "$c/0/air.gas"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "inlet { type calculated; value uniform 1e5; } outlet { type calculated; value uniform 1e5; }"
      echo "walls { type calculated; value uniform 1e5; } $fb }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "inlet { type fixedFluxPressure; value uniform 1e5; }"
      echo "outlet { type prghPressure; p uniform 1e5; value uniform 1e5; }"
      echo "walls { type fixedFluxPressure; value uniform 1e5; } $fb }"
    } > "$c/0/p_rgh"
    if [ -n "${REACT:-}" ]; then
        # reacting: the gas reacts (water-gas shift).
        python3 - "$c/constant/phaseProperties" <<'PYEOF'
import sys
p = sys.argv[1]
s = open(p).read()
s = s.replace("    type multicomponentPhaseModel;\n    diameterModel isothermal;",
              "    type reactingPhaseModel;\n    diameterModel isothermal;", 1)
open(p, "w").write(s)
PYEOF
        grep -q "type reactingPhaseModel" "$c/constant/phaseProperties" || { echo "reacting edit failed"; exit 1; }
        sed -i 's/^species (air H2O);/species (air H2O CO CO2 H2);/' "$c/constant/physicalProperties.gas"
        # NASA polynomial coefficients of CO, CO2 and H2 (GRI-Mech 3.0, public data).
        cat >> "$c/constant/physicalProperties.gas" <<'EOF'
CO
{
    specie { molWeight 28.0106; }
    thermodynamics
    {
        Tlow 200; Thigh 3500; Tcommon 1000;
        highCpCoeffs (2.71518561 0.00206252743 -9.98825771e-07 2.30053008e-10 -2.03647716e-14 -14151.8724 7.81868772);
        lowCpCoeffs (3.57953347 -0.00061035368 1.01681433e-06 9.07005884e-10 -9.04424499e-13 -14344.086 3.50840928);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
CO2
{
    specie { molWeight 44.01; }
    thermodynamics
    {
        Tlow 200; Thigh 3500; Tcommon 1000;
        highCpCoeffs (3.85746029 0.00441437026 -2.21481404e-06 5.23490188e-10 -4.72084164e-14 -48759.166 2.27163806);
        lowCpCoeffs (2.35677352 0.00898459677 -7.12356269e-06 2.45919022e-09 -1.43699548e-13 -48371.9697 9.90105222);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
H2
{
    specie { molWeight 2.01594; }
    thermodynamics
    {
        Tlow 200; Thigh 3500; Tcommon 1000;
        highCpCoeffs (3.3372792 -4.94024731e-05 4.99456778e-07 -1.79566394e-10 2.00255376e-14 -950.158922 -3.20502331);
        lowCpCoeffs (2.34433112 0.00798052075 -1.9478151e-05 2.01572094e-08 -7.37611761e-12 -917.935173 0.683010238);
    }
    transport { As 1.67212e-06; Ts 170.672; }
}
EOF
        { header dictionary chemistryProperties.gas
          cat <<EOF
chemistryType { solver EulerImplicit; }
chemistry on;
initialChemicalTimeStep 1e-07;
EulerImplicitCoeffs { cTauChem 1; }
reactions
{
    waterGasShift
    {
        type reversibleArrhenius;
        reaction "CO^0.93 + H2O^0.24 = CO2^0.69 + H2^1";
        A $REACT; beta 0.86; Ta 1e4;
    }
}
EOF
        } > "$c/constant/chemistryProperties.gas"
        { header dictionary combustionProperties.gas; echo "combustionModel laminar;"; } \
            > "$c/constant/combustionProperties.gas"
        { header volScalarField CO.gas
          echo "dimensions []; internalField uniform 0.1; boundaryField {"
          echo "inlet { type fixedValue; value uniform 0.1; }"
          echo "outlet { type inletOutlet; phi phi.gas; inletValue uniform 0.1; value uniform 0.1; }"
          echo "walls { type zeroGradient; } $fb }"
        } > "$c/0/CO.gas"
        { header volScalarField Ydefault.gas
          echo "dimensions []; internalField uniform 0; boundaryField {"
          echo "inlet { type fixedValue; value uniform 0; }"
          echo "outlet { type inletOutlet; phi phi.gas; inletValue uniform 0; value uniform 0; }"
          echo "walls { type zeroGradient; } $fb }"
        } > "$c/0/Ydefault.gas"
    fi
    if [ -n "${KEPS:-}" ]; then
        # keps: kEpsilon in the gas, the liquid laminar; the phase change
        # into k.gas and epsilon.gas comes from their `sources` entries.
        { header dictionary momentumTransport.gas; echo "simulationType RAS; RAS { model kEpsilon; turbulence on; }"; } \
            > "$c/constant/momentumTransport.gas"
        python3 - "$c/system/fvSchemes" "$c/system/fvSolution" <<'PYEOF'
import sys
p = sys.argv[1]
s = open(p).read()
s = s.replace("    div(alphaRhoPhi,(p|rho)) Gauss upwind;",
              "    div(alphaRhoPhi,(p|rho)) Gauss upwind;\n    \"div\\(alphaRhoPhi,(k|epsilon)\\)\" Gauss upwind;", 1)
s = s.replace("laplacianSchemes { default Gauss linear uncorrected; }",
              "laplacianSchemes { default Gauss linear uncorrected; }\nwallDist { method meshWave; }", 1)
open(p, "w").write(s)
p = sys.argv[2]
s = open(p).read()
s = s.replace('    "Yi.*" {', '    "(k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; }\n    "Yi.*" {', 1)
open(p, "w").write(s)
PYEOF
        grep -q "alphaRhoPhi,(k|epsilon)" "$c/system/fvSchemes" || { echo "keps edit failed"; exit 1; }
        { header volScalarField k.gas
          echo "dimensions [0 2 -2 0 0 0 0]; internalField uniform 3.75e-5; boundaryField {"
          echo "inlet { type fixedValue; value uniform 3.75e-5; }"
          echo "outlet { type inletOutlet; phi phi.gas; inletValue uniform 3.75e-5; value uniform 3.75e-5; }"
          echo "walls { type kqRWallFunction; value uniform 3.75e-5; } $fb }"
          echo "sources { phaseChange { type uniformInletOutlet; uniformInletValue 3.75e-5; } }"
        } > "$c/0/k.gas"
        { header volScalarField epsilon.gas
          echo "dimensions [0 2 -3 0 0 0 0]; internalField uniform 1.5e-4; boundaryField {"
          echo "inlet { type fixedValue; value uniform 1.5e-4; }"
          echo "outlet { type inletOutlet; phi phi.gas; inletValue uniform 1.5e-4; value uniform 1.5e-4; }"
          echo "walls { type epsilonWallFunction; value uniform 1.5e-4; } $fb }"
          echo "sources { phaseChange { type uniformFixedValue; uniformValue 1.5e-4; } }"
        } > "$c/0/epsilon.gas"
        { header volScalarField nut.gas
          echo "dimensions [0 2 -1 0 0 0 0]; internalField uniform 0; boundaryField {"
          echo "inlet { type calculated; value uniform 0; }"
          echo "outlet { type calculated; value uniform 0; }"
          echo "walls { type nutkWallFunction; value uniform 0; } $fb }"
        } > "$c/0/nut.gas"
        { header volScalarField alphat.gas
          echo "dimensions [1 -1 -1 0 0 0 0]; internalField uniform 0; boundaryField {"
          echo "inlet { type calculated; value uniform 0; }"
          echo "outlet { type calculated; value uniform 0; }"
          echo "walls { type compressible::alphatWallFunction; Prt 0.85; value uniform 0; } $fb }"
        } > "$c/0/alphat.gas"
    fi
    [ -n "${HENRY:-}" ] || return 0
    # henry: a multi-component liquid with dissolved air.
    sed -i 's/    type purePhaseModel;/    type multicomponentPhaseModel;/' "$c/constant/phaseProperties"
    { header dictionary physicalProperties.liquid
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture multicomponentMixture; transport const; thermo eConst;
    equationOfState rPolynomial; specie specie; energy sensibleInternalEnergy;
}
defaultSpecie H2O;
species (air H2O);
H2O
{
    specie { molWeight 18.0153; }
    equationOfState { C (0.001278 -2.1055e-06 3.9689e-09 4.3772e-13 -2.0225e-16); }
    thermodynamics { Cv 4180; hf -1.5879e+07; }
    transport { mu 3.5e-4; Pr 2.2; }
}
air
{
    specie { molWeight 28.9596; }
    equationOfState { C (0.0011 -1.9e-06 3.5e-09 4e-13 -2e-16); }
    thermodynamics { Cv 1000; hf 0; }
    transport { mu 3.5e-4; Pr 2.2; }
}
EOF
    } > "$c/constant/physicalProperties.liquid"
    python3 - "$c/constant/fvModels" "$HENRY" <<'PYEOF'
import sys
p, k = sys.argv[1], sys.argv[2]
s = open(p).read()
s = s.replace("    }\n    diffusiveMassTransfer",
              "        gas_liquid_inThe_liquid { type Henry; species (air); k (" + k + "); Le 1; }\n"
              "    }\n    diffusiveMassTransfer", 1)
s = s.replace("        liquid_dispersedIn_gas_inThe_gas",
              "        gas_dispersedIn_liquid_inThe_liquid { type Frossling; Le 1; }\n"
              "        liquid_dispersedIn_gas_inThe_liquid { type spherical; }\n"
              "        liquid_dispersedIn_gas_inThe_gas", 1)
open(p, "w").write(s)
PYEOF
    grep -q "type Henry" "$c/constant/fvModels" || { echo "henry edit failed"; exit 1; }
    for f in air:2e-5:1e-5 H2O:0.99998:0.99999; do
        local n=${f%%:*} r=${f#*:}
        local vin=${r%%:*} v0=${r#*:}
        { header volScalarField "$n.liquid"
          echo "dimensions []; internalField uniform $v0; boundaryField {"
          echo "inlet { type fixedValue; value uniform $vin; }"
          echo "outlet { type inletOutlet; phi phi.liquid; inletValue uniform $v0; value uniform $v0; }"
          echo "walls { type zeroGradient; } $fb }"
        } > "$c/0/$n.liquid"
    done
}

ARDEN="pSat ArdenBuck;"
ANTOINE="pSat { type Antoine; A 23.196; B -3816.44; C -46.13; }"
writeLinear() { writeCase "$1" yes "$ARDEN" 1 "${2:-1}" "type Frossling; Le 1;" heatAndDiffusiveMassTransfer; }
writeAntoine() { writeCase "$1" no "$ANTOINE" "${2:-2}" 1 "type Frossling; Le 0.9;" default; }
writeHenry() { HENRY=${2:-0.015} writeCase "$1" yes "$ARDEN" 1 1 "type Frossling; Le 1;" heatAndDiffusiveMassTransfer; }
writeKeps() { KEPS=1 REACT=${2:-1e11} writeCase "$1" yes "$ARDEN" 1 1 "type Frossling; Le 1;" heatAndDiffusiveMassTransfer; }
writeReacting() { REACT=${2:-1e11} writeCase "$1" yes "$ARDEN" 1 1 "type Frossling; Le 1;" heatAndDiffusiveMassTransfer; }
writeKind() {  # kind dir
    case $1 in
        linear) writeLinear "$2" ;; antoine) writeAntoine "$2" ;; henry) writeHenry "$2" ;;
        reacting) writeReacting "$2" ;; keps) writeKeps "$2" ;;
    esac
}
storeOf() {
    case $1 in
        henry) echo "$STORE air.liquid" ;; reacting) echo "$STORE CO.gas CO2.gas H2.gas" ;;
        keps) echo "$STORE CO.gas CO2.gas H2.gas k.gas epsilon.gas" ;; *) echo "$STORE" ;;
    esac
}
compareOf() {
    case $1 in
        henry) echo "$COMPARE air.liquid" ;; reacting) echo "$COMPARE CO.gas CO2.gas H2.gas" ;;
        keps) echo "$COMPARE CO.gas CO2.gas H2.gas k.gas epsilon.gas" ;; *) echo "$COMPARE" ;;
    esac
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in linear antoine henry reacting keps; do
        c=$WORK/$k
        rm -rf "${c:?}"
        writeKind $k "$c"
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed ($k)"; exit 1; }
        mkdir -p "$REF/$k"
        for f in $(storeOf $k); do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$k/$f.gz"; done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

fail=0
for k in linear antoine henry reacting keps; do
    ref=$WORK/ref-$k
    rm -rf "${ref:?}"; mkdir -p "$ref"
    for f in $(storeOf $k); do gunzip -c "$REF/$k/$f.gz" > "$ref/$f"; done
    c=$WORK/$k
    rm -rf "${c:?}"
    writeKind $k "$c"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed ($k)"; exit 1; }
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed ($k)"; tail -20 "$c/log.vela"; exit 1; }
    if grep -q "\[approximated\]" "$c/log.vela"; then
        echo "FAIL: $k ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$c/log.vela" | head -3; exit 1
    fi
    grep -q "min/mean/max mDot = -" "$c/log.vela" || { echo "FAIL: $k has no evaporation (negative mDot)"; fail=1; }
    if python3 "$FIELDS" "$c/$END_TIME" "$ref" "$TOL" $(compareOf $k); then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
    # Must-fail controls.
    ctl=$WORK/control-$k
    rm -rf "${ctl:?}"
    if [ $k = linear ]; then
        writeLinear "$ctl" 1.05; what="Lewis number 1.05"
        grep -q "Le 1.05" "$ctl/constant/fvModels" || { echo "control edit failed ($k)"; exit 1; }
    elif [ $k = antoine ]; then
        writeAntoine "$ctl" 1; what="nIter 1"
        grep -q "nIter 1;" "$ctl/constant/fvModels" || { echo "control edit failed ($k)"; exit 1; }
    elif [ $k = henry ]; then
        writeHenry "$ctl" 0.018; what="Henry constant 0.018"
        grep -q "k (0.018)" "$ctl/constant/fvModels" || { echo "control edit failed ($k)"; exit 1; }
    elif [ $k = keps ]; then
        writeKeps "$ctl"; what="epsilon.gas source 1.5e-3"
        sed -i 's/uniformValue 1.5e-4;/uniformValue 1.5e-3;/' "$ctl/0/epsilon.gas"
        grep -q "uniformValue 1.5e-3;" "$ctl/0/epsilon.gas" || { echo "control edit failed ($k)"; exit 1; }
    else
        writeReacting "$ctl" 1.1e11; what="rate constant A 1.1e11"
        grep -q "A 1.1e11;" "$ctl/constant/chemistryProperties.gas" || { echo "control edit failed ($k)"; exit 1; }
    fi
    cp -r "$c/constant/polyMesh" "$ctl/constant/"
    (cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the $k control"; exit 1; }
    if python3 "$FIELDS" "$ctl/$END_TIME" "$ref" "$TOL" $(compareOf $k) > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the phase change ($what)"; fail=1
    else
        echo "PASS must-fail control ($what)"
    fi
done

[ $fail = 0 ] && echo "of13EulerEvaporation: all cases passed" || { echo "of13EulerEvaporation: FAILED"; exit 1; }

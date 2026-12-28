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
# Second case (fourPhase): four isothermal phases (water, oil, mercury, air)
# (with OpenFOAM 13's phaseMap function, alpha.map compared too)
# in a 2-D tank of 16 x 16 cells, segregated drag only, interface
# compression and constant surface tension on every pair (phaseSystem::solve
# compression flux, surface tension in the pressure corrector), walls with a
# 90 degree contact angle, no reference phase; 20 steps of 0.1 ms.
# Must-fail control: the air-water surface tension 1% higher.
#
# Third case: see writeCaseMRF. Must-fail control: omega 1% higher.
#
# Fourth case (sst): the column with phase turbulence, kOmegaSST in the air
# and kOmegaSSTSato in the water, both with fvModels
# phaseTurbulenceStabilisation (alphaInversion 0.1), wall functions on the
# walls and the turbulent heat flux (unityLewisEddyDiffusivity, alphat
# predicted in each energy corrector). Must-fail control: the air's
# alphaInversion 0.11.
#
# Fifth case (mass): the column with an fvModels massSource of air (phase
# air) in the cell holding a point of the water pocket: continuity, the
# compressibility equation (pEqnComp -= source/rho), momentum and energy,
# with uniformInletOutlet sources of U.air and T.air (the energy source is
# the he of T's source value). Must-fail control: massFlowRate 1% higher.
#
# Sixth case (forces): the sst case with interfacial forces on air
# dispersed in water: a wallDamped Tomiyama lift (constant aspect ratio,
# cosine damping with zeroInNearWallCells), Antal wall lubrication and
# Burns turbulent dispersion (momentumTransferSystem::Fs into the pressure
# corrector's explicit force fluxes). Must-fail control: Burns sigma 1%
# higher.
#
# Case ipptd: the forces case with implicitPhasePressure (the alpha
# diffusion alphaDByAf from the Burns turbulent dispersion alone, as in
# pipeBend) and nSubCycles as a function of the Courant number
# (polynomial (1 4): ceil(1 + 4 Co) sub-cycles). Must-fail controls:
# implicitPhasePressure off; polynomial (1 0) (one sub-cycle).
#
# Case cav: the sst case with OpenFOAM 13's Kunz cavitation between the
# water and the air (the liquid listed after the vapour in phases, so the
# interface's phase order reverses the coefficients), pSat inside the
# column's hydrostatic range, limitPressure with a max, Spalding's law on
# the water walls, the Jayatilleke thermal wall function on both phases and
# the yPlus(phase=water) and patchCutLayerAverage function objects.
# Must-fail controls: Cv 1.01; the water's Jayatilleke Prt 0.9.
#
# Seventh case (wedge): the forces case on a 5 degree axisymmetric wedge
# (an annulus about the column's axis): the wedge values of the momentum
# H, HbyA and force fields, which carry no flux through the wedge patches.
#
# Eighth case (keps): the sst case with kEpsilon in both phases
# (OpenFOAM 13's construction bound epsilon >= Cmu k^2/(nutMaxCoeff nu),
# epsilon wall functions). Must-fail control: the water's C2 1.94.
#
# Ninth case (mixture): the keps case with mixtureKEpsilon in both phases
# (OpenFOAM 13 form: km and epsilonm read, epsilonmWallFunction, the
# liquid's model solving with the (air in water) dispersed drag and
# virtual mass, epsilonm bounded with Cc2). km and epsilonm are convected
# with linearUpwind limited, whose gradient is gradSchemes' "limited"
# (cellLimited), not grad(km) (VelaCFD used grad(km): km 100% off).
# Must-fail control: the water's Cp 0.3.
#
# Tenth case (les): the keps case with LES, continuousGasKEqn in the air and
# NicenoKEqn in the water (cubeRootVol delta, the (air in water) dispersed
# drag in the bubble production). Must-fail control: the water's Cmub 0.66.
#
# Eleventh case (bed): a packed particle bed in air, fluidised from below
# (phasePressure on the particles with the packing limit reached,
# implicitPhasePressure, GidaspowErgunWenYu drag, continuous blending,
# interstitialInletVelocity, no reference phase). The implicit alpha solve
# is converged (minIter): OpenFOAM's one-iteration PBiCGStab stop is not
# reproducible to round-off and exp(preAlphaExp alpha) amplifies it.
# Must-fail control: the particles' g0 1010.
#
# Twelfth case (kt): the bed with kineticTheory on the particles
# (JohnsonJacksonSchaeffer friction, Johnson-Jackson wall slip and granular
# temperature conditions) and air as the reference phase (whose fraction is
# not in the first step's mixture flux). Must-fail control: the restitution
# coefficient e 0.808.
#
# Thirteenth case (face): kt with PIMPLE faceMomentum yes (OpenFOAM 13's
# facePressureCorrector: face momentum equations without the ddt terms,
# face drag max(interpolate(alpha_d), residualAlpha_d) interpolate(Ki), no
# ddtCorr, p_rgh not reset first, U = reconstruct(phi)). Must-fail control:
# the same case with faceMomentum no.
#
# Fourteenth case (iate): keps with the IATE diameter model on the air
# (wake entrainment and random coalescence, turbulent break-up with a low
# critical Weber number so that it acts). Must-fail control: Cti 0.0935.
# iateLU: the same with kappai convected by "Gauss linearUpwind limited"
# (gradSchemes limited = cellLimited Gauss linear 1): linearUpwind takes
# the gradient it names. Must-fail control: linearUpwind grad(kappai.air).
# Must-fail control: the virtual-mass coefficient 1% higher.
#
# Population-balance cases (pb, pbLehr, pbPrince, pbMass): see their writers.
# pbTwo: pbLehr split into two isothermal velocity groups (air1 with the
# three smallest size groups, air2 with the rest, equal fractions at the
# start, which OpenFOAM 13's phaseTurbulenceStabilisation then treats as one
# phase); 3 steps. Must-fail control: air2's first size group 2.6 mm.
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
END_IPP=0.005
COMPARE="alpha.air U.air U.water p_rgh p T.air@300 T.water@350"
STORE="alpha.air U.air U.water p_rgh p T.air T.water"
END4=0.002
STORE_SST="alpha.air U.air U.water p_rgh T.air T.water k.air k.water omega.air omega.water nut.air nut.water"
COMPARE_SST="alpha.air U.air U.water p_rgh T.air@300 T.water@350 k.air k.water omega.air omega.water nut.air nut.water"
STORE_CAV="alpha.air U.air U.water p_rgh T.air T.water k.air k.water omega.air omega.water nut.air nut.water alphat.air alphat.water"
COMPARE_CAV="alpha.air U.air U.water p_rgh T.air@300 T.water@350 k.air k.water omega.air omega.water nut.air nut.water alphat.air alphat.water"
STORE_MIX="alpha.air U.air U.water p_rgh T.air T.water k.air k.water epsilon.air epsilon.water nut.air nut.water km epsilonm"
COMPARE_MIX="alpha.air U.air U.water p_rgh T.air@300 T.water@350 k.air k.water epsilon.air epsilon.water nut.air nut.water km epsilonm"
STORE_LES="alpha.air U.air U.water p_rgh T.air T.water k.air k.water nut.air nut.water"
COMPARE_LES="alpha.air U.air U.water p_rgh T.air@300 T.water@350 k.air k.water nut.air nut.water"
STORE_KEPS="alpha.air U.air U.water p_rgh T.air T.water k.air k.water epsilon.air epsilon.water nut.air nut.water"
COMPARE_KEPS="alpha.air U.air U.water p_rgh T.air@300 T.water@350 k.air k.water epsilon.air epsilon.water nut.air nut.water"
STORE_MASS="alpha.air U.air U.water p_rgh T.air T.water"
COMPARE_MASS="alpha.air U.air U.water p_rgh T.air@300 T.water@350"
STORE_BED="alpha.particles alpha.air U.particles U.air p_rgh T.particles T.air"
COMPARE_BED="alpha.particles alpha.air U.particles U.air p_rgh T.particles@300 T.air@300"
END_BED=0.0006
PSD_FILES="f0.air f1.air f2.air f3.air f4.air f5.air"
STORE_PB="alpha.air U.air U.water p_rgh d.air f1.air f2.air f3.air f4.air f5.air k.water epsilon.water"
STORE_UF="Uf.air Uf.water Uf.oil Uf.mercury"
STORE_PB2="alpha.air1 alpha.air2 U.air1 U.air2 U.water p_rgh d.air1 d.air2 f1.air1 f2.air1 f3.air2 f4.air2 k.air1 k.air2 k.water epsilon.water dragForce.water liftForce.water virtualMassForce.water"
END_PB2=0.015
STORE_IATE="alpha.air U.air U.water p_rgh kappai.air d.air k.water epsilon.water k.air"
COMPARE_IATE="alpha.air U.air U.water p_rgh kappai.air d.air k.water epsilon.water k.air"
STORE_KT="alpha.particles U.particles U.air p_rgh T.particles T.air Theta.particles nut.particles"
COMPARE_KT="alpha.particles U.particles U.air p_rgh T.particles@300 T.air@300 Theta.particles nut.particles"
STORE4="alpha.water alpha.oil alpha.mercury alpha.air U.water U.oil U.mercury U.air p_rgh p"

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

addPhaseMap() {  # dir: the phaseMap function (OpenFOAM 13 damBreak4phase's #includeFunc phaseMap)
    cat >> "$1/system/controlDict" <<'EOF'
functions
{
    phaseMap { type phaseMap; libs ("libmultiphaseEulerFunctionObjects.so"); writeControl writeTime; }
}
EOF
}

writeCase4() {  # dir
    local c=$1 ph
    mkdir -p "$c/constant" "$c/system" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.1 0 0) (0.1 0.1 0) (0 0.1 0)
    (0 0 0.01) (0.1 0 0.01) (0.1 0.1 0.01) (0 0.1 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) (16 16 1) simpleGrading (1 1 1) );
boundary
(
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    atmosphere { type patch; faces ((3 7 6 2)); }
    defaultFaces { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
solver multiphaseEuler;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.002; deltaT 0.0001;
writeControl timeStep; writeInterval 20;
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
    "alpha.*" { nCorrectors 1; nSubCycles 3; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    p_rghFinal { $p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; }
}
PIMPLE
{
    nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0;
    faceMomentum no; VmDdtCorrection no; dragCorrection yes;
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
      echo "phases (water oil mercury air);"
      for ph in water oil mercury air; do
          echo "$ph { type pureIsothermalPhaseModel; diameterModel none; residualAlpha 1e-3; }"
      done
      cat <<'EOF'
blending { default { type segregated; } }
surfaceTension
{
    air_water { type constant; sigma 0.07; }
    air_oil { type constant; sigma 0.032; }
    air_mercury { type constant; sigma 0.486; }
    water_oil { type constant; sigma 0.03; }
    water_mercury { type constant; sigma 0.415; }
    oil_mercury { type constant; sigma 0.4; }
}
interfaceCompression
{
    air_water 1; air_oil 1; air_mercury 1; water_oil 1; water_mercury 1; oil_mercury 1;
}
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<'EOF'
drag
{
    air_segregatedWith_water { type segregated; m 0.1; n 8; }
    air_segregatedWith_oil { type segregated; m 0.1; n 8; }
    air_segregatedWith_mercury { type segregated; m 0.1; n 8; }
    water_segregatedWith_oil { type segregated; m 0.1; n 8; }
    water_segregatedWith_mercury { type segregated; m 0.1; n 8; }
    oil_segregatedWith_mercury { type segregated; m 0.1; n 8; }
}
virtualMass {}
lift {}
wallLubrication {}
turbulentDispersion {}
EOF
    } > "$c/constant/momentumTransfer"
    local rho mu
    for ph in water oil mercury air; do
        { header dictionary "momentumTransport.$ph"; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.$ph"
        case $ph in
            water) rho="equationOfState rhoConst; specie specie; energy sensibleInternalEnergy; } mixture { specie { molWeight 18; } equationOfState { rho 1000; }"; mu=1e-3 ;;
            oil) rho="equationOfState rhoConst; specie specie; energy sensibleInternalEnergy; } mixture { specie { molWeight 160; } equationOfState { rho 500; }"; mu=5e-4 ;;
            mercury) rho="equationOfState rhoConst; specie specie; energy sensibleInternalEnergy; } mixture { specie { molWeight 200; } equationOfState { rho 13529; }"; mu=1.1e-3 ;;
            air) rho="equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; } mixture { specie { molWeight 28.9; }"; mu=1.84e-5 ;;
        esac
        { header dictionary "physicalProperties.$ph"
          echo "thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst; $rho"
          echo "thermodynamics { Cp 4195; hf 0; } transport { mu $mu; Pr 1; } }"
        } > "$c/constant/physicalProperties.$ph"
    done

    # Fractions (cells i fastest, 6.25 mm cells): water in the left column
    # (x < 0.04, y < 0.06), oil above it (x < 0.04, 0.06 < y < 0.08), mercury
    # on the floor to the right (x > 0.07, y < 0.03), air elsewhere.
    local fb="defaultFaces { type empty; }"
    for ph in water oil mercury air; do
        local field
        field=$(python3 -c '
import sys
ph=sys.argv[1]; v=[]
for j in range(16):
    for i in range(16):
        x=(i+0.5)*0.00625; y=(j+0.5)*0.00625
        p="water" if x<0.04 and y<0.06 else "oil" if x<0.04 and y<0.08 else "mercury" if x>0.07 and y<0.03 else "air"
        v.append("1" if p==ph else "0")
print("nonuniform List<scalar> 256 (" + " ".join(v) + ")")' $ph)
        { header volScalarField "alpha.$ph"
          echo "dimensions []; internalField $field; boundaryField {"
          local others="" o
          for o in water oil mercury air; do [ $o != $ph ] && others="$others $o { theta0 90; }"; done
          echo "walls { type alphaContactAngle; contactAngleProperties {$others } value uniform 0; }"
          local inv=0
          [ $ph = air ] && inv=1
          echo "atmosphere { type inletOutlet; phi phi.$ph; inletValue uniform $inv; value uniform $inv; } $fb }"
        } > "$c/0/alpha.$ph"
        { header volVectorField "U.$ph"
          echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {"
          echo "walls { type noSlip; }"
          echo "atmosphere { type pressureInletOutletVelocity; phi phi.$ph; value uniform (0 0 0); } $fb }"
        } > "$c/0/U.$ph"
        { header volScalarField "T.$ph"
          echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField {"
          echo "walls { type zeroGradient; }"
          echo "atmosphere { type inletOutlet; phi phi.$ph; inletValue uniform 300; value uniform 300; } $fb }"
        } > "$c/0/T.$ph"
    done
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "walls { type calculated; value uniform 1e5; } atmosphere { type calculated; value uniform 1e5; } $fb }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "walls { type fixedFluxPressure; value uniform 1e5; }"
      echo "atmosphere { type prghTotalPressure; p0 uniform 1e5; U U.air; phi phi.air; rho rho.air; value uniform 1e5; } $fb }"
    } > "$c/0/p_rgh"
}

# Third case (mrf): the fourPhase tank closed at the top, its lower half a
# rotating MRF zone (60 rpm about the tank's axis) with a rotating floor
# (MRFnoSlip), every phase incompressible (air rhoConst) so that p_rgh takes
# the pressureReference; 20 steps of 0.1 ms.
writeCaseMRF() {  # dir
    local c=$1
    writeCase4 "$c"
    python3 - "$c" <<'PYEOF'
import re, sys
c = sys.argv[1]
def edit(path, fn):
    p = c + "/" + path
    s = open(p).read()
    s2 = fn(s)
    assert s2 != s, path
    open(p, "w").write(s2)
edit("system/blockMeshDict", lambda s: s.replace(
    "(0 0 0) (0.1 0 0) (0.1 0.1 0) (0 0.1 0)\n    (0 0 0.01) (0.1 0 0.01) (0.1 0.1 0.01) (0 0.1 0.01)",
    "(0 0 0) (0.1 0 0) (0.1 0.05 0) (0 0.05 0) (0 0 0.01) (0.1 0 0.01) (0.1 0.05 0.01) (0 0.05 0.01)\n"
    "    (0.1 0.1 0) (0 0.1 0) (0.1 0.1 0.01) (0 0.1 0.01)").replace(
    "blocks ( hex (0 1 2 3 4 5 6 7) (16 16 1) simpleGrading (1 1 1) );",
    "blocks ( hex (0 1 2 3 4 5 6 7) rotor (16 8 1) simpleGrading (1 1 1) hex (3 2 8 9 7 6 10 11) (16 8 1) simpleGrading (1 1 1) );").replace(
    "    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }\n    atmosphere { type patch; faces ((3 7 6 2)); }\n    defaultFaces { type empty; faces ((0 3 2 1) (4 5 6 7)); }",
    "    rotor { type wall; faces ((1 5 4 0)); }\n    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (3 7 11 9) (8 10 6 2) (9 11 10 8)); }\n"
    "    defaultFaces { type empty; faces ((0 3 2 1) (4 5 6 7) (3 9 8 2) (7 6 10 11)); }"))
open(c + "/constant/MRFProperties", "w").write(
    "FoamFile { format ascii; class dictionary; object MRFProperties; }\n"
    "MRF { cellZone rotor; origin (0.05 0.05 0); axis (0 0 1); omega 60 [rpm]; }\n")
edit("system/fvSolution", lambda s: s.replace("faceMomentum no; VmDdtCorrection no;", "pRefCell 0; pRefValue 1e5;\n    faceMomentum no; VmDdtCorrection no;"))
edit("constant/physicalProperties.air", lambda s: s.replace("equationOfState perfectGas;", "equationOfState rhoConst;").replace(
    "specie { molWeight 28.9; }", "specie { molWeight 28.9; } equationOfState { rho 1; }"))
for ph in ["water", "oil", "mercury", "air"]:
    def a(s):
        w = re.search(r"walls \{ type alphaContactAngle;.*?value uniform 0; \}", s).group(0)
        s = s.replace(w, w + " " + w.replace("walls {", "rotor {", 1))
        return re.sub(r"atmosphere \{[^}]*\}", "", s)
    edit("0/alpha." + ph, a)
    edit("0/U." + ph, lambda s: re.sub(r"atmosphere \{[^}]*\}", "rotor { type MRFnoSlip; }", s))
    edit("0/T." + ph, lambda s: re.sub(r"atmosphere \{[^}]*\}", "rotor { type zeroGradient; }", s))
edit("0/p", lambda s: s.replace("atmosphere { type calculated; value uniform 1e5; }", "rotor { type calculated; value uniform 1e5; }"))
edit("0/p_rgh", lambda s: re.sub(r"atmosphere \{[^}]*\}", "rotor { type fixedFluxPressure; value uniform 1e5; }", s))
PYEOF
}

writeCaseMRFslip() {  # dir: mrf with the rotor walls slipping in the rotating frame
    local c=$1
    writeCaseMRF "$c"
    sed -i 's/rotor { type MRFnoSlip; }/rotor { type MRFslip; }/' "$c/0/U.water" "$c/0/U.air" "$c/0/U.oil"
    grep -q "MRFslip" "$c/0/U.water" || { echo "case edit failed (mrfslip)"; exit 1; }
}

writeCaseMulesCorr() {  # dir: fourPhase with the semi-implicit MULESCorr alpha algorithm
    local c=$1
    writeCase4 "$c"
    python3 - "$c/system/fvSolution" <<'PYEOF'
import sys
p = sys.argv[1]
s = open(p).read()
a = '"alpha.*" { nCorrectors 1; nSubCycles 3; }'
assert a in s, p
s = s.replace(a, '"alpha.*" { nCorrectors 3; nSubCycles 3; MULESCorr yes; MULESCorrRelax 0.5;'
              ' MULES { nIter 1; globalBounds yes; } solver smoothSolver; smoother symGaussSeidel;'
              ' tolerance 1e-15; relTol 0; minIter 6; }')
open(p, "w").write(s)
PYEOF
}

writeCaseSST() {  # dir
    local c=$1
    writeCase "$c"
    python3 - "$c" <<'PYEOF'
import sys
c = sys.argv[1]
def edit(path, fn):
    p = c + "/" + path
    s = open(p).read()
    s2 = fn(s)
    assert s2 != s, path
    open(p, "w").write(s2)
def write(path, text):
    open(c + "/" + path, "w").write(text)
def field(cls, name, dims, value, inlet, outlet, walls):
    return ("FoamFile { format ascii; class %s; object %s; }\n" % (cls, name) +
            "dimensions %s; internalField uniform %s; boundaryField {\n" % (dims, value) +
            "inlet { %s } outlet { %s } walls { %s } frontAndBack { type empty; } }\n" % (inlet, outlet, walls))
for ph, model in (("air", "kOmegaSST"), ("water", "kOmegaSSTSato")):
    write("constant/momentumTransport." + ph,
          "FoamFile { format ascii; class dictionary; object momentumTransport; }\n"
          "simulationType RAS; RAS { model %s; turbulence on; }\n" % model)
    io = "type inletOutlet; phi phi.%s; inletValue uniform %s; value uniform %s;"
    write("0/k." + ph, field("volScalarField", "k." + ph, "[0 2 -2 0 0 0 0]", "3.75e-5",
          "type fixedValue; value uniform 3.75e-5;", io % (ph, "3.75e-5", "3.75e-5"),
          "type kqRWallFunction; value uniform 3.75e-5;"))
    write("0/omega." + ph, field("volScalarField", "omega." + ph, "[0 0 -1 0 0 0 0]", "4.4", "type fixedValue; value uniform 4.4;",
          io % (ph, "4.4", "4.4"), "type omegaWallFunction; value uniform 4.4;"))
    write("0/nut." + ph, field("volScalarField", "nut." + ph, "[0 2 -1 0 0 0 0]", "1e-8", "type calculated; value uniform 1e-8;",
          "type calculated; value uniform 1e-8;", "type nutkWallFunction; value uniform 1e-8;"))
    write("0/alphat." + ph, field("volScalarField", "alphat." + ph, "[1 -1 -1 0 0 0 0]", "0", "type calculated; value uniform 0;",
          "type calculated; value uniform 0;", "type compressible::alphatWallFunction; Prt 0.85; value uniform 0;"))
write("constant/fvModels", "FoamFile { format ascii; class dictionary; object fvModels; }\n"
      "stabAir { type phaseTurbulenceStabilisation; libs (\"libmultiphaseEulerFvModels.so\"); phase air; alphaInversion 0.1; }\n"
      "stabWater { type phaseTurbulenceStabilisation; libs (\"libmultiphaseEulerFvModels.so\"); phase water; alphaInversion 0.1; }\n")
edit("system/fvSchemes", lambda s: s.replace('    div((((alpha*rho)*nuEff)', '    "div\\(alphaRhoPhi,(k|omega)\\)" Gauss upwind;\n    div((((alpha*rho)*nuEff)')
     .rstrip() + "\nwallDist { method meshWave; }\n")
edit("system/fvSolution", lambda s: s.replace('    "e.*"', '    "(k|omega).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }\n    "e.*"'))
PYEOF
}

writeCaseKEps() {  # dir
    local c=$1
    writeCaseSST "$c"
    python3 - "$c" <<'PYEOF'
import os, sys
c = sys.argv[1]
for ph in ("air", "water"):
    p = c + "/constant/momentumTransport." + ph
    s = open(p).read()
    s2 = s.replace("model kOmegaSST;", "model kEpsilon;").replace("model kOmegaSSTSato;", "model kEpsilon;")
    assert s2 != s, p
    open(p, "w").write(s2)
    s = open(c + "/0/omega." + ph).read()
    s = (s.replace("omega." + ph, "epsilon." + ph).replace("[0 0 -1 0 0 0 0]", "[0 2 -3 0 0 0 0]")
          .replace("omegaWallFunction", "epsilonWallFunction").replace("4.4", "1.5e-5"))
    open(c + "/0/epsilon." + ph, "w").write(s)
    os.remove(c + "/0/omega." + ph)
for f in ("system/fvSchemes", "system/fvSolution"):
    p = c + "/" + f
    s = open(p).read()
    s2 = s.replace("(k|omega)", "(k|epsilon)")
    assert s2 != s, p
    open(p, "w").write(s2)
PYEOF
}

writeCaseMixture() {  # dir
    local c=$1
    writeCaseKEps "$c"
    python3 - "$c" <<'PYEOF'
import sys
c = sys.argv[1]
def edit(path, fn):
    p = c + "/" + path
    s = open(p).read()
    s2 = fn(s)
    assert s2 != s, path
    open(p, "w").write(s2)
for ph in ("air", "water"):
    edit("constant/momentumTransport." + ph, lambda s: s.replace("model kEpsilon;", "model mixtureKEpsilon;"))
for n, src in (("km", "k.water"), ("epsilonm", "epsilon.water")):
    s = open(c + "/0/" + src).read()
    s = (s.replace("object " + src, "object " + n).replace("phi phi.water", "phi phim")
          .replace("kqRWallFunction", "zeroGradient").replace("epsilonWallFunction", "epsilonmWallFunction"))
    open(c + "/0/" + n, "w").write(s)
open(c + "/constant/fvModels", "w").write("FoamFile { format ascii; class dictionary; object fvModels; }\n")
edit("system/fvSchemes", lambda s: s.replace('    "div\\(alphaRhoPhi,(k|epsilon)\\)" Gauss upwind;',
     '    "div\\(alphaRhoPhi,(k|epsilon)\\)" Gauss upwind;\n    "div\\(phim,(k|epsilon)m\\)" Gauss linearUpwind limited;'))
edit("system/fvSchemes", lambda s: s.replace("gradSchemes { default Gauss linear; }",
     "gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; }"))
PYEOF
}

writeCaseLES() {  # dir
    local c=$1
    writeCaseKEps "$c"
    python3 - "$c" <<'PYEOF'
import os, sys
c = sys.argv[1]
for ph, model in (("air", "continuousGasKEqn"), ("water", "NicenoKEqn")):
    open(c + "/constant/momentumTransport." + ph, "w").write(
        "FoamFile { format ascii; class dictionary; object momentumTransport; }\n"
        "simulationType LES; LES { model %s; turbulence on; delta cubeRootVol; cubeRootVolCoeffs {} }\n" % model)
    os.remove(c + "/0/epsilon." + ph)
open(c + "/constant/fvModels", "w").write("FoamFile { format ascii; class dictionary; object fvModels; }\n")
PYEOF
}

writeCaseForces() {  # dir
    local c=$1
    writeCaseSST "$c"
    python3 - "$c/constant/momentumTransfer" <<'PYEOF'
import sys
p = sys.argv[1]
s = open(p).read()
s2 = (s.replace("lift {}", "lift { air_dispersedIn_water { type wallDamped;"
                " lift { type Tomiyama; aspectRatio { type constant; E0 1; } }"
                " wallDamping { type cosine; Cd 1.0; zeroInNearWallCells yes; } } }")
       .replace("wallLubrication {}", "wallLubrication { air_dispersedIn_water { type Antal; Cw1 -0.01; Cw2 0.05; } }")
       .replace("turbulentDispersion {}", "turbulentDispersion { air_dispersedIn_water { type Burns; sigma 0.7; } }"))
assert s2.count("air_dispersedIn_water {") >= 3 + s.count("air_dispersedIn_water {"), p
open(p, "w").write(s2)
PYEOF
}

writeCaseIppTd() {  # dir [nSubCycles function]
    local c=$1 ns=${2:-"polynomial (1 4)"}
    writeCaseForces "$c"
    # One time step: the column turns chaotic in the second (OpenFOAM 13
    # drifts 3e-2 from its own 3e-10 K nudge by 0.02 s).
    sed -i "s/endTime $END_TIME; deltaT 0.005;/endTime $END_IPP; deltaT 0.005;/; s/writeInterval 4;/writeInterval 1;/" "$c/system/controlDict"
    grep -q "endTime $END_IPP;" "$c/system/controlDict" || { echo "ipptd controlDict edit failed"; exit 1; }
    python3 - "$c/system/fvSolution" "$ns" <<'PYEOF'
import sys
p, ns = sys.argv[1], sys.argv[2]
s = open(p).read()
a = '"alpha.*" { nCorrectors 1; nSubCycles 2; }'
assert a in s, p
s = s.replace(a, '"alpha.*" { nCorrectors 1; nSubCycles %s; implicitPhasePressure yes;'
              ' solver PBiCGStab; preconditioner DIC; tolerance 1e-14; relTol 0; minIter 6; }' % ns)
open(p, "w").write(s)
PYEOF
}

writeCaseCav() {  # dir: sst with Kunz cavitation between the water and the air
    local c=$1
    writeCaseSST "$c"
    python3 - "$c" <<'PYEOF'
import re, sys
c = sys.argv[1]
def edit(path, fn):
    p = c + "/" + path
    s = open(p).read()
    s2 = fn(s)
    assert s2 != s, path
    open(p, "w").write(s2)
# Spalding's law on the water walls (its y+ iterated from the wall nut),
# the Jayatilleke thermal wall function on both phases.
edit("0/nut.water", lambda s: s.replace("nutkWallFunction", "nutUSpaldingWallFunction"))
for ph in ("air", "water"):
    edit("0/alphat." + ph, lambda s: s.replace("compressible::alphatWallFunction",
                                               "compressible::alphatJayatillekeWallFunction"))
# The liquid listed second in phases: its index is above the vapour's.
edit("constant/fvModels", lambda s: s + "cavitation\n{\n    type multiphaseEuler::cavitation;\n"
     "    libs (\"libmultiphaseEulerFvModels.so\");\n    phases (water air);\n    energySemiImplicit no;\n"
     "    model Kunz;\n    pSat 1.02e5;\n    UInf 10;\n    tInf 1;\n    Cc 1;\n    Cv 1;\n}\n")
edit("system/fvConstraints", lambda s: s.replace("limitp { type limitPressure; min 1e4; }",
                                                 "limitp { type limitPressure; min 1e4; max 1.03e5; }"))
edit("system/controlDict", lambda s: s + "functions\n{\n"
     "    yPlusWater { type yPlus; libs (\"libfieldFunctionObjects.so\"); phase water; "
     "executeControl writeTime; writeControl writeTime; }\n"
     "    wallPressure { type patchCutLayerAverage; libs (\"libfieldFunctionObjects.so\"); patch walls; "
     "direction (0 1 0); nPoints 8; fields (p U.water); axis default; setFormat raw; "
     "writeControl writeTime; }\n}\n")
PYEOF
}

writeCaseWedge() {  # dir
    local c=$1
    writeCaseForces "$c"
    python3 - "$c" <<'PYEOF'
import glob, math, sys
c = sys.argv[1]
# A 5 degree axisymmetric wedge about the column's axis (y), an annulus from
# r = 0.005 to 0.075 with walls on both radii, front and back wedge patches.
ca, sa = math.cos(math.radians(2.5)), math.sin(math.radians(2.5))
v = []
for z in (-1, 1):
    for r, y in ((0.005, 0), (0.075, 0), (0.075, 0.5), (0.005, 0.5)):
        v.append("(%.17g %.17g %.17g)" % (r * ca, y, z * r * sa))
p = c + "/system/blockMeshDict"
s = open(p).read()
i, j = s.index("vertices"), s.index("blocks")
s = s[:i] + "vertices\n(\n    " + " ".join(v) + "\n);\n" + s[j:]
s2 = s.replace("frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }",
               "front { type wedge; faces ((0 3 2 1)); }\n    back { type wedge; faces ((4 5 6 7)); }")
assert s2 != s, p
open(p, "w").write(s2)
for f in glob.glob(c + "/0/*"):
    s = open(f).read()
    s2 = s.replace("frontAndBack { type empty; }", "front { type wedge; } back { type wedge; }")
    assert s2 != s, f
    open(f, "w").write(s2)
PYEOF
}

writeCaseMass() {  # dir
    local c=$1
    writeCase "$c"
    cat > "$c/constant/fvModels" <<'EOF'
FoamFile { format ascii; class dictionary; object fvModels; }
massSource
{
    type massSource;
    phase air;
    cellZone { type containsPoints; points ((0.0625 0.1125 0.0125)); }
    massFlowRate 2e-4;
}
EOF
    printf '\nsources { massSource { type uniformInletOutlet; uniformInletValue (0 -0.5 0); } }\n' >> "$c/0/U.air"
    printf '\nsources { massSource { type uniformInletOutlet; uniformInletValue 320; } }\n' >> "$c/0/T.air"
}

writeCaseBed() {  # dir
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
startFrom startTime; startTime 0; stopAt endTime; endTime $END_BED; deltaT 2e-4;
writeControl timeStep; writeInterval 3;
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
    div(phi,alpha) Gauss upwind;
    div(phir,alpha) Gauss upwind;
    div(alphaRhoPhi,U) Gauss upwind;
    div(phi,U) Gauss upwind;
    "div\(alphaRhoPhi,(h|e)\)" Gauss upwind;
    div(alphaRhoPhi,K) Gauss upwind;
    div(alphaRhoPhi,(p|rho)) Gauss upwind;
    div((((alpha.air*rho.air)*nuEff.air)*dev2(T(grad(U.air))))) Gauss linear;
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
    "alpha.*"
    {
        nCorrectors 1; nSubCycles 3; implicitPhasePressure yes;
        solver PBiCGStab; preconditioner DIC; tolerance 1e-14; relTol 0; minIter 6;
    }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    p_rghFinal { $p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    "e.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE
{
    nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
    faceMomentum no; VmDdtCorrection no; dragCorrection no;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary phaseProperties
      cat <<'EOF'
phases (particles air);
particles
{
    type purePhaseModel;
    diameterModel constant;
    constantCoeffs { d 3e-4; }
    alphaMax 0.555;
    residualAlpha 1e-6;
}
air { type purePhaseModel; diameterModel none; residualAlpha 0; }
blending { default { type continuous; phase air; } }
surfaceTension { particles_air { type constant; sigma 0; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<'EOF'
drag { particles_dispersedIn_air { type GidaspowErgunWenYu; } }
virtualMass {}
lift {}
wallLubrication {}
turbulentDispersion {}
EOF
    } > "$c/constant/momentumTransfer"
    { header dictionary heatTransfer
      echo "particles_dispersedIn_air { type RanzMarshall; residualAlpha 1e-4; }"
    } > "$c/constant/heatTransfer"
    { header dictionary momentumTransport.particles
      echo "simulationType RAS;"
      echo "RAS { model phasePressure; turbulence on; phasePressureCoeffs { preAlphaExp 500; expMax 1000; g0 1000; } }"
    } > "$c/constant/momentumTransport.particles"
    { header dictionary momentumTransport.air; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.air"
    { header dictionary physicalProperties.particles
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 100; }
    equationOfState { rho 2500; }
    thermodynamics { Cp 6000; hf 0; }
    transport { mu 0; Pr 1; }
}
EOF
    } > "$c/constant/physicalProperties.particles"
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

    # The bed: particles near the packing limit below y = 0.2 with a small
    # sideways variation, so the phase pressure acts from the first step.
    local fb="frontAndBack { type empty; }"
    local ap aa
    ap=$(python3 -c '
v=[]
for j in range(20):
    for i in range(6):
        v.append(repr(0.548 + 0.003*(i%3)) if j < 8 else "0")
print("nonuniform List<scalar> 120 (" + " ".join(v) + ")")')
    aa=$(python3 -c '
v=[]
for j in range(20):
    for i in range(6):
        v.append(repr(1 - (0.548 + 0.003*(i%3))) if j < 8 else "1")
print("nonuniform List<scalar> 120 (" + " ".join(v) + ")")')
    { header volScalarField alpha.particles
      echo "dimensions []; internalField $ap; boundaryField {"
      echo "inlet { type zeroGradient; } outlet { type zeroGradient; } walls { type zeroGradient; } $fb }"
    } > "$c/0/alpha.particles"
    { header volScalarField alpha.air
      echo "dimensions []; internalField $aa; boundaryField {"
      echo "inlet { type zeroGradient; } outlet { type zeroGradient; } walls { type zeroGradient; } $fb }"
    } > "$c/0/alpha.air"
    { header volVectorField U.air
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0.25 0); boundaryField {"
      echo "inlet { type interstitialInletVelocity; inletVelocity uniform (0 0.25 0); alpha alpha.air; value uniform (0 0.25 0); }"
      echo "outlet { type pressureInletOutletVelocity; phi phi.air; value uniform (0 0.25 0); }"
      echo "walls { type noSlip; } $fb }"
    } > "$c/0/U.air"
    { header volVectorField U.particles
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {"
      echo "inlet { type fixedValue; value uniform (0 0 0); } outlet { type fixedValue; value uniform (0 0 0); }"
      echo "walls { type fixedValue; value uniform (0 0 0); } $fb }"
    } > "$c/0/U.particles"
    for ph in particles air; do
        { header volScalarField "T.$ph"
          echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300; boundaryField {"
          if [ $ph = air ]; then
              echo "inlet { type fixedValue; value uniform 300; }"
              echo "outlet { type inletOutlet; phi phi.air; inletValue uniform 300; value uniform 300; }"
          else
              echo "inlet { type zeroGradient; } outlet { type zeroGradient; }"
          fi
          echo "walls { type zeroGradient; } $fb }"
        } > "$c/0/T.$ph"
    done
    local f dm
    for f in nut.particles alphat.particles; do
        dm="[0 2 -1 0 0 0 0]"
        [ $f = alphat.particles ] && dm="[1 -1 -1 0 0 0 0]"
        { header volScalarField "$f"
          echo "dimensions $dm; internalField uniform 0; boundaryField {"
          echo "inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }"
          echo "walls { type calculated; value uniform 0; } $fb }"
        } > "$c/0/$f"
    done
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
}

STORE_BED14="$STORE_BED alphaRhoPhi.particles alphaRhoPhi.air alpha.map UMean.air UPrime2Mean.air pMean pPrime2Mean"
writeCaseBed14() {  # dir [banner version]: the bed as an OpenFOAM 14 case, with a phaseMap function object
    writeCaseBed "$1"; banner14 "$1" "${2:-14}"
    { header dictionary functions
      echo 'phaseMap { type phaseMap; libs ("libmultiphaseEulerFunctionObjects.so"); writeControl writeTime; }'
      # OpenFOAM 13/14 name the averages of U.air UMean.air, UPrime2Mean.air (p: pMean, pPrime2Mean).
      echo 'average { type fieldAverage; libs ("libfieldFunctionObjects.so"); mean yes; prime2Mean yes; fields (U.air p); writeControl writeTime; }'
    } > "$1/system/functions"
}

writeCasePB14() {  # dir: pb in OpenFOAM 14's population balance layout (uniform
    # sphericalDiameters, one coalescence and one breakup model by name)
    local c=$1
    writeCasePB "$c"; banner14 "$c"
    python3 - "$c" <<'PYEOF'
import sys
p = sys.argv[1] + "/constant/phaseProperties"
s = open(p).read()
i = s.index("    diameterModel velocityGroup;"); j = s.index("    residualAlpha", i)
s = s[:i] + ("    diameterModel\n    {\n        type populationBalance;\n        populationBalance bubbles;\n"
             "        nGroups 6;\n    }\n") + s[j:]
assert "populationBalances (bubbles);\n" in s
s = s.replace("populationBalances (bubbles);\n", "")
i = s.index("populationBalanceCoeffs\n{"); j = s.index("\n}\n", s.index("breakupModels", i)) + 3
s = s[:i] + ("bubbles\n{\n    continuousPhase water;\n"
             "    sphericalDiameters { type uniform; min 1e-3; max 3.5e-3; }\n"
             "    shapeModel spherical;\n    coalescenceModel AdachiStuartFokkink;\n"
             "    breakupModel\n    {\n        type Kusters;\n        daughterSizeDistributionModel Laakkonen;\n"
             "        C4 2;\n        B 1e-8;\n        dP 2.5e-7;\n        Df 2.4;\n    }\n}\n") + s[j:]
open(p, "w").write(s)
PYEOF
}

banner14() {  # dir: an OpenFOAM 14 banner on the controlDict (Vela then takes 14's forms)
    local d=$1/system/controlDict t
    t=$(cat "$d")
    { printf '%s\n' '/*--------------------------------*- C++ -*----------------------------------*\' \
        '  =========                 |' \
        '  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox' \
        '   \\    /   O peration     | Website:  https://openfoam.org' \
        "    \\\\  /    A nd           | Version:  ${2:-14}" \
        '     \\/     M anipulation  |' \
        '\*---------------------------------------------------------------------------*/'
      printf '%s\n' "$t"; } > "$d"
}

writeCaseKT() {  # dir
    local c=$1
    writeCaseBed "$c"
    python3 - "$c" <<'PYEOF'
import sys
c = sys.argv[1]
def edit(f, a, b):
    p = c + "/" + f
    s = open(p).read()
    assert a in s, (p, a)
    open(p, "w").write(s.replace(a, b, 1))
open(c + "/constant/momentumTransport.particles", "w").write(
    "FoamFile { format ascii; class dictionary; object momentumTransport.particles; }\n"
    "simulationType RAS;\n"
    "RAS { model kineticTheory; turbulence on; kineticTheoryCoeffs {\n"
    "    equilibrium off; e 0.8; alphaMinFriction 0.5; residualAlpha 1e-4;\n"
    "    granularViscosityModel Gidaspow; granularConductivityModel Gidaspow;\n"
    "    granularPressureModel Lun; frictionalStressModel JohnsonJacksonSchaeffer;\n"
    "    radialModel SinclairJackson;\n"
    "    JohnsonJacksonSchaefferCoeffs { Fr 0.05; eta 2; p 5; phi 28.5; alphaDeltaMin 0.01; } } }\n")
edit("constant/phaseProperties", "phases (particles air);", "phases (particles air);\nreferencePhase air;")
# (The packing limit of the tutorial: 0.555 makes the frictional pressure
# of the 0.55 bed blow up.)
edit("constant/phaseProperties", "alphaMax 0.555;", "alphaMax 0.62;")
edit("0/U.particles", "walls { type fixedValue; value uniform (0 0 0); }",
     "walls { type JohnsonJacksonParticleSlip; specularityCoefficient 0.01; value uniform (0 0 0); }")
open(c + "/0/Theta.particles", "w").write(
    "FoamFile { format ascii; class volScalarField; object Theta.particles; }\n"
    "dimensions [0 2 -2 0 0 0 0]; internalField uniform 0; boundaryField {\n"
    "inlet { type fixedValue; value uniform 1e-4; } outlet { type zeroGradient; }\n"
    "walls { type JohnsonJacksonParticleTheta; restitutionCoefficient 0.8; specularityCoefficient 0.01;"
    " value uniform 1e-4; }\n"
    "frontAndBack { type empty; } }\n")
edit("system/fvSchemes", "div(phi,U) Gauss upwind;",
     "div(phi,U) Gauss upwind;\n    div(alphaRhoPhi.particles,Theta.particles) Gauss upwind;")
# A converged granular temperature: it is ~1e-13 above the bed, where a
# 1e-14 tolerance leaves solver noise in the kinetic viscosity.
edit("system/fvSolution", '"e.*"',
     '"Theta.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-30; relTol 0; minIter 1; maxIter 50; }\n    "e.*"')
PYEOF
}

writeCaseIATE() {  # dir
    local c=$1
    writeCaseKEps "$c"
    python3 - "$c" <<'PYEOF'
import sys
c = sys.argv[1]
def edit(f, a, b):
    p = c + "/" + f
    s = open(p).read()
    assert a in s, (p, a)
    open(p, "w").write(s.replace(a, b, 1))
edit("constant/phaseProperties", "    diameterModel isothermal;\n    isothermalCoeffs { d0 4e-3; p0 1e5; }",
     "    diameterModel IATE;\n    IATECoeffs { dMax 1e-2; dMin 1e-4; residualAlpha 1e-6; sources (\n"
     "        wakeEntrainmentCoalescence { Cwe 0.002; }\n"
     "        randomCoalescence { Crc 0.04; C 3; alphaMax 0.75; }\n"
     "        turbulentBreakUp { Cti 0.085; WeCr 1e-3; } ); }")
s = open(c + "/0/k.air").read()
s = (s.replace("object k.air", "object kappai.air").replace("[0 2 -2 0 0 0 0]", "[0 -1 0 0 0 0 0]")
      .replace("3.75e-5", "1500").replace("kqRWallFunction", "zeroGradient"))
open(c + "/0/kappai.air", "w").write(s)
edit("system/fvSchemes", "    div(alphaRhoPhi,K) Gauss upwind;", "    div(alphaRhoPhi,K) Gauss upwind;\n    div(phi.air,kappai.air) Gauss upwind;")
edit("system/fvSolution", '    "e.*"', '    "kappai.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }\n    "e.*"')
PYEOF
}

writeCaseIATELU() {  # dir: iate with kappai convected by linearUpwind with a named gradient
    local c=$1 grad=${2:-limited}
    writeCaseIATE "$c"
    python3 - "$c" "$grad" <<'PYEOF'
import sys
c, grad = sys.argv[1], sys.argv[2]
def edit(f, a, b):
    p = c + "/" + f
    s = open(p).read()
    assert a in s, (p, a)
    open(p, "w").write(s.replace(a, b, 1))
edit("system/fvSchemes", "div(phi.air,kappai.air) Gauss upwind;", "div(phi.air,kappai.air) Gauss linearUpwind %s;" % grad)
edit("system/fvSchemes", "gradSchemes { default Gauss linear; }", "gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; }")
PYEOF
}

writeCasePB() {  # dir: keps (RNG water) with an OpenFOAM 13 population balance on the air
    local c=$1
    writeCaseKEps "$c"
    python3 - "$c" <<'PYEOF'
import sys
c = sys.argv[1]
def edit(f, a, b):
    p = c + "/" + f
    s = open(p).read()
    assert a in s, (p, a)
    open(p, "w").write(s.replace(a, b, 1))
dSph = ["1e-3", "1.5e-3", "2e-3", "2.5e-3", "3e-3", "3.5e-3"]
fs = ["0.05", "0.15", "0.3", "0.3", "0.15", "0.05"]
edit("constant/phaseProperties", "phases (air water);", "phases (air water);\npopulationBalances (bubbles);")
edit("constant/phaseProperties", "    diameterModel isothermal;\n    isothermalCoeffs { d0 4e-3; p0 1e5; }",
     "    diameterModel velocityGroup;\n    velocityGroupCoeffs\n    {\n        populationBalance bubbles;\n"
     "        shapeModel spherical;\n        sizeGroups (" + " ".join("{ dSph %s; }" % d for d in dSph) + ");\n    }")
edit("constant/phaseProperties", "blending\n{", "populationBalanceCoeffs\n{\n    bubbles\n    {\n"
     "        continuousPhase water;\n        coalescenceModels ( AdachiStuartFokkink {} );\n"
     "        binaryBreakupModels ();\n        breakupModels\n        (\n            Kusters\n            {\n"
     "                daughterSizeDistributionModel Laakkonen;\n                C4 2;\n                B 1e-8;\n"
     "                dP 2.5e-7;\n                Df 2.4;\n            }\n        );\n    }\n}\nblending\n{")
# A 2% air background, so no cell starts empty: f in cells that fill from
# nothing is f-flux over a 1e-6 alpha and turns alpha round-off into 1e-9.
import re
p = c + "/0/alpha.air"
s = open(p).read()
m = re.search(r"List<scalar> \d+ \(([^)]*)\)", s)
s = s[:m.start(1)] + " ".join("0.02" if v == "0" else v for v in m.group(1).split()) + s[m.end(1):]
open(p, "w").write(s)
t = open(c + "/0/k.air").read().replace("kqRWallFunction", "zeroGradient")
for i, v in enumerate(fs):
    s = t.replace("object k.air", "object f%d.air" % i).replace("[0 2 -2 0 0 0 0]", "[0 0 0 0 0 0 0]").replace("3.75e-5", v)
    open(c + "/0/f%d.air" % i, "w").write(s)
edit("system/fvSchemes", "    div(alphaRhoPhi,K) Gauss upwind;", '    div(alphaRhoPhi,K) Gauss upwind;\n    "div\\(alphaPhi.air,f.*\\)" Gauss upwind;')
# RNGkEpsilon water, SaffmanMei lift and an OpenFOAM 13 mixing-length inlet
# (its own Cmu 0.09, not the RNG model's 0.0845).
edit("constant/momentumTransport.water", "model kEpsilon;", "model RNGkEpsilon;")
edit("constant/momentumTransfer", "lift {}", "lift { air_dispersedIn_water { type SaffmanMei; residualRe 1e-3; } }")
edit("0/epsilon.water", "inlet { type fixedValue; value uniform 1.5e-5; }",
     "inlet { type turbulentMixingLengthDissipationRateInlet; mixingLength 0.01; k k.water; value uniform 1.5e-5; }")
edit("system/fvSolution", '    "e.*"', '    "f.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; }\n'
     '    bubbles { nCorrectors 1; tolerance 1e-4; scale true; solveOnFinalIterOnly true; }\n    "e.*"')
PYEOF
}

writeCasePSD() {  # dir: pb with its size groups from fDefault.air, set by populationBalanceSetSizeDistribution
    local c=$1
    writeCasePB "$c"
    rm -f "$c"/0/f[0-9]*.air
    python3 - "$c" <<'PYEOF'
import sys
c = sys.argv[1]
t = open(c + "/0/k.air").read().replace("kqRWallFunction", "zeroGradient")
open(c + "/0/fDefault.air", "w").write(
    t.replace("object k.air", "object fDefault.air").replace("[0 2 -2 0 0 0 0]", "[0 0 0 0 0 0 0]").replace("3.75e-5", "0"))
# Diameters between and beyond the size groups (1 .. 3.5 mm), given by
# number (Q 0): the volume weighting d^3 and the basis functions decide.
open(c + "/constant/initialDistribution.air", "w").write(
    "(\n    (2.2e-3 0.3)\n    (0.8e-3 0.1)\n    (1.2e-3 0.2)\n    (1.7e-3 0.4)\n"
    "    (2.75e-3 0.25)\n    (3.2e-3 0.1)\n    (3.9e-3 0.05)\n)\n")
open(c + "/system/setSizes", "w").write(
    "FoamFile { format ascii; class dictionary; object setSizes; }\n"
    "type populationBalanceSetSizeDistribution;\nlibs (\"libmultiphaseEulerFunctionObjects.so\");\n"
    "phase air;\ndistribution\n{\n    type multiFixedValue;\n    Q 0;\n"
    "    file \"constant/initialDistribution.air\";\n}\nwriteControl writeTime;\n")
open(c + "/system/decomposeParDict", "w").write(
    "FoamFile { format ascii; class dictionary; object decomposeParDict; }\n"
    "numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n")
PYEOF
}

writeCasePBLehr() {  # dir: pb with LehrMilliesMewes coalescence and binary breakup
    local c=$1
    writeCasePB "$c"
    python3 - "$c" <<'PYEOF'
import sys
p = sys.argv[1] + "/constant/phaseProperties"
s = open(p).read()
i = s.index("        coalescenceModels"); j = s.index("    }\n}\nblending")
s = s[:i] + ("        coalescenceModels ( LehrMilliesMewes { uCrit 0.1; alphaMax 0.6; } );\n"
             "        binaryBreakupModels ( LehrMilliesMewes {} );\n        breakupModels ();\n") + s[j:]
open(p, "w").write(s)
# Strong turbulence, so that the binary breakup acts (d/L of order 1).
for f, a, b in (("k.water", "internalField uniform 3.75e-5;", "internalField uniform 0.01;"),
                ("epsilon.water", "internalField uniform 1.5e-5;", "internalField uniform 10;")):
    p = sys.argv[1] + "/0/" + f
    s = open(p).read()
    assert a in s, (p, a)
    open(p, "w").write(s.replace(a, b, 1))
PYEOF
}

writeCasePBPrince() {  # dir: pbLehr with PrinceBlanch coalescence (all three mechanisms)
    local c=$1
    writeCasePBLehr "$c"
    sed -i 's/coalescenceModels ( LehrMilliesMewes { uCrit 0.1; alphaMax 0.6; } );/coalescenceModels ( PrinceBlanch { turbulence on; buoyancy on; laminarShear on; C1 0.05; } );/' "$c/constant/phaseProperties"
    grep -q "PrinceBlanch" "$c/constant/phaseProperties" || { echo "case edit failed (pbPrince)"; exit 1; }
}

writeCasePBMass() {  # dir: pbLehr with a massSource of air (size groups from `sources`, one from fDefault)
    local c=$1
    writeCasePBLehr "$c"
    python3 - "$c" <<'PYEOF'
import os, sys
c = sys.argv[1]
def addsrc(f, body):
    p = c + "/0/" + f
    s = open(p).read().rstrip()
    open(p, "w").write(s + "\nsources { massSource { " + body + " } }\n")
addsrc("U.air", "type uniformFixedValue; uniformValue (0 0.1 0);")
addsrc("T.air", "type uniformFixedValue; uniformValue 300;")
addsrc("k.air", "type internal;")
addsrc("epsilon.air", "type internal;")
for i in (0, 1, 2, 3, 5):
    addsrc("f%d.air" % i, "type uniformFixedValue; uniformValue %s;" % ("1" if i == 2 else "0"))
s = open(c + "/0/f4.air").read().replace("object f4.air", "object fDefault.air")
open(c + "/0/fDefault.air", "w").write(s)
os.remove(c + "/0/f4.air")
addsrc("fDefault.air", "type uniformFixedValue; uniformValue 0;")
p = c + "/constant/fvModels"
open(p, "a").write("massSource { type massSource; phase air; cellZone all; massFlowRate 1e-4; }\n")
PYEOF
}

writeCasePBTwo() {  # dir: pbLehr split into two velocity groups (air1: groups 0-2, air2: 3-5), isothermal
    local c=$1
    writeCasePBLehr "$c"
    python3 - "$c" <<'PYEOF'
import os, re, sys
c = sys.argv[1]
AIR = re.compile(r"(?<![A-Za-z0-9])air(?![A-Za-z0-9])")
ENTRY = re.compile(r"([A-Za-z_]*(?<![A-Za-z0-9])air(?![A-Za-z0-9])[A-Za-z_]*) (\{[^{}]*\})")
def rd(f): return open(c + "/" + f).read()
def wr(f, s): open(c + "/" + f, "w").write(s)
def sub2(s, n): return AIR.sub(n, s).replace("stabAir", "stabA" + n[1:])
def dupEntries(s):
    # Every pair entry "<pair naming air> { ... }", once for air1 and once for air2.
    return ENTRY.sub(lambda m: sub2(m.group(0), "air1") + " " + sub2(m.group(0), "air2"), s)
def dupLines(s, skip=()):
    # Every other line naming the air phase, once for each.
    out = []
    for l in s.split("\n"):
        if AIR.search(l) and not any(k in l for k in skip):
            out += [sub2(l, "air1"), sub2(l, "air2")]
        else:
            out.append(l)
    return "\n".join(out)
pp = rd("constant/phaseProperties")
i = pp.index("\nair\n{"); j = pp.index("\n}\n", i) + 3
block = pp[i + 1:j]
d = re.findall(r"\{ dSph ([^;]*); \}", block)
assert len(d) == 6
def group(name, ds):
    b = block.replace("air\n{", name + "\n{", 1)
    return re.sub(r"sizeGroups \(.*\);", "sizeGroups (" + " ".join("{ dSph %s; }" % x for x in ds) + ");", b)
pp = pp[:i + 1] + group("air1", d[:3]) + group("air2", d[3:]) + pp[j:]
pp = pp.replace("phases (air water);", "phases (air1 air2 water);").replace("purePhaseModel", "pureIsothermalPhaseModel")
pp = dupEntries(pp)
wr("constant/phaseProperties", dupLines(pp, skip=("phases (", "surfaceTension")))
for f in ("constant/momentumTransfer", "constant/heatTransfer"):
    wr(f, dupLines(dupEntries(rd(f)), skip=("_",)))
for f in ("constant/fvModels", "system/fvSchemes"):
    wr(f, dupLines(rd(f)))
wr("0/p_rgh", AIR.sub("air1", rd("0/p_rgh")))
for f in ("physicalProperties", "momentumTransport"):
    for n in ("air1", "air2"):
        wr("constant/%s.%s" % (f, n), AIR.sub(n, rd("constant/%s.air" % f)))
    os.remove(c + "/constant/%s.air" % f)
half = lambda m: repr(float(m.group(0)) / 2)
num = r"-?\d+(\.\d+)?([eE][-+]?\d+)?"
for f in sorted(os.listdir(c + "/0")):
    if not f.endswith(".air"):
        continue
    s = rd("0/" + f)
    base = f[:-4]
    if base.startswith("f"):
        k = int(base[1:])
        n = "air1" if k < 3 else "air2"
        # f renormalised within its group (0.05 0.15 0.3 | 0.3 0.15 0.05 -> 0.1 0.3 0.6 | 0.6 0.3 0.1)
        s = re.sub(r"uniform (" + num + ")", lambda m: "uniform " + repr(float(m.group(1)) * 2), s)
        wr("0/%s.%s" % (base, n), AIR.sub(n, s))
    else:
        for n in ("air1", "air2"):
            t = AIR.sub(n, s)
            if base == "alpha":
                h, sep, rest = t.partition("internalField")
                m = re.match(r"(\s*nonuniform List<scalar> \d+ \()([^)]*)\)", rest)
                rest = m.group(1) + " ".join(repr(float(v) / 2) for v in m.group(2).split()) + ")" + rest[m.end():]
                rest = re.sub(r"uniform (" + num + ")", lambda m: "uniform " + repr(float(m.group(1)) / 2), rest)
                t = h + sep + rest
            wr("0/%s.%s" % (base, n), t)
    os.remove(c + "/0/" + f)
PYEOF
    sed -i "s/endTime $END_TIME;/endTime $END_PB2;/; s/writeInterval 4;/writeInterval 3;/" "$c/system/controlDict"
    grep -q "endTime $END_PB2;" "$c/system/controlDict" || { echo "case edit failed (pbTwo)"; exit 1; }
    # The water is in two pairs: OpenFOAM 13's phaseForces sums each force over them.
    { header dictionary functions
      echo 'phaseForces { type phaseForces; libs ("libmultiphaseEulerFunctionObjects.so"); phase water; writeControl writeTime; }'
    } > "$c/system/functions"
}

writeCaseFace() {  # dir
    local c=$1
    writeCaseKT "$c"
    sed -i 's/faceMomentum no;/faceMomentum yes;/' "$c/system/fvSolution"
    grep -q "faceMomentum yes;" "$c/system/fvSolution" || { echo "case edit failed (face)"; exit 1; }
}

if [ "${MAKE_REFERENCE14:-}" = 1 ]; then
    # OpenFOAM 14 sourced: the bed with an OpenFOAM 14 banner.
    c=$WORK/caseBed14
    rm -rf "${c:?}"; writeCaseBed14 "$c"; mkdir -p "$REF/bed14"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (bed14)"; exit 1; }
    for f in $STORE_BED14; do gzip -9 -n -c "$c/$END_BED/$f" > "$REF/bed14/$f.gz"; done
    c=$WORK/casePB14
    rm -rf "${c:?}"; writeCasePB14 "$c"; mkdir -p "$REF/pb14"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (pb14)"; exit 1; }
    for f in $STORE_PB; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/pb14/$f.gz"; done
    echo "OpenFOAM 14 reference written to $REF/bed14 ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    c=$WORK/case
    rm -rf "${c:?}"; writeCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $STORE; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$f.gz"; done
    c=$WORK/case4
    rm -rf "${c:?}"; writeCase4 "$c"; addPhaseMap "$c"; mkdir -p "$REF/fourPhase"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (fourPhase)"; exit 1; }
    for f in $STORE4 alpha.map; do gzip -9 -n -c "$c/$END4/$f" > "$REF/fourPhase/$f.gz"; done
    c=$WORK/caseMulesCorr
    rm -rf "${c:?}"; writeCaseMulesCorr "$c"; mkdir -p "$REF/mulesCorr"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (mulesCorr)"; exit 1; }
    for f in $STORE4; do gzip -9 -n -c "$c/$END4/$f" > "$REF/mulesCorr/$f.gz"; done
    c=$WORK/caseMRF
    rm -rf "${c:?}"; writeCaseMRF "$c"; mkdir -p "$REF/mrf"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (mrf)"; exit 1; }
    for f in $STORE4 $STORE_UF; do gzip -9 -n -c "$c/$END4/$f" > "$REF/mrf/$f.gz"; done
    c=$WORK/caseMRFslip
    rm -rf "${c:?}"; writeCaseMRFslip "$c"; mkdir -p "$REF/mrfslip"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (mrfslip)"; exit 1; }
    for f in $STORE4; do gzip -9 -n -c "$c/$END4/$f" > "$REF/mrfslip/$f.gz"; done
    c=$WORK/caseSST
    rm -rf "${c:?}"; writeCaseSST "$c"; mkdir -p "$REF/sst"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (sst)"; exit 1; }
    for f in $STORE_SST; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/sst/$f.gz"; done
    c=$WORK/caseForces
    rm -rf "${c:?}"; writeCaseForces "$c"; mkdir -p "$REF/forces"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (forces)"; exit 1; }
    for f in $STORE_SST; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/forces/$f.gz"; done
    c=$WORK/caseIppTd
    rm -rf "${c:?}"; writeCaseIppTd "$c"; mkdir -p "$REF/ipptd"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (ipptd)"; exit 1; }
    for f in $STORE_SST; do gzip -9 -n -c "$c/$END_IPP/$f" > "$REF/ipptd/$f.gz"; done
    c=$WORK/refCav
    rm -rf "${c:?}"; writeCaseCav "$c"; mkdir -p "$REF/cav"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (cav)"; exit 1; }
    for f in $STORE_CAV; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/cav/$f.gz"; done
    gzip -9 -n -c "$c/postProcessing/yPlusWater/0/yPlus.water.dat" > "$REF/cav/yPlus.water.dat.gz"
    gzip -9 -n -c "$c/postProcessing/wallPressure/$END_TIME/patchCutLayerAverage.xy" > "$REF/cav/patchCutLayerAverage.xy.gz"
    c=$WORK/caseMass
    rm -rf "${c:?}"; writeCaseMass "$c"; mkdir -p "$REF/mass"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (mass)"; exit 1; }
    for f in $STORE_MASS; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/mass/$f.gz"; done
    c=$WORK/caseWedge
    rm -rf "${c:?}"; writeCaseWedge "$c"; mkdir -p "$REF/wedge"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (wedge)"; exit 1; }
    for f in $STORE_SST; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/wedge/$f.gz"; done
    c=$WORK/caseKEps
    rm -rf "${c:?}"; writeCaseKEps "$c"; mkdir -p "$REF/keps"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (keps)"; exit 1; }
    for f in $STORE_KEPS; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/keps/$f.gz"; done
    c=$WORK/caseMixture
    rm -rf "${c:?}"; writeCaseMixture "$c"; mkdir -p "$REF/mixture"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (mixture)"; exit 1; }
    for f in $STORE_MIX; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/mixture/$f.gz"; done
    c=$WORK/caseLES
    rm -rf "${c:?}"; writeCaseLES "$c"; mkdir -p "$REF/les"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (les)"; exit 1; }
    for f in $STORE_LES; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/les/$f.gz"; done
    c=$WORK/caseBed
    rm -rf "${c:?}"; writeCaseBed "$c"; mkdir -p "$REF/bed"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (bed)"; exit 1; }
    for f in $STORE_BED; do gzip -9 -n -c "$c/$END_BED/$f" > "$REF/bed/$f.gz"; done
    c=$WORK/caseKT
    rm -rf "${c:?}"; writeCaseKT "$c"; mkdir -p "$REF/kt"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (kt)"; exit 1; }
    for f in $STORE_KT; do gzip -9 -n -c "$c/$END_BED/$f" > "$REF/kt/$f.gz"; done
    c=$WORK/caseFace
    rm -rf "${c:?}"; writeCaseFace "$c"; mkdir -p "$REF/face"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (face)"; exit 1; }
    for f in $STORE_KT; do gzip -9 -n -c "$c/$END_BED/$f" > "$REF/face/$f.gz"; done
    c=$WORK/casePB
    rm -rf "${c:?}"; writeCasePB "$c"; mkdir -p "$REF/pb"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (pb)"; exit 1; }
    for f in $STORE_PB; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/pb/$f.gz"; done
    c=$WORK/casePSD
    rm -rf "${c:?}"; writeCasePSD "$c"; mkdir -p "$REF/psd/processor0" "$REF/psd/processor1"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        foamPostProcess -solver multiphaseEuler -func setSizes > log.psd 2>&1 &&
        mpirun -np 2 foamPostProcess -parallel -solver multiphaseEuler -func setSizes > log.psdPar 2>&1) ||
        { echo "OpenFOAM failed (psd)"; exit 1; }
    for f in $PSD_FILES; do
        for d in . processor0 processor1; do sed '1,/^FoamFile/{/^FoamFile/!d}' "$c/$d/0/$f" | gzip -9 -n > "$REF/psd/$d/$f.gz"; done
    done
    c=$WORK/casePBL
    rm -rf "${c:?}"; writeCasePBLehr "$c"; mkdir -p "$REF/pbLehr"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (pbLehr)"; exit 1; }
    for f in $STORE_PB; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/pbLehr/$f.gz"; done
    c=$WORK/casePBP
    rm -rf "${c:?}"; writeCasePBPrince "$c"; mkdir -p "$REF/pbPrince"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (pbPrince)"; exit 1; }
    for f in $STORE_PB; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/pbPrince/$f.gz"; done
    c=$WORK/casePBM
    rm -rf "${c:?}"; writeCasePBMass "$c"; mkdir -p "$REF/pbMass"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (pbMass)"; exit 1; }
    for f in $STORE_PB; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/pbMass/$f.gz"; done
    rm -rf "${c:?}"; writeCasePBTwo "$c"; mkdir -p "$REF/pbTwo"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (pbTwo)"; exit 1; }
    for f in $STORE_PB2; do gzip -9 -n -c "$c/$END_PB2/$f" > "$REF/pbTwo/$f.gz"; done
    c=$WORK/caseIATE
    rm -rf "${c:?}"; writeCaseIATE "$c"; mkdir -p "$REF/iate"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (iate)"; exit 1; }
    for f in $STORE_IATE; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/iate/$f.gz"; done
    c=$WORK/caseIATELU
    rm -rf "${c:?}"; writeCaseIATELU "$c"; mkdir -p "$REF/iateLU"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (iateLU)"; exit 1; }
    for f in $STORE_IATE; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/iateLU/$f.gz"; done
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

# fourPhase.
ref4=$WORK/ref4
rm -rf "${ref4:?}"; mkdir -p "$ref4"
for f in $STORE4; do gunzip -c "$REF/fourPhase/$f.gz" > "$ref4/$f"; done
c4=$WORK/case4
rm -rf "${c4:?}"; writeCase4 "$c4"; addPhaseMap "$c4"
(cd "$c4" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (fourPhase)"; exit 1; }
(cd "$c4" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (fourPhase)"; tail -20 "$c4/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$c4/log.vela"; then
    echo "FAIL: fourPhase ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$c4/log.vela" | head -3; exit 1
fi
compare4() {  # dir
    python3 "$FIELDS" "$1/$END4" "$ref4" "$TOL" $STORE4
}
if compare4 "$c4"; then echo "PASS fourPhase"; else echo "FAIL fourPhase"; fail=1; fi
# OpenFOAM 13's phaseMap function: alpha.map = sum_i i alpha_i (cells and
# patches), written at the write time.
gunzip -c "$REF/fourPhase/alpha.map.gz" > "$ref4/alpha.map"
if python3 "$FIELDS" "$c4/$END4" "$ref4" "$TOL" alpha.map &&
    [ "$(sed -n '/^boundaryField/,$p' "$c4/$END4/alpha.map" | grep -c 'type *calculated')" = \
      "$(sed -n '/^boundaryField/,$p' "$ref4/alpha.map" | grep -c 'type *calculated')" ]; then
    echo "PASS fourPhase phaseMap"
else
    echo "FAIL fourPhase phaseMap"; fail=1
fi
ctl4=$WORK/control4
rm -rf "${ctl4:?}"; cp -r "$c4" "$ctl4"; rm -rf "${ctl4:?}/$END4"
sed -i 's/air_water { type constant; sigma 0.07; }/air_water { type constant; sigma 0.0707; }/' "$ctl4/constant/phaseProperties"
grep -q "sigma 0.0707" "$ctl4/constant/phaseProperties" || { echo "control edit failed (fourPhase)"; exit 1; }
(cd "$ctl4" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the fourPhase control"; exit 1; }
if compare4 "$ctl4" > "$ctl4/compare.log" 2>&1; then
    cat "$ctl4/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the surface tension"; fail=1
else
    echo "PASS must-fail control (air-water sigma +1%)"
fi

# mulesCorr: fourPhase with MULESCorr (implicit upwind predictor, limited
# corrections relaxed by MULESCorrRelax).
refMc=$WORK/refMulesCorr
rm -rf "${refMc:?}"; mkdir -p "$refMc"
for f in $STORE4; do gunzip -c "$REF/mulesCorr/$f.gz" > "$refMc/$f"; done
cMc=$WORK/caseMulesCorr
rm -rf "${cMc:?}"; writeCaseMulesCorr "$cMc"
(cd "$cMc" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (mulesCorr)"; exit 1; }
(cd "$cMc" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (mulesCorr)"; tail -20 "$cMc/log.vela"; exit 1; }
compareMc() {  # dir
    python3 "$FIELDS" "$1/$END4" "$refMc" "$TOL" $STORE4
}
if compareMc "$cMc"; then echo "PASS mulesCorr"; else echo "FAIL mulesCorr"; fail=1; fi
ctlMc=$WORK/controlMulesCorr
rm -rf "${ctlMc:?}"; cp -r "$cMc" "$ctlMc"; rm -rf "${ctlMc:?}/$END4"
sed -i 's/MULESCorrRelax 0.5;/MULESCorrRelax 0.6;/' "$ctlMc/system/fvSolution"
grep -q "MULESCorrRelax 0.6" "$ctlMc/system/fvSolution" || { echo "control edit failed (mulesCorr)"; exit 1; }
(cd "$ctlMc" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the mulesCorr control"; exit 1; }
if compareMc "$ctlMc" > "$ctlMc/compare.log" 2>&1; then
    cat "$ctlMc/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the relaxation"; fail=1
else
    echo "PASS must-fail control (MULESCorrRelax 0.6)"
fi

# mrf.
refM=$WORK/refMRF
rm -rf "${refM:?}"; mkdir -p "$refM"
for f in $STORE4 $STORE_UF; do gunzip -c "$REF/mrf/$f.gz" > "$refM/$f"; done
cM=$WORK/caseMRF
rm -rf "${cM:?}"; writeCaseMRF "$cM"
(cd "$cM" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (mrf)"; exit 1; }
(cd "$cM" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (mrf)"; tail -20 "$cM/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cM/log.vela"; then
    echo "FAIL: mrf ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cM/log.vela" | head -3; exit 1
fi
compareM() {  # dir (with MRF zones OpenFOAM 13 also writes each phase's Uf)
    python3 "$FIELDS" "$1/$END4" "$refM" "$TOL" $STORE4 $STORE_UF
}
if compareM "$cM"; then echo "PASS mrf"; else echo "FAIL mrf"; fail=1; fi
ctlM=$WORK/controlMRF
rm -rf "${ctlM:?}"; cp -r "$cM" "$ctlM"; rm -rf "${ctlM:?}/$END4"
sed -i 's/omega 60 \[rpm\];/omega 60.6 [rpm];/' "$ctlM/constant/MRFProperties"
grep -q "omega 60.6" "$ctlM/constant/MRFProperties" || { echo "control edit failed (mrf)"; exit 1; }
(cd "$ctlM" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the mrf control"; exit 1; }
if compareM "$ctlM" > "$ctlM/compare.log" 2>&1; then
    cat "$ctlM/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the rotation"; fail=1
else
    echo "PASS must-fail control (omega +1%)"
fi

# mrfslip: OpenFOAM 13 MRFslip on the rotor walls.
refMs=$WORK/refMRFslip
rm -rf "${refMs:?}"; mkdir -p "$refMs"
for f in $STORE4; do gunzip -c "$REF/mrfslip/$f.gz" > "$refMs/$f"; done
cMsl=$WORK/caseMRFslip
rm -rf "${cMsl:?}"; writeCaseMRFslip "$cMsl"
(cd "$cMsl" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (mrfslip)"; exit 1; }
(cd "$cMsl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (mrfslip)"; tail -20 "$cMsl/log.vela"; exit 1; }
compareMsl() {  # dir
    python3 "$FIELDS" "$1/$END4" "$refMs" "$TOL" $STORE4
}
if compareMsl "$cMsl"; then echo "PASS mrfslip"; else echo "FAIL mrfslip"; fail=1; fi
ctlMsl=$WORK/controlMRFslip
rm -rf "${ctlMsl:?}"; cp -r "$cMsl" "$ctlMsl"; rm -rf "${ctlMsl:?}/$END4"
sed -i 's/rotor { type MRFslip; }/rotor { type MRFnoSlip; }/' "$ctlMsl/0/U.water"
grep -q "MRFnoSlip" "$ctlMsl/0/U.water" || { echo "control edit failed (mrfslip)"; exit 1; }
(cd "$ctlMsl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the mrfslip control"; exit 1; }
if compareMsl "$ctlMsl" > "$ctlMsl/compare.log" 2>&1; then
    cat "$ctlMsl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the slip wall"; fail=1
else
    echo "PASS must-fail control (water rotor wall MRFnoSlip)"
fi

# sst.
refS=$WORK/refSST
rm -rf "${refS:?}"; mkdir -p "$refS"
for f in $STORE_SST; do gunzip -c "$REF/sst/$f.gz" > "$refS/$f"; done
cS=$WORK/caseSST
rm -rf "${cS:?}"; writeCaseSST "$cS"
(cd "$cS" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (sst)"; exit 1; }
(cd "$cS" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (sst)"; tail -20 "$cS/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cS/log.vela"; then
    echo "FAIL: sst ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cS/log.vela" | head -3; exit 1
fi
compareS() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refS" "$TOL" $COMPARE_SST
}
if compareS "$cS"; then echo "PASS sst"; else echo "FAIL sst"; fail=1; fi
ctlS=$WORK/controlSST
rm -rf "${ctlS:?}"; cp -r "$cS" "$ctlS"; rm -rf "${ctlS:?}/$END_TIME"
sed -i 's/phase air; alphaInversion 0.1;/phase air; alphaInversion 0.11;/' "$ctlS/constant/fvModels"
grep -q "alphaInversion 0.11" "$ctlS/constant/fvModels" || { echo "control edit failed (sst)"; exit 1; }
(cd "$ctlS" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the sst control"; exit 1; }
if compareS "$ctlS" > "$ctlS/compare.log" 2>&1; then
    cat "$ctlS/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the turbulence stabilisation"; fail=1
else
    echo "PASS must-fail control (air alphaInversion 0.1 -> 0.11)"
fi

# forces.
refF=$WORK/refForces
rm -rf "${refF:?}"; mkdir -p "$refF"
for f in $STORE_SST; do gunzip -c "$REF/forces/$f.gz" > "$refF/$f"; done
cF=$WORK/caseForces
rm -rf "${cF:?}"; writeCaseForces "$cF"
(cd "$cF" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (forces)"; exit 1; }
(cd "$cF" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (forces)"; tail -20 "$cF/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cF/log.vela"; then
    echo "FAIL: forces ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cF/log.vela" | head -3; exit 1
fi
compareF() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refF" "$TOL" $COMPARE_SST
}
if compareF "$cF"; then echo "PASS forces"; else echo "FAIL forces"; fail=1; fi
ctlF=$WORK/controlForces
rm -rf "${ctlF:?}"; cp -r "$cF" "$ctlF"; rm -rf "${ctlF:?}/$END_TIME"
sed -i 's/type Burns; sigma 0.7;/type Burns; sigma 0.707;/' "$ctlF/constant/momentumTransfer"
grep -q "sigma 0.707" "$ctlF/constant/momentumTransfer" || { echo "control edit failed (forces)"; exit 1; }
(cd "$ctlF" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the forces control"; exit 1; }
if compareF "$ctlF" > "$ctlF/compare.log" 2>&1; then
    cat "$ctlF/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the turbulent dispersion"; fail=1
else
    echo "PASS must-fail control (Burns sigma +1%)"
fi

# ipptd.
refI=$WORK/refIppTd
rm -rf "${refI:?}"; mkdir -p "$refI"
for f in $STORE_SST; do gunzip -c "$REF/ipptd/$f.gz" > "$refI/$f"; done
cI=$WORK/caseIppTd
rm -rf "${cI:?}"; writeCaseIppTd "$cI"
cp -r "$cF/constant/polyMesh" "$cI/constant/"
(cd "$cI" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (ipptd)"; tail -20 "$cI/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cI/log.vela"; then
    echo "FAIL: ipptd ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cI/log.vela" | head -3; exit 1
fi
compareI() {  # dir
    # The dispersed air's U, k and omega carry OpenFOAM 13's own noise:
    # its 3e-10 K nudge of T.air moves them 4e-8..5e-7 in this step.
    python3 "$FIELDS" "$1/$END_IPP" "$refI" 2e-6 $COMPARE_SST
}
if compareI "$cI"; then echo "PASS ipptd"; else echo "FAIL ipptd"; fail=1; fi
for ctl in noipp nsub; do
    d=$WORK/controlIppTd_$ctl
    rm -rf "${d:?}"
    if [ $ctl = noipp ]; then
        writeCaseIppTd "$d"
        sed -i 's/implicitPhasePressure yes;/implicitPhasePressure no;/' "$d/system/fvSolution"
        grep -q "implicitPhasePressure no;" "$d/system/fvSolution" || { echo "control edit failed (ipptd $ctl)"; exit 1; }
    else
        writeCaseIppTd "$d" "polynomial (1 0)"
    fi
    cp -r "$cF/constant/polyMesh" "$d/constant/"
    # (Not -strict: with implicitPhasePressure off the alpha solver keys go unread.)
    (cd "$d" && "$BUILD/vela" > log.vela 2>&1) || { echo "vela failed for the ipptd control ($ctl)"; exit 1; }
    if compareI "$d" > "$d/compare.log" 2>&1; then
        cat "$d/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the change (ipptd $ctl)"; fail=1
    else
        echo "PASS must-fail control (ipptd $ctl)"
    fi
done

# cav.
refC=$WORK/refCav
rm -rf "${refC:?}"; mkdir -p "$refC"
for f in $STORE_CAV yPlus.water.dat patchCutLayerAverage.xy; do gunzip -c "$REF/cav/$f.gz" > "$refC/$f"; done
cC=$WORK/caseCav
rm -rf "${cC:?}"; writeCaseCav "$cC"
cp -r "$cF/constant/polyMesh" "$cC/constant/"
(cd "$cC" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (cav)"; tail -20 "$cC/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cC/log.vela"; then
    echo "FAIL: cav ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cC/log.vela" | head -3; exit 1
fi
compareC() {  # dir: the fields, the water's y+ rows and the wall graph
    python3 "$FIELDS" "$1/$END_TIME" "$refC" "$TOL" $COMPARE_CAV &&
        python3 - "$refC" "$1/postProcessing" "$TOL" <<'PYEOF'
import sys
ref, out, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
def rows(p):
    return [l.split() for l in open(p) if l.strip() and not l.startswith("#")]
ok = True
for name, path in (("yPlus.water.dat", "yPlusWater/0/yPlus.water.dat"),
                   ("patchCutLayerAverage.xy", "wallPressure/0.02/patchCutLayerAverage.xy")):
    a, b = rows(ref + "/" + name), rows(out + "/" + path)
    m = 0.0 if len(a) == len(b) and all(len(x) == len(y) for x, y in zip(a, b)) else float("inf")
    for x, y in zip(a, b):
        for u, v in zip(x, y):
            try:
                fu, fv = float(u), float(v)
            except ValueError:
                m = m if u == v else float("inf")
                continue
            m = max(m, abs(fu - fv) / max(abs(fu), 1e-30))
    print("  %s: max rel diff %.2e" % (name, m))
    ok = ok and m <= tol
# The wall values of the Jayatilleke alphat (the walls carry no heat flux
# here, so nothing inside sees them).
import re
def walls(p):
    t = open(p).read()
    t = t[t.index("walls", t.index("boundaryField")):]
    m = re.search(r"value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)", t)
    if m:
        return [float(x) for x in m.group(2).split()]
    return [float(re.search(r"value\s+uniform\s+([^;\s]+)", t).group(1))]
for f in ("alphat.air", "alphat.water"):
    a, b = walls(ref + "/" + f), walls(out + "/../0.02/" + f)
    m = max(abs(x - y) for x, y in zip(a, b)) / max(max(abs(x) for x in a), 1e-30) if len(a) == len(b) else float("inf")
    print("  %s walls: max rel diff %.2e" % (f, m))
    ok = ok and m <= tol
sys.exit(0 if ok else 1)
PYEOF
}
if compareC "$cC"; then echo "PASS cav"; else echo "FAIL cav"; fail=1; fi
for ctl in cv prt; do
    d=$WORK/controlCav_$ctl
    rm -rf "${d:?}"; writeCaseCav "$d"
    cp -r "$cF/constant/polyMesh" "$d/constant/"
    if [ $ctl = cv ]; then
        sed -i 's/    Cv 1;/    Cv 1.01;/' "$d/constant/fvModels"
        grep -q "Cv 1.01;" "$d/constant/fvModels" || { echo "control edit failed (cav $ctl)"; exit 1; }
    else
        sed -i 's/alphatJayatillekeWallFunction; Prt 0.85;/alphatJayatillekeWallFunction; Prt 0.9;/' "$d/0/alphat.water"
        grep -q "Prt 0.9;" "$d/0/alphat.water" || { echo "control edit failed (cav $ctl)"; exit 1; }
    fi
    (cd "$d" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the cav control ($ctl)"; exit 1; }
    if compareC "$d" > "$d/compare.log" 2>&1; then
        cat "$d/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the change (cav $ctl)"; fail=1
    else
        echo "PASS must-fail control (cav $ctl)"
    fi
done

# mass.
refMs=$WORK/refMass
rm -rf "${refMs:?}"; mkdir -p "$refMs"
for f in $STORE_MASS; do gunzip -c "$REF/mass/$f.gz" > "$refMs/$f"; done
cMs=$WORK/caseMass
rm -rf "${cMs:?}"; writeCaseMass "$cMs"
(cd "$cMs" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (mass)"; exit 1; }
(cd "$cMs" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (mass)"; tail -20 "$cMs/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cMs/log.vela"; then
    echo "FAIL: mass ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cMs/log.vela" | head -3; exit 1
fi
compareMs() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refMs" "$TOL" $COMPARE_MASS
}
if compareMs "$cMs"; then echo "PASS mass"; else echo "FAIL mass"; fail=1; fi
ctlMs=$WORK/controlMass
rm -rf "${ctlMs:?}"; cp -r "$cMs" "$ctlMs"; rm -rf "${ctlMs:?}/$END_TIME"
sed -i 's/massFlowRate 2e-4;/massFlowRate 2.02e-4;/' "$ctlMs/constant/fvModels"
grep -q "massFlowRate 2.02e-4" "$ctlMs/constant/fvModels" || { echo "control edit failed (mass)"; exit 1; }
(cd "$ctlMs" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the mass control"; exit 1; }
if compareMs "$ctlMs" > "$ctlMs/compare.log" 2>&1; then
    cat "$ctlMs/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the mass source"; fail=1
else
    echo "PASS must-fail control (massFlowRate +1%)"
fi

# wedge.
refW=$WORK/refWedge
rm -rf "${refW:?}"; mkdir -p "$refW"
for f in $STORE_SST; do gunzip -c "$REF/wedge/$f.gz" > "$refW/$f"; done
cW=$WORK/caseWedge
rm -rf "${cW:?}"; writeCaseWedge "$cW"
(cd "$cW" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (wedge)"; exit 1; }
(cd "$cW" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (wedge)"; tail -20 "$cW/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cW/log.vela"; then
    echo "FAIL: wedge ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cW/log.vela" | head -3; exit 1
fi
compareW() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refW" "$TOL" $COMPARE_SST
}
if compareW "$cW"; then echo "PASS wedge"; else echo "FAIL wedge"; fail=1; fi
ctlW=$WORK/controlWedge
rm -rf "${ctlW:?}"; cp -r "$cW" "$ctlW"; rm -rf "${ctlW:?}/$END_TIME"
sed -i 's/Cvm 0.5;/Cvm 0.505;/' "$ctlW/constant/momentumTransfer"
grep -q "Cvm 0.505;" "$ctlW/constant/momentumTransfer" || { echo "control edit failed (wedge)"; exit 1; }
(cd "$ctlW" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the wedge control"; exit 1; }
if compareW "$ctlW" > "$ctlW/compare.log" 2>&1; then
    cat "$ctlW/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the virtual mass"; fail=1
else
    echo "PASS must-fail control (wedge Cvm +1%)"
fi

# keps.
refK=$WORK/refKEps
rm -rf "${refK:?}"; mkdir -p "$refK"
for f in $STORE_KEPS; do gunzip -c "$REF/keps/$f.gz" > "$refK/$f"; done
cK=$WORK/caseKEps
rm -rf "${cK:?}"; writeCaseKEps "$cK"
(cd "$cK" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (keps)"; exit 1; }
(cd "$cK" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (keps)"; tail -20 "$cK/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cK/log.vela"; then
    echo "FAIL: keps ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cK/log.vela" | head -3; exit 1
fi
compareK() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refK" "$TOL" $COMPARE_KEPS
}
if compareK "$cK"; then echo "PASS keps"; else echo "FAIL keps"; fail=1; fi
ctlK=$WORK/controlKEps
rm -rf "${ctlK:?}"; cp -r "$cK" "$ctlK"; rm -rf "${ctlK:?}/$END_TIME"
sed -i 's/model kEpsilon;/model kEpsilon; kEpsilonCoeffs { C2 1.94; }/' "$ctlK/constant/momentumTransport.water"
grep -q "C2 1.94;" "$ctlK/constant/momentumTransport.water" || { echo "control edit failed (keps)"; exit 1; }
(cd "$ctlK" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the keps control"; exit 1; }
if compareK "$ctlK" > "$ctlK/compare.log" 2>&1; then
    cat "$ctlK/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the water's kEpsilon"; fail=1
else
    echo "PASS must-fail control (keps C2 1.94)"
fi

# mixture.
refX=$WORK/refMixture
rm -rf "${refX:?}"; mkdir -p "$refX"
for f in $STORE_MIX; do gunzip -c "$REF/mixture/$f.gz" > "$refX/$f"; done
cX=$WORK/caseMixture
rm -rf "${cX:?}"; writeCaseMixture "$cX"
(cd "$cX" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (mixture)"; exit 1; }
(cd "$cX" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (mixture)"; tail -20 "$cX/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cX/log.vela"; then
    echo "FAIL: mixture ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cX/log.vela" | head -3; exit 1
fi
compareX() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refX" "$TOL" $COMPARE_MIX
}
if compareX "$cX"; then echo "PASS mixture"; else echo "FAIL mixture"; fail=1; fi
ctlX=$WORK/controlMixture
rm -rf "${ctlX:?}"; cp -r "$cX" "$ctlX"; rm -rf "${ctlX:?}/$END_TIME"
sed -i 's/model mixtureKEpsilon;/model mixtureKEpsilon; mixtureKEpsilonCoeffs { Cp 0.3; }/' "$ctlX/constant/momentumTransport.water"
grep -q "Cp 0.3;" "$ctlX/constant/momentumTransport.water" || { echo "control edit failed (mixture)"; exit 1; }
(cd "$ctlX" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the mixture control"; exit 1; }
if compareX "$ctlX" > "$ctlX/compare.log" 2>&1; then
    cat "$ctlX/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the bubble production"; fail=1
else
    echo "PASS must-fail control (mixture Cp 0.3)"
fi

# les.
refL=$WORK/refLES
rm -rf "${refL:?}"; mkdir -p "$refL"
for f in $STORE_LES; do gunzip -c "$REF/les/$f.gz" > "$refL/$f"; done
cL=$WORK/caseLES
rm -rf "${cL:?}"; writeCaseLES "$cL"
(cd "$cL" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (les)"; exit 1; }
(cd "$cL" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (les)"; tail -20 "$cL/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cL/log.vela"; then
    echo "FAIL: les ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cL/log.vela" | head -3; exit 1
fi
compareL() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refL" "$TOL" $COMPARE_LES
}
if compareL "$cL"; then echo "PASS les"; else echo "FAIL les"; fail=1; fi
ctlL=$WORK/controlLES
rm -rf "${ctlL:?}"; cp -r "$cL" "$ctlL"; rm -rf "${ctlL:?}/$END_TIME"
sed -i 's/cubeRootVolCoeffs {} }/cubeRootVolCoeffs {} NicenoKEqnCoeffs { Cmub 0.66; } }/' "$ctlL/constant/momentumTransport.water"
grep -q "Cmub 0.66;" "$ctlL/constant/momentumTransport.water" || { echo "control edit failed (les)"; exit 1; }
(cd "$ctlL" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the les control"; exit 1; }
if compareL "$ctlL" > "$ctlL/compare.log" 2>&1; then
    cat "$ctlL/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the water's NicenoKEqn"; fail=1
else
    echo "PASS must-fail control (les Cmub 0.66)"
fi

# bed.
refB=$WORK/refBed
rm -rf "${refB:?}"; mkdir -p "$refB"
for f in $STORE_BED; do gunzip -c "$REF/bed/$f.gz" > "$refB/$f"; done
cB=$WORK/caseBed
rm -rf "${cB:?}"; writeCaseBed "$cB"
(cd "$cB" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (bed)"; exit 1; }
(cd "$cB" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (bed)"; tail -20 "$cB/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cB/log.vela"; then
    echo "FAIL: bed ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cB/log.vela" | head -3; exit 1
fi
compareB() {  # dir
    python3 "$FIELDS" "$1/$END_BED" "$refB" "$TOL" $COMPARE_BED
}
if compareB "$cB"; then echo "PASS bed"; else echo "FAIL bed"; fail=1; fi
ctlB=$WORK/controlBed
rm -rf "${ctlB:?}"; cp -r "$cB" "$ctlB"; rm -rf "${ctlB:?}/$END_BED"
sed -i 's/g0 1000;/g0 1010;/' "$ctlB/constant/momentumTransport.particles"
grep -q "g0 1010;" "$ctlB/constant/momentumTransport.particles" || { echo "control edit failed (bed)"; exit 1; }
(cd "$ctlB" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the bed control"; exit 1; }
if compareB "$ctlB" > "$ctlB/compare.log" 2>&1; then
    cat "$ctlB/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the phase pressure"; fail=1
else
    echo "PASS must-fail control (bed g0 1010)"
fi

# bedPar: the bed decomposed in two (simple 1 2 1, across the stationary
# particles), run with mpirun -parallel, reconstructed, against the same
# OpenFOAM 13 reference. The processor faces read the void fraction of the
# neighbour's cells (phi/upwind(alphaVoid)). Skipped without mpirun or an
# MPI build.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
if ! command -v mpirun > /dev/null; then
    echo "== bedPar: SKIPPED (mpirun not found)"
elif "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== bedPar: SKIPPED (VelaCFD built without MPI)"
else
    cBP=$WORK/caseBedPar
    rm -rf "${cBP:?}"; cp -r "$cB" "$cBP"; rm -rf "${cBP:?}/$END_BED"
    cat > "$cBP/system/decomposeParDict" <<'EOF'
FoamFile { format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (1 2 1); }
EOF
    (cd "$cBP" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { echo "vela decomposePar failed (bedPar)"; exit 1; }
    (cd "$cBP" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null) ||
        { echo "vela -parallel failed (bedPar)"; tail -20 "$cBP/log.vela"; exit 1; }
    (cd "$cBP" && "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "vela reconstructPar failed (bedPar)"; exit 1; }
    if compareB "$cBP"; then echo "PASS bedPar"; else echo "FAIL bedPar"; fail=1; fi
fi

# bed14: the bed as an OpenFOAM 14 case. OpenFOAM 14 holds the particles'
# phase flux at zero on their still (fixedValue 0) inlet and outlet and on
# the walls, and MULES::limitSum counts those faces as fixed. The fractions
# are compared to 1e-12: OpenFOAM 13's forms differ from 14 by about 2e-11.
# Must-fail control: the same case with an OpenFOAM 13 banner.
refB14=$WORK/refBed14
rm -rf "${refB14:?}"; mkdir -p "$refB14"
for f in $STORE_BED14; do gunzip -c "$REF/bed14/$f.gz" > "$refB14/$f"; done
cB14=$WORK/caseBed14
rm -rf "${cB14:?}"; writeCaseBed14 "$cB14"
(cd "$cB14" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (bed14)"; exit 1; }
(cd "$cB14" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (bed14)"; tail -20 "$cB14/log.vela"; exit 1; }
if grep "\[approximated\]" "$cB14/log.vela" | grep -vq "OpenFOAM 14 case is run with OpenFOAM 13"; then
    echo "FAIL: bed14 ran approximated"; grep "approximated" "$cB14/log.vela" | head -3; exit 1
fi
compareB14() {  # dir
    python3 "$FIELDS" "$1/$END_BED" "$refB14" "$TOL" $COMPARE_BED &&
        python3 "$FIELDS" "$1/$END_BED" "$refB14" 1e-12 alpha.particles alpha.air
}
if compareB14 "$cB14" && python3 "$FIELDS" "$cB14/$END_BED" "$refB14" "$TOL" alphaRhoPhi.particles alphaRhoPhi.air alpha.map UMean.air UPrime2Mean.air pMean pPrime2Mean; then
    echo "PASS bed14"
else
    echo "FAIL bed14"; fail=1
fi
# The written alphaRhoPhi and alpha.map files: OpenFOAM 14's boundary types
# (zeroFixedValue where the particles' flux is held at zero) and layout.
layout14() {  # file
    sed -n '/^boundaryField/,$p' "$1" | sed -E 's/[-+]?[0-9]+(\.[0-9]*)?([eE][-+]?[0-9]+)?/N/g'
}
for f in alphaRhoPhi.particles alphaRhoPhi.air alpha.map; do
    if diff <(layout14 "$cB14/$END_BED/$f") <(layout14 "$refB14/$f") > /dev/null; then
        echo "PASS bed14 $f boundary layout"
    else
        echo "FAIL bed14 $f boundary layout"; diff <(layout14 "$cB14/$END_BED/$f") <(layout14 "$refB14/$f") | head -10; fail=1
    fi
done
ctlB14=$WORK/controlBed14
rm -rf "${ctlB14:?}"; writeCaseBed14 "$ctlB14" 13
(cd "$ctlB14" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
    { echo "vela failed for the bed14 control"; exit 1; }
if compareB14 "$ctlB14" > "$ctlB14/compare.log" 2>&1; then
    cat "$ctlB14/compare.log"
    echo "must-fail control PASSED: the comparison cannot see OpenFOAM 14's fixed phase fluxes"; fail=1
else
    echo "PASS must-fail control (bed14 run with OpenFOAM 13 forms)"
fi

# kt.
refT=$WORK/refKT
rm -rf "${refT:?}"; mkdir -p "$refT"
for f in $STORE_KT; do gunzip -c "$REF/kt/$f.gz" > "$refT/$f"; done
cT=$WORK/caseKT
rm -rf "${cT:?}"; writeCaseKT "$cT"
(cd "$cT" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (kt)"; exit 1; }
(cd "$cT" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (kt)"; tail -20 "$cT/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cT/log.vela"; then
    echo "FAIL: kt ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cT/log.vela" | head -3; exit 1
fi
compareT() {  # dir
    python3 "$FIELDS" "$1/$END_BED" "$refT" "$TOL" $COMPARE_KT
}
if compareT "$cT"; then echo "PASS kt"; else echo "FAIL kt"; fail=1; fi
ctlT=$WORK/controlKT
rm -rf "${ctlT:?}"; cp -r "$cT" "$ctlT"; rm -rf "${ctlT:?}/$END_BED"
sed -i 's/ e 0.8;/ e 0.808;/' "$ctlT/constant/momentumTransport.particles"
grep -q "e 0.808;" "$ctlT/constant/momentumTransport.particles" || { echo "control edit failed (kt)"; exit 1; }
(cd "$ctlT" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the kt control"; exit 1; }
if compareT "$ctlT" > "$ctlT/compare.log" 2>&1; then
    cat "$ctlT/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the kinetic theory"; fail=1
else
    echo "PASS must-fail control (kt e 0.808)"
fi

# face.
refF=$WORK/refFace
rm -rf "${refF:?}"; mkdir -p "$refF"
for f in $STORE_KT; do gunzip -c "$REF/face/$f.gz" > "$refF/$f"; done
cF=$WORK/caseFace
rm -rf "${cF:?}"; writeCaseFace "$cF"
(cd "$cF" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (face)"; exit 1; }
(cd "$cF" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (face)"; tail -20 "$cF/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$cF/log.vela"; then
    echo "FAIL: face ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cF/log.vela" | head -3; exit 1
fi
compareF() {  # dir
    python3 "$FIELDS" "$1/$END_BED" "$refF" "$TOL" $COMPARE_KT
}
if compareF "$cF"; then echo "PASS face"; else echo "FAIL face"; fail=1; fi
ctlF=$WORK/controlFace
rm -rf "${ctlF:?}"; cp -r "$cF" "$ctlF"; rm -rf "${ctlF:?}/$END_BED"
sed -i 's/faceMomentum yes;/faceMomentum no;/' "$ctlF/system/fvSolution"
grep -q "faceMomentum no;" "$ctlF/system/fvSolution" || { echo "control edit failed (face)"; exit 1; }
(cd "$ctlF" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the face control"; exit 1; }
if compareF "$ctlF" > "$ctlF/compare.log" 2>&1; then
    cat "$ctlF/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the face momentum"; fail=1
else
    echo "PASS must-fail control (face: faceMomentum no)"
fi

# iate.
refI=$WORK/refIATE
rm -rf "${refI:?}"; mkdir -p "$refI"
for f in $STORE_IATE; do gunzip -c "$REF/iate/$f.gz" > "$refI/$f"; done
cI=$WORK/caseIATE
rm -rf "${cI:?}"; writeCaseIATE "$cI"
(cd "$cI" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (iate)"; exit 1; }
(cd "$cI" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (iate)"; tail -20 "$cI/log.vela"; exit 1; }
if grep -q "\\[approximated\\]" "$cI/log.vela"; then
    echo "FAIL: iate ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cI/log.vela" | head -3; exit 1
fi
compareI() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refI" "$TOL" $COMPARE_IATE
}
if compareI "$cI"; then echo "PASS iate"; else echo "FAIL iate"; fail=1; fi
ctlI=$WORK/controlIATE
rm -rf "${ctlI:?}"; cp -r "$cI" "$ctlI"; rm -rf "${ctlI:?}/$END_TIME"
sed -i 's/Cti 0.085;/Cti 0.0935;/' "$ctlI/constant/phaseProperties"
grep -q "Cti 0.0935;" "$ctlI/constant/phaseProperties" || { echo "control edit failed (iate)"; exit 1; }
(cd "$ctlI" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the iate control"; exit 1; }
if compareI "$ctlI" > "$ctlI/compare.log" 2>&1; then
    cat "$ctlI/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the IATE break-up"; fail=1
else
    echo "PASS must-fail control (iate Cti 0.0935)"
fi

# iateLU: the iate case with kappai convected by "linearUpwind limited",
# whose gradient is gradSchemes' "limited" (cellLimited), not grad(kappai).
refL=$WORK/refIATELU
rm -rf "${refL:?}"; mkdir -p "$refL"
for f in $STORE_IATE; do gunzip -c "$REF/iateLU/$f.gz" > "$refL/$f"; done
for k in case control; do
    cL=$WORK/${k}IATELU
    rm -rf "${cL:?}"
    if [ $k = case ]; then writeCaseIATELU "$cL"; else writeCaseIATELU "$cL" "grad(kappai.air)"; fi
    cp -r "$cI/constant/polyMesh" "$cL/constant/"
    (cd "$cL" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (iateLU $k)"; tail -20 "$cL/log.vela"; exit 1; }
    if python3 "$FIELDS" "$cL/$END_TIME" "$refL" "$TOL" $COMPARE_IATE > "$cL/compare.log" 2>&1; then
        if [ $k = case ]; then cat "$cL/compare.log"; echo "PASS iateLU"; else
            cat "$cL/compare.log"; echo "must-fail control PASSED: the comparison cannot see linearUpwind's named gradient"; fail=1; fi
    else
        if [ $k = case ]; then cat "$cL/compare.log"; echo "FAIL iateLU"; fail=1; else
            echo "PASS must-fail control (iateLU linearUpwind grad(kappai.air))"; fi
    fi
done

# pb: OpenFOAM 13 population balance (AdachiStuartFokkink, Kusters with
# Laakkonen daughters) on the air.
refPB=$WORK/refPB
rm -rf "${refPB:?}"; mkdir -p "$refPB"
for f in $STORE_PB; do gunzip -c "$REF/pb/$f.gz" > "$refPB/$f"; done
cPB=$WORK/casePB
rm -rf "${cPB:?}"; writeCasePB "$cPB"
(cd "$cPB" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (pb)"; exit 1; }
(cd "$cPB" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (pb)"; tail -20 "$cPB/log.vela"; exit 1; }
if grep -q "\\[approximated\\]" "$cPB/log.vela"; then
    echo "FAIL: pb ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$cPB/log.vela" | head -3; exit 1
fi
comparePB() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refPB" "$TOL" $STORE_PB
}
if comparePB "$cPB"; then echo "PASS pb"; else echo "FAIL pb"; fail=1; fi
ctlPB=$WORK/controlPB
rm -rf "${ctlPB:?}"; cp -r "$cPB" "$ctlPB"; rm -rf "${ctlPB:?}/$END_TIME"
sed -i 's/B 1e-8;/B 1.1e-8;/' "$ctlPB/constant/phaseProperties"
grep -q "B 1.1e-8;" "$ctlPB/constant/phaseProperties" || { echo "control edit failed (pb)"; exit 1; }
(cd "$ctlPB" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the pb control"; exit 1; }
if comparePB "$ctlPB" > "$ctlPB/compare.log" 2>&1; then
    cat "$ctlPB/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the breakup"; fail=1
else
    echo "PASS must-fail control (pb Kusters B +10%)"
fi

# psd: foamPostProcess -solver multiphaseEuler with OpenFOAM 13's
# populationBalanceSetSizeDistribution (multiFixedValue from a file, the
# size groups from fDefault.air), serial and on 2 ranks (processor patches,
# a patch with no faces on one side). The files are compared word for word,
# numbers within 1e-9 of the largest.
comparePSD() {  # case dir: 0 when all size-group files agree
    local r=0 f d
    for f in $PSD_FILES; do
        for d in $2; do
            python3 - "$REF/psd/$d/$f.gz" "$1/$d/0/$f" <<'PYEOF' || { echo "  $d/$f differs"; r=1; }
import gzip, re, sys
def words(text):
    text = text[text.index("FoamFile"):]
    num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
    w, n = [], []
    for k in re.findall(r"[^\s();]+|[();]", text):
        if num.fullmatch(k): n.append(float(k)); w.append("#")
        else: w.append(k)
    return w, n
wa, na = words(gzip.open(sys.argv[1], "rt").read())
try:
    wb, nb = words(open(sys.argv[2]).read())
except (OSError, ValueError):
    sys.exit(1)
if wa != wb or len(na) != len(nb): sys.exit(1)
scale = max([abs(x) for x in na] + [1e-300])
sys.exit(0 if all(abs(x - y) <= 1e-9 * scale for x, y in zip(na, nb)) else 1)
PYEOF
        done
    done
    return $r
}
cPSD=$WORK/casePSD
rm -rf "${cPSD:?}"; writeCasePSD "$cPSD"
cp -r "$cPB/constant/polyMesh" "$cPSD/constant/"
(cd "$cPSD" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    "$BUILD/vela" foamPostProcess -solver multiphaseEuler -func setSizes > log.psd 2>&1) ||
    { echo "vela failed (psd)"; tail -5 "$cPSD/log.psd"; exit 1; }
if comparePSD "$cPSD" "."; then echo "PASS psd"; else echo "FAIL psd"; fail=1; fi
MPIRUN="mpirun --oversubscribe"
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
if ! command -v mpirun > /dev/null || "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== psd decomposed: SKIPPED (mpirun or an MPI build not found)"
else
    (cd "$cPSD" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" foamPostProcess -parallel -solver multiphaseEuler \
        -func setSizes > log.psdPar 2>&1 < /dev/null) || { echo "vela failed (psd decomposed)"; tail -5 "$cPSD/log.psdPar"; exit 1; }
    if comparePSD "$cPSD" "processor0 processor1"; then echo "PASS psd decomposed"; else echo "FAIL psd decomposed"; fail=1; fi
fi
ctlPSD=$WORK/controlPSD
rm -rf "${ctlPSD:?}"; cp -r "$cPSD" "$ctlPSD"; rm -f "$ctlPSD"/0/f[0-9]*.air
sed -i 's/(1.7e-3 0.4)/(1.7e-3 0.41)/' "$ctlPSD/constant/initialDistribution.air"
grep -q "0.41" "$ctlPSD/constant/initialDistribution.air" || { echo "control edit failed (psd)"; exit 1; }
(cd "$ctlPSD" && "$BUILD/vela" foamPostProcess -solver multiphaseEuler -func setSizes > log.psd 2>&1) ||
    { echo "vela failed for the psd control"; exit 1; }
if comparePSD "$ctlPSD" "." > /dev/null 2>&1; then
    echo "must-fail control PASSED: the comparison cannot see the distribution"; fail=1
else
    echo "PASS must-fail control (psd probability 0.4 -> 0.41)"
fi

# pb14: the pb case in OpenFOAM 14's population balance layout, which Vela
# reads into OpenFOAM 13's (the numerics did not change).
refPB14=$WORK/refPB14
rm -rf "${refPB14:?}"; mkdir -p "$refPB14"
for f in $STORE_PB; do gunzip -c "$REF/pb14/$f.gz" > "$refPB14/$f"; done
cPB14=$WORK/casePB14
rm -rf "${cPB14:?}"; writeCasePB14 "$cPB14"
(cd "$cPB14" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (pb14)"; exit 1; }
(cd "$cPB14" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (pb14)"; tail -20 "$cPB14/log.vela"; exit 1; }
if grep "\\[approximated\\]" "$cPB14/log.vela" | grep -qv "OpenFOAM 14 case is run with OpenFOAM 13"; then
    echo "FAIL: pb14 ran approximated"; grep "approximated" "$cPB14/log.vela" | head -3; exit 1
fi
if python3 "$FIELDS" "$cPB14/$END_TIME" "$refPB14" "$TOL" $STORE_PB; then echo "PASS pb14"; else echo "FAIL pb14"; fail=1; fi
ctlPB14=$WORK/controlPB14
rm -rf "${ctlPB14:?}"; cp -r "$cPB14" "$ctlPB14"; rm -rf "${ctlPB14:?}/$END_TIME"
sed -i 's/max 3.5e-3;/max 3.6e-3;/' "$ctlPB14/constant/phaseProperties"
grep -q "max 3.6e-3;" "$ctlPB14/constant/phaseProperties" || { echo "control edit failed (pb14)"; exit 1; }
(cd "$ctlPB14" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the pb14 control"; exit 1; }
if python3 "$FIELDS" "$ctlPB14/$END_TIME" "$refPB14" "$TOL" $STORE_PB > "$ctlPB14/compare.log" 2>&1; then
    cat "$ctlPB14/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the size groups"; fail=1
else
    echo "PASS must-fail control (pb14 largest diameter 3.5e-3 -> 3.6e-3)"
fi

# pbLehr: LehrMilliesMewes coalescence and binary breakup.
refPBL=$WORK/refPBL
rm -rf "${refPBL:?}"; mkdir -p "$refPBL"
for f in $STORE_PB; do gunzip -c "$REF/pbLehr/$f.gz" > "$refPBL/$f"; done
cPBL=$WORK/casePBL
rm -rf "${cPBL:?}"; writeCasePBLehr "$cPBL"
(cd "$cPBL" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (pbLehr)"; exit 1; }
(cd "$cPBL" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (pbLehr)"; tail -20 "$cPBL/log.vela"; exit 1; }
comparePBL() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refPBL" "$TOL" $STORE_PB
}
if comparePBL "$cPBL"; then echo "PASS pbLehr"; else echo "FAIL pbLehr"; fail=1; fi
ctlPBL=$WORK/controlPBL
rm -rf "${ctlPBL:?}"; cp -r "$cPBL" "$ctlPBL"; rm -rf "${ctlPBL:?}/$END_TIME"
sed -i 's/alphaMax 0.6;/alphaMax 0.66;/' "$ctlPBL/constant/phaseProperties"
grep -q "alphaMax 0.66;" "$ctlPBL/constant/phaseProperties" || { echo "control edit failed (pbLehr)"; exit 1; }
(cd "$ctlPBL" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the pbLehr control"; exit 1; }
if comparePBL "$ctlPBL" > "$ctlPBL/compare.log" 2>&1; then
    cat "$ctlPBL/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the coalescence"; fail=1
else
    echo "PASS must-fail control (pbLehr alphaMax 0.66)"
fi

# pbPrince: PrinceBlanch coalescence (turbulence, buoyancy, laminar shear).
refPBP=$WORK/refPBP
rm -rf "${refPBP:?}"; mkdir -p "$refPBP"
for f in $STORE_PB; do gunzip -c "$REF/pbPrince/$f.gz" > "$refPBP/$f"; done
cPBP=$WORK/casePBP
rm -rf "${cPBP:?}"; writeCasePBPrince "$cPBP"
(cd "$cPBP" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (pbPrince)"; exit 1; }
(cd "$cPBP" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (pbPrince)"; tail -20 "$cPBP/log.vela"; exit 1; }
comparePBP() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refPBP" "$TOL" $STORE_PB
}
if comparePBP "$cPBP"; then echo "PASS pbPrince"; else echo "FAIL pbPrince"; fail=1; fi
ctlPBP=$WORK/controlPBP
rm -rf "${ctlPBP:?}"; cp -r "$cPBP" "$ctlPBP"; rm -rf "${ctlPBP:?}/$END_TIME"
sed -i 's/C1 0.05;/C1 0.055;/' "$ctlPBP/constant/phaseProperties"
grep -q "C1 0.055;" "$ctlPBP/constant/phaseProperties" || { echo "control edit failed (pbPrince)"; exit 1; }
(cd "$ctlPBP" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the pbPrince control"; exit 1; }
if comparePBP "$ctlPBP" > "$ctlPBP/compare.log" 2>&1; then
    cat "$ctlPBP/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the PrinceBlanch coalescence"; fail=1
else
    echo "PASS must-fail control (pbPrince C1 0.055)"
fi

# pbMass: a massSource of the velocity-group phase.
refPBM=$WORK/refPBM
rm -rf "${refPBM:?}"; mkdir -p "$refPBM"
for f in $STORE_PB; do gunzip -c "$REF/pbMass/$f.gz" > "$refPBM/$f"; done
cPBM=$WORK/casePBM
rm -rf "${cPBM:?}"; writeCasePBMass "$cPBM"
(cd "$cPBM" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (pbMass)"; exit 1; }
(cd "$cPBM" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (pbMass)"; tail -20 "$cPBM/log.vela"; exit 1; }
comparePBM() {  # dir
    python3 "$FIELDS" "$1/$END_TIME" "$refPBM" "$TOL" $STORE_PB
}
if comparePBM "$cPBM"; then echo "PASS pbMass"; else echo "FAIL pbMass"; fail=1; fi
ctlPBM=$WORK/controlPBM
rm -rf "${ctlPBM:?}"; cp -r "$cPBM" "$ctlPBM"; rm -rf "${ctlPBM:?}/$END_TIME"
sed -i 's/uniformValue 1; } }/uniformValue 0.9; } }/' "$ctlPBM/0/f2.air"
grep -q "uniformValue 0.9;" "$ctlPBM/0/f2.air" || { echo "control edit failed (pbMass)"; exit 1; }
(cd "$ctlPBM" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the pbMass control"; exit 1; }
if comparePBM "$ctlPBM" > "$ctlPBM/compare.log" 2>&1; then
    cat "$ctlPBM/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the size groups' source values"; fail=1
else
    echo "PASS must-fail control (pbMass f2 source value 0.9)"
fi

# pbTwo: two velocity groups (mass, momentum and expansion moved between
# them by the population balance's interface tables).
refPB2=$WORK/refPB2
rm -rf "${refPB2:?}"; mkdir -p "$refPB2"
for f in $STORE_PB2; do gunzip -c "$REF/pbTwo/$f.gz" > "$refPB2/$f"; done
cPB2=$WORK/casePB2
rm -rf "${cPB2:?}"; writeCasePBTwo "$cPB2"
(cd "$cPB2" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (pbTwo)"; exit 1; }
(cd "$cPB2" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (pbTwo)"; tail -20 "$cPB2/log.vela"; exit 1; }
comparePB2() {  # dir
    python3 "$FIELDS" "$1/$END_PB2" "$refPB2" "$TOL" $STORE_PB2
}
if comparePB2 "$cPB2"; then echo "PASS pbTwo"; else echo "FAIL pbTwo"; fail=1; fi
ctlPB2=$WORK/controlPB2
rm -rf "${ctlPB2:?}"; cp -r "$cPB2" "$ctlPB2"; rm -rf "${ctlPB2:?}/$END_PB2"
sed -i 's/{ dSph 2.5e-3; }/{ dSph 2.6e-3; }/' "$ctlPB2/constant/phaseProperties"
grep -q "dSph 2.6e-3;" "$ctlPB2/constant/phaseProperties" || { echo "control edit failed (pbTwo)"; exit 1; }
(cd "$ctlPB2" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the pbTwo control"; exit 1; }
if comparePB2 "$ctlPB2" > "$ctlPB2/compare.log" 2>&1; then
    cat "$ctlPB2/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the second velocity group's sizes"; fail=1
else
    echo "PASS must-fail control (pbTwo first air2 group 2.6 mm)"
fi

[ $fail = 0 ] && echo "foundationMultiphaseEuler: all cases passed" || { echo "foundationMultiphaseEuler: FAILED"; exit 1; }

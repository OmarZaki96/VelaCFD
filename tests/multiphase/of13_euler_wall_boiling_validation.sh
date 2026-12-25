#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's wallBoiling fvModel in the
# multiphaseEuler module (OpenFOAM 13's own algorithm):
#   - the wall boiling model on a heated wall (Lavieville partitioning,
#     LemmertChawla nucleation sites, TolubinskiKostanchuk departure
#     diameter, KocamustafaogullariIshii departure frequency), the
#     alphatBoilingWallFunction of both phases (Jayatilleke convection,
#     quenching and evaporation fluxes, the wall temperature found by
#     bisection), the lagged wall properties;
#   - multiphaseExternalTemperature walls (heat flux q, relaxation);
#   - heatTransferLimitedPhaseChange with pressureImplicit (the rate's
#     pressure derivative in the p_rgh equation) next to the wall model;
#   - the phases' thermophysicalTransport files (eddyDiffusivity: the
#     temperature-gradient heat flux with an implicit correction; Prt);
#   - linearUpwind with a named limited gradient for U, h and K;
#   - the phase change into the phases' k and omega (the other phase's
#     value), alphat updated before the energy equations only;
#   - a mappedInternal inlet sampling exactly on cell faces;
#   - LopezDeBertodano turbulent dispersion;
#   - case tabulated: tabulated thermophysical properties (rhoTabulated,
#     hTabulated, tabulated transport) and a tabulated saturation curve.
# OpenFOAM v1912, which CI installs, has no such module, so the cases are
# compared with results OpenFOAM 13's foamRun computed for them, stored
# gzipped in tests/multiphase/data/of13EulerWallBoiling.
#
# Case: a 2-D channel 20 mm x 200 mm of 8 x 40 cells, sub-cooled water
# entering through the floor at 0.3 m/s, the right wall heated (q 3e5
# W/m^2, starting 6 K above saturation), the left side a symmetry plane;
# kOmegaSST in both phases with phaseTurbulenceStabilisation; 10 steps of
# 0.5 ms. Case const: constant properties, a constant saturation
# temperature. Case tabulated: the property tables and saturation curve
# below (illustrative values of this gate, not a real fluid's).
# Case poly: case const with the gas as a population balance (one velocity
# group of 8 size groups, PrinceBlanch coalescence, LehrMilliesMewes
# breakup), the wall boiling nucleating into the groups (nucleationSizeGroup:
# OpenFOAM's etaV of each cell's departure volume), the bulk phase change
# growing them (interfacialGrowthSizeGroup), the groups convected with
# linearUpwind's named limited gradient, and the liquid starting 0.5 K above
# saturation so that gas appears in cells that had none.
# Must-fail controls: nucleation site density Cn 1.1 for 1 (const, poly),
# departure diameter dRef 2.6e-4 for 2.4e-4 (tabulated).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/multiphase/of13_euler_wall_boiling_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_wall_boiling_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_wall_boiling_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerWallBoiling"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_WALL_BOILING_TOL:-1e-8}
# Case tabulated: with a pressure-dependent saturation curve the rate's
# pressure derivative is OpenFOAM's finite difference of Tsat over
# dp = sqrt(eps) mean(p), which carries a relative round-off of ~1e-7, so
# identical inputs agree only to about 1e-6 after 10 steps (seen: 4e-7).
TOL_TABULATED=${VELA_OF13_WALL_BOILING_TABULATED_TOL:-1e-5}
END_TIME=0.005
NGROUPS=8
FGROUPS=$(for i in $(seq 0 $((NGROUPS - 1))); do printf 'f%d.gas ' "$i"; done)
STORE="alpha.gas U.gas U.liquid p_rgh T.gas T.liquid k.liquid k.gas omega.liquid alphat.liquid alphat.gas wallBoiling:mDot heatTransferLimitedPhaseChange:mDot"
COMPARE="alpha.gas U.gas U.liquid p_rgh T.gas@370 T.liquid@370 k.liquid k.gas omega.liquid alphat.liquid alphat.gas wallBoiling:mDot heatTransferLimitedPhaseChange:mDot"

storeOf() {  # kind
    echo "$STORE"
    [ "$1" = poly ] && echo "$FGROUPS d.gas"
    true
}
compareOf() {  # kind
    echo "$COMPARE"
    [ "$1" = poly ] && echo "$FGROUPS d.gas"
    true
}

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

writeCase() {  # dir kind Cn dRef
    local c=$1 kind=$2 cn=$3 dref=$4
    mkdir -p "$c/constant" "$c/system" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.02 0 0) (0.02 0.2 0) (0 0.2 0)
    (0 0 0.005) (0.02 0 0.005) (0.02 0.2 0.005) (0 0.2 0.005)
);
blocks ( hex (0 1 2 3 4 5 6 7) (8 40 1) simpleGrading (1 1 1) );
boundary
(
    inlet
    {
        type mappedInternal;
        offsetMode direction;
        offset (0 0.025 0);
        faces ((1 5 4 0));
    }
    outlet { type patch; faces ((3 7 6 2)); }
    wall { type wall; faces ((2 6 5 1)); }
    axis { type symmetryPlane; faces ((0 4 7 3)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver multiphaseEuler;
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 0.0005;
writeControl timeStep; writeInterval 10;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable no; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,alpha) Gauss vanLeer;
    div(phir,alpha) Gauss vanLeer;
    div(alphaRhoPhi,U) Gauss linearUpwind limited;
    div(phi,U) Gauss linearUpwind limited;
    "div\(alphaRhoPhi,(h|e)\)" Gauss linearUpwind limited;
    div(alphaRhoPhi,K) Gauss linearUpwind limited;
    div(alphaRhoPhi,(p|rho)) Gauss linearUpwind limited;
    "div\(alphaRhoPhi,(k|epsilon|omega)\)" Gauss upwind;
    div((((alpha*rho)*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; nRequired yes; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.*" { nCorrectors 1; nSubCycles 1; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    p_rghFinal { $p_rgh; }
    "(e|h).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; minIter 1; maxIter 200; }
    "(k|epsilon|omega).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; minIter 1; maxIter 200; }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 1; nCorrectors 1; nNonOrthogonalCorrectors 0;
    nEnergyCorrectors 1; faceMomentum no; VmDdtCorrection yes; dragCorrection yes;
}
relaxationFactors
{
    fields { heatTransferLimitedPhaseChange:mDot 1; }
    equations { ".*" 1; }
}
EOF
    } > "$c/system/fvSolution"
    if [ "$kind" = poly ]; then
        sed -i '/^    div(phi,U) /a\    "div\\(alphaPhi,f.*\\)" Gauss linearUpwind limited;' "$c/system/fvSchemes"
        sed -i '/^    p_rghFinal /a\    bubbles { nCorrectors 1; tolerance 1e-14; scale true; solveOnFinalIterOnly true; }\n    "f.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; minIter 1; maxIter 200; }' "$c/system/fvSolution"
        grep -q 'alphaPhi,f' "$c/system/fvSchemes" && grep -q '"f.\*"' "$c/system/fvSolution" || { echo "poly scheme edit failed"; exit 1; }
    fi
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary phaseProperties
      if [ "$kind" = poly ]; then
          echo "phases (gas liquid);"
          echo "populationBalances (bubbles);"
          echo "gas { type purePhaseModel; diameterModel velocityGroup; residualAlpha 1e-6;"
          echo "      velocityGroupCoeffs { populationBalance bubbles; shapeModel spherical; sizeGroups ("
          local i
          for i in $(seq 0 $((NGROUPS - 1))); do
              echo "          { dSph $(python3 -c "print(repr(1e-4 * 1.35 ** $i))"); }"
          done
          echo "      ); } }"
          cat <<'EOF'
populationBalanceCoeffs
{
    bubbles
    {
        continuousPhase liquid;
        coalescenceModels ( PrinceBlanch { turbulence on; buoyancy on; laminarShear off; C1 0.05; } );
        binaryBreakupModels ( LehrMilliesMewes {} );
        breakupModels ();
    }
}
EOF
      else
          cat <<'EOF'
phases (gas liquid);
gas
{
    type purePhaseModel;
    diameterModel constant;
    constantCoeffs { d 5e-4; }
    residualAlpha 1e-6;
}
EOF
      fi
      cat <<'EOF'
liquid
{
    type purePhaseModel;
    diameterModel none;
    residualAlpha 1e-6;
}
blending { default { type continuous; phase liquid; } }
surfaceTension { gas_liquid { type constant; sigma 0.059; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<'EOF'
drag { gas_dispersedIn_liquid { type SchillerNaumann; } }
virtualMass { gas_dispersedIn_liquid { type constantCoefficient; Cvm 0.5; } }
lift {}
wallLubrication {}
turbulentDispersion { gas_dispersedIn_liquid { type LopezDeBertodano; Ctd 1; residualAlpha 1e-3; } }
EOF
    } > "$c/constant/momentumTransfer"
    { header dictionary heatTransfer
      echo "blending default;"
      echo "gas_dispersedIn_liquid_inThe_gas { type spherical; }"
      echo "gas_dispersedIn_liquid_inThe_liquid { type RanzMarshall; }"
    } > "$c/constant/heatTransfer"
    for ph in gas liquid; do
        { header dictionary "momentumTransport.$ph"
          echo "simulationType RAS; RAS { model kOmegaSST; turbulence on; }"
        } > "$c/constant/momentumTransport.$ph"
        { header dictionary "thermophysicalTransport.$ph"
          echo "RAS { model eddyDiffusivity; Prt 0.9; }"
        } > "$c/constant/thermophysicalTransport.$ph"
    done
    local tsat
    if [ "$kind" != tabulated ]; then
        { header dictionary physicalProperties.gas
          cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 18.0153; }
    thermodynamics { Cp 2080; Hf 2.257e6; }
    transport { mu 1.2e-5; Pr 1.0; }
}
EOF
        } > "$c/constant/physicalProperties.gas"
        { header dictionary physicalProperties.liquid
          cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState rhoConst; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 18.0153; }
    equationOfState { rho 958; }
    thermodynamics { Cp 4216; Hf 0; }
    transport { mu 2.8e-4; Pr 1.75; }
}
EOF
        } > "$c/constant/physicalProperties.liquid"
        tsat="saturationTemperature { type constant; value 373.15; }"
    else
        # Tabulated properties on (p, T) = (0.5e5, 3e5) Pa x (300, 350, 400,
        # 450, 500) K (rows p, columns T).
        { header dictionary physicalProperties.gas
          cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport tabulated; thermo hTabulated;
    equationOfState rhoTabulated; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 18.0153; }
    equationOfState
    {
        rho { low (0.5e5 300); high (3e5 500); values 2 5 ( (0.361 0.309 0.271 0.241 0.217) (2.167 1.857 1.625 1.444 1.300) ); }
    }
    thermodynamics
    {
        hf 2.257e6;
        sf 0;
        hs { low (0.5e5 300); high (3e5 500); values 2 5 ( (3700 103700 203700 303700 403700) (2700 102700 202700 302700 402700) ); }
        Cp { low (0.5e5 300); high (3e5 500); values 2 5 ( (2000 2010 2020 2030 2040) (2050 2060 2070 2080 2090) ); }
        Cv { low (0.5e5 300); high (3e5 500); values 2 5 ( (1538.5 1548.5 1558.5 1568.5 1578.5) (1588.5 1598.5 1608.5 1618.5 1628.5) ); }
    }
    transport
    {
        mu { low (0.5e5 300); high (3e5 500); values 2 5 ( (1.00e-5 1.15e-5 1.30e-5 1.45e-5 1.60e-5) (1.00e-5 1.15e-5 1.30e-5 1.45e-5 1.60e-5) ); }
        kappa { low (0.5e5 300); high (3e5 500); values 2 5 ( (0.018 0.022 0.026 0.030 0.034) (0.018 0.022 0.026 0.030 0.034) ); }
    }
}
EOF
        } > "$c/constant/physicalProperties.gas"
        { header dictionary physicalProperties.liquid
          cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport tabulated; thermo hTabulated;
    equationOfState rhoTabulated; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 18.0153; }
    equationOfState
    {
        rho { low (0.5e5 300); high (3e5 500); values 2 5 ( (996.5 973.7 937.5 890.3 831.3) (996.6 973.8 937.6 890.4 831.4) ); }
    }
    thermodynamics
    {
        hf 0;
        sf 0;
        hs { low (0.5e5 300); high (3e5 500); values 2 5 ( (7733 216733 427733 643733 866733) (7833 216833 427833 643833 866833) ); }
        Cp { low (0.5e5 300); high (3e5 500); values 2 5 ( (4180 4195 4256 4400 4660) (4180 4195 4256 4400 4660) ); }
        Cv { low (0.5e5 300); high (3e5 500); values 2 5 ( (4130 4020 3900 3760 3600) (4130 4020 3900 3760 3600) ); }
    }
    transport
    {
        mu { low (0.5e5 300); high (3e5 500); values 2 5 ( (8.5e-4 3.7e-4 2.2e-4 1.5e-4 1.2e-4) (8.5e-4 3.7e-4 2.2e-4 1.5e-4 1.2e-4) ); }
        kappa { low (0.5e5 300); high (3e5 500); values 2 5 ( (0.61 0.66 0.68 0.68 0.66) (0.61 0.66 0.68 0.68 0.66) ); }
    }
}
EOF
        } > "$c/constant/physicalProperties.liquid"
        tsat="saturationTemperature { type function1; function { type table; values ((0.5e5 354.5) (1e5 372.8) (2e5 393.4) (3e5 406.7)); outOfBounds clamp; interpolationScheme linear; } }"
    fi
    cat > "$c/constant/fvModels" <<EOF
FoamFile { format ascii; class dictionary; object fvModels; }
phaseTurbulenceStabilisationGas
{
    type phaseTurbulenceStabilisation; libs ("libmultiphaseEulerFvModels.so");
    phase gas; alphaInversion 0.1;
}
phaseTurbulenceStabilisationLiquid
{
    type phaseTurbulenceStabilisation; libs ("libmultiphaseEulerFvModels.so");
    phase liquid; alphaInversion 0.1;
}
heatTransferLimitedPhaseChange
{
    type heatTransferLimitedPhaseChange; libs ("libmultiphaseEulerFvModels.so");
    phases (liquid gas);
    energySemiImplicit yes;
    pressureImplicit yes;
    $tsat
}
wallBoiling
{
    type wallBoiling; libs ("libmultiphaseEulerFvModels.so");
    phases (liquid gas);
    energySemiImplicit no;
    $tsat
    partitioningModel { type Lavieville; alphaCrit 0.2; }
    nucleationSiteModel { type LemmertChawla; Cn $cn; NRef 30000000; deltaTRef 10; }
    departureDiameterModel { type TolubinskiKostanchuk; dRef $dref; dMax 0.0014; dMin 1e-06; }
    departureFrequencyModel { type KocamustafaogullariIshii; Cf 1.18; }
}
EOF

    # Fields.
    local fb="frontAndBack { type empty; }" ax="axis { type symmetryPlane; }"
    local wallT="type multiphaseExternalTemperature; q uniform 3e5; relaxation 0.5; value uniform 379.15;"
    { header volScalarField alpha.gas
      echo "dimensions []; internalField uniform 0; boundaryField {"
      echo "inlet { type fixedValue; value uniform 0; }"
      echo "outlet { type inletOutlet; phi phi.gas; inletValue uniform 0; value uniform 0; }"
      echo "wall { type zeroGradient; } $ax $fb }"
    } > "$c/0/alpha.gas"
    { header volScalarField alpha.liquid
      echo "dimensions []; internalField uniform 1; boundaryField {"
      echo "inlet { type fixedValue; value uniform 1; }"
      echo "outlet { type inletOutlet; phi phi.liquid; inletValue uniform 1; value uniform 1; }"
      echo "wall { type zeroGradient; } $ax $fb }"
    } > "$c/0/alpha.liquid"
    for ph in gas liquid; do
        { header volVectorField "U.$ph"
          echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0.3 0); boundaryField {"
          if [ $ph = liquid ]; then
              echo "inlet { type mappedInternalValue; average (0 0.3 0); interpolationScheme cell; value uniform (0 0.3 0); }"
          else
              echo "inlet { type mappedInternalValue; interpolationScheme cell; value uniform (0 0.3 0); }"
          fi
          echo "outlet { type pressureInletOutletVelocity; phi phi.$ph; value uniform (0 0.3 0); }"
          echo "wall { type noSlip; } $ax $fb }"
        } > "$c/0/U.$ph"
        local t0=370.15
        [ "$kind" = poly ] && t0=373.65
        { header volScalarField "T.$ph"
          echo "dimensions [0 0 0 1 0 0 0]; internalField uniform $t0; boundaryField {"
          echo "inlet { type fixedValue; value uniform 370.15; }"
          echo "outlet { type inletOutlet; phi phi.$ph; inletValue uniform 370.15; value uniform 370.15; }"
          echo "wall { $wallT } $ax $fb }"
        } > "$c/0/T.$ph"
        { header volScalarField "k.$ph"
          echo "dimensions [0 2 -2 0 0 0 0]; internalField uniform 4e-4; boundaryField {"
          echo "inlet { type mappedInternalValue; interpolationScheme cell; value uniform 4e-4; }"
          echo "outlet { type inletOutlet; phi phi.$ph; inletValue uniform 4e-4; value uniform 4e-4; }"
          echo "wall { type kqRWallFunction; value uniform 4e-4; } $ax $fb }"
        } > "$c/0/k.$ph"
        { header volScalarField "omega.$ph"
          echo "dimensions [0 0 -1 0 0 0 0]; internalField uniform 20; boundaryField {"
          echo "inlet { type mappedInternalValue; interpolationScheme cell; value uniform 20; }"
          echo "outlet { type inletOutlet; phi phi.$ph; inletValue uniform 20; value uniform 20; }"
          echo "wall { type omegaWallFunction; value uniform 20; } $ax $fb }"
        } > "$c/0/omega.$ph"
        { header volScalarField "nut.$ph"
          echo "dimensions [0 2 -1 0 0 0 0]; internalField uniform 2e-5; boundaryField {"
          echo "inlet { type calculated; value uniform 2e-5; }"
          echo "outlet { type calculated; value uniform 2e-5; }"
          echo "wall { type nutkWallFunction; Cmu 0.09; kappa 0.41; E 9.8; value uniform 0; } $ax $fb }"
        } > "$c/0/nut.$ph"
        local atw=0.01
        [ $ph = gas ] && atw=0
        { header volScalarField "alphat.$ph"
          echo "dimensions [1 -1 -1 0 0 0 0]; internalField uniform 1e-8; boundaryField {"
          echo "inlet { type calculated; value uniform 1e-8; }"
          echo "outlet { type calculated; value uniform 1e-8; }"
          echo "wall { type alphatBoilingWallFunction; libs (\"libmultiphaseEulerFvModels.so\"); value uniform $atw; } $ax $fb }"
        } > "$c/0/alphat.$ph"
    done
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1.02e5; boundaryField {"
      echo "inlet { type calculated; value uniform 1.02e5; } outlet { type calculated; value uniform 1.02e5; }"
      echo "wall { type calculated; value uniform 1.02e5; } $ax $fb }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1.02e5; boundaryField {"
      echo "inlet { type fixedFluxPressure; value uniform 1.02e5; }"
      echo "outlet { type prghPressure; p uniform 1e5; value uniform 1.02e5; }"
      echo "wall { type fixedFluxPressure; value uniform 1.02e5; } $ax $fb }"
    } > "$c/0/p_rgh"
    if [ "$kind" = poly ]; then
        # The bubbles start in group 3 (fDefault 0), sources in fDefault.
        local i v
        for i in default $(seq 0 $((NGROUPS - 1))); do
            [ $i = default ] && name=fDefault.gas || name=f$i.gas
            v=0
            [ "$i" = 3 ] && v=1
            [ $i = default ] || [ $i = 3 ] || continue
            { header volScalarField "$name"
              echo "dimensions []; internalField uniform $v; boundaryField {"
              echo "inlet { type fixedValue; value uniform $v; }"
              echo "outlet { type zeroGradient; } wall { type zeroGradient; } $ax $fb }"
              echo "sources { heatTransferLimitedPhaseChange { type interfacialGrowthSizeGroup; }"
              echo "          wallBoiling { type nucleationSizeGroup; libs (\"libmultiphaseEulerFvModels.so\"); } }"
            } > "$c/0/$name"
        done
    fi
}

writeKind() {  # kind dir [Cn] [dRef]
    writeCase "$2" "$1" "${3:-1}" "${4:-0.00024}"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in const tabulated poly; do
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
for k in const tabulated poly; do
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
    tol=$TOL
    [ $k = tabulated ] && tol=$TOL_TABULATED
    if python3 "$FIELDS" "$c/$END_TIME" "$ref" "$tol" $(compareOf $k); then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
    # Must-fail controls.
    ctl=$WORK/control-$k
    rm -rf "${ctl:?}"
    if [ $k != tabulated ]; then
        writeKind $k "$ctl" 1.1; what="nucleation site Cn 1.1"
        grep -q "Cn 1.1;" "$ctl/constant/fvModels" || { echo "control edit failed ($k)"; exit 1; }
    else
        writeKind $k "$ctl" 1 0.00026; what="departure diameter dRef 2.6e-4"
        grep -q "dRef 0.00026;" "$ctl/constant/fvModels" || { echo "control edit failed ($k)"; exit 1; }
    fi
    cp -r "$c/constant/polyMesh" "$ctl/constant/"
    (cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the $k control"; exit 1; }
    if python3 "$FIELDS" "$ctl/$END_TIME" "$ref" "$tol" $(compareOf $k) > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the wall boiling ($what)"; fail=1
    else
        echo "PASS must-fail control ($what)"
    fi
done

[ $fail = 0 ] && echo "of13EulerWallBoiling: all cases passed" || { echo "of13EulerWallBoiling: FAILED"; exit 1; }

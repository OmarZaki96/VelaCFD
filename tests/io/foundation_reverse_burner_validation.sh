#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 13 foamMultiRun burner (regionSolvers
# { gas multicomponentFluid; solid solid; }, a coarse version of the
# multiRegion/CHT/reverseBurner wedge) against stored OpenFOAM 13 results.
# The gas is methane and air (janaf, sutherland, perfect gas) with kEpsilon,
# nonUnityLewisEddyDiffusivity (Prt 0.85, Sct 0.7), the P1 radiation
# fvModel (G solved inside the energy equation's sources), a single-step
# Arrhenius reaction given with Ea in kcal/mol and A in (mol/cm^3)^-0.5/s
# under PaSR, and the ignition zone's fixedTemperature constraint with a
# `fraction` table (the zone reaches 2000 K after 10 steps and the gas
# around it burns: OpenFOAM 13's mass-fraction EulerImplicit chemistry,
# its PaSR time scale and the products are compared). The steel
# walls take heat from the surroundings through externalTemperature
# (h 1000, Ta 350) and pass it to the gas through coupledTemperature
# (qrNbr qr) on both sides.
# Checked: OpenFOAM 13's foamMultiRun step order (every region's
# predictors, then the pressure correctors), the stored thermo Cp and
# kappa of the coupled walls' kappaEff, the wall temperatures that the
# radiation solve sees and the units.
# 20 fixed steps of 1e-5 s; tolerance 1e-8 (the temperatures relative to
# their change from 300 K). Round-off traps avoided as in the other
# OpenFOAM 13 gates: div(phi,Yi_h) upwind, zeroGradient outlets (the
# tutorial's inletOutlet sees phi of order 1e-112 there) and k and epsilon
# upwind (the tutorial's cellLimited gradient flips on round-off here
# after 9 steps).
# Must-fail controls: Sct 0.7 -> 0.77, Ea 48.4 -> 48.5 kcal/mol.
#
# The meshes (blockMesh, splitMeshRegions -cellZonesOnly) and the setFields
# mass fractions are stored with the reference.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_reverse_burner_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_reverse_burner_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_reverse_burner_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationReverseBurner"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_REVERSE_BURNER_TOL:-1e-8}
END=0.0002
GAS_NAMES="U p_rgh T@300 O2 CH4 N2 CO2 H2O k epsilon G PaSR:kappa"
SOLID_NAMES="T@300"
MESH="points faces owner neighbour boundary"
YS="CH4 O2 N2"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      printf '    wedgeNeg { type wedge; }\n    wedgePos { type wedge; }\n'
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '}\n'
    } > "$f"
}

species() {  # name W Tlow Thigh high low As Ts
    cat <<EOF2
$1
{
    specie { molWeight $2; }
    thermodynamics { Tlow $3; Thigh $4; Tcommon 1000; highCpCoeffs ($5); lowCpCoeffs ($6); }
    transport { As $7; Ts $8; }
}
EOF2
}

setUp() {  # dir [Sct]
    local c=$1 sct=${2:-0.7}
    rm -rf "$c"
    for d in 0/gas 0/solid constant/gas constant/solid system/gas system/solid; do mkdir -p "$c/$d"; done
    # The tutorial's 5 degree wedge (cm), cells quartered: an inner fuel
    # pipe, the steel pipe walls, the air annulus, the burner shell and lid.
    { header dictionary blockMeshDict
      cat <<'EOF2'
convertToMeters 0.01;
vertices
(
    (0  0 0) (1  0 -0.1) (2  0 -0.2) (10  0 -1.0) (11  0 -1.1) (21  0 -2.1) (22  0 -2.2)
    (0 10 0) (1 10 -0.1) (2 10 -0.2) (10 10 -1.0) (11 10 -1.1) (21 10 -2.1) (22 10 -2.2)
    (0 40 0) (1 40 -0.1) (2 40 -0.2) (10 40 -1.0) (11 40 -1.1) (21 40 -2.1) (22 40 -2.2)
    (0 50 0) (1 50 -0.1) (2 50 -0.2) (10 50 -1.0) (11 50 -1.1) (21 50 -2.1) (22 50 -2.2)
    (0 51 0) (1 51 -0.1) (2 51 -0.2) (10 51 -1.0) (11 51 -1.1) (21 51 -2.1) (22 51 -2.2)
    (0  0 0) (1  0  0.1) (2  0  0.2) (10  0  1.0) (11  0  1.1) (21  0  2.1) (22  0  2.2)
    (0 10 0) (1 10  0.1) (2 10  0.2) (10 10  1.0) (11 10  1.1) (21 10  2.1) (22 10  2.2)
    (0 40 0) (1 40  0.1) (2 40  0.2) (10 40  1.0) (11 40  1.1) (21 40  2.1) (22 40  2.2)
    (0 50 0) (1 50  0.1) (2 50  0.2) (10 50  1.0) (11 50  1.1) (21 50  2.1) (22 50  2.2)
    (0 51 0) (1 51  0.1) (2 51  0.2) (10 51  1.0) (11 51  1.1) (21 51  2.1) (22 51  2.2)
);
blocks
(
    hex ( 0  1  8  7  0 36 43  7) gas   ( 2 10 1) simpleGrading (1 1 1)
    hex ( 1  2  9  8 36 37 44 43) solid ( 2 10 1) simpleGrading (1 1 1)
    hex ( 2  3 10  9 37 38 45 44) gas   ( 8 10 1) simpleGrading (1 1 1)
    hex ( 3  4 11 10 38 39 46 45) solid ( 2 10 1) simpleGrading (1 1 1)
    hex ( 4  5 12 11 39 40 47 46) gas   (10 10 1) simpleGrading (1 1 1)
    hex ( 5  6 13 12 40 41 48 47) solid ( 2 10 1) simpleGrading (1 1 1)
    hex ( 7  8 15 14  7 43 50 14) gas   ( 2 30 1) simpleGrading (1 1 1)
    hex ( 8  9 16 15 43 44 51 50) gas   ( 2 30 1) simpleGrading (1 1 1)
    hex ( 9 10 17 16 44 45 52 51) gas   ( 8 30 1) simpleGrading (1 1 1)
    hex (10 11 18 17 45 46 53 52) solid ( 2 30 1) simpleGrading (1 1 1)
    hex (11 12 19 18 46 47 54 53) gas   (10 30 1) simpleGrading (1 1 1)
    hex (12 13 20 19 47 48 55 54) solid ( 2 30 1) simpleGrading (1 1 1)
    hex (14 15 22 21 14 50 57 21) gas   ( 2 10 1) simpleGrading (1 1 1)
    hex (15 16 23 22 50 51 58 57) gas   ( 2 10 1) simpleGrading (1 1 1)
    hex (16 17 24 23 51 52 59 58) gas   ( 8 10 1) simpleGrading (1 1 1)
    hex (17 18 25 24 52 53 60 59) gas   ( 2 10 1) simpleGrading (1 1 1)
    hex (18 19 26 25 53 54 61 60) gas   (10 10 1) simpleGrading (1 1 1)
    hex (19 20 27 26 54 55 62 61) solid ( 2 10 1) simpleGrading (1 1 1)
    hex (21 22 29 28 21 57 64 28) solid ( 2  2 1) simpleGrading (1 1 1)
    hex (22 23 30 29 57 58 65 64) solid ( 2  2 1) simpleGrading (1 1 1)
    hex (23 24 31 30 58 59 66 65) solid ( 8  2 1) simpleGrading (1 1 1)
    hex (24 25 32 31 59 60 67 66) solid ( 2  2 1) simpleGrading (1 1 1)
    hex (25 26 33 32 60 61 68 67) solid (10  2 1) simpleGrading (1 1 1)
    hex (26 27 34 33 61 62 69 68) solid ( 2  2 1) simpleGrading (1 1 1)
);
defaultPatch { name default; type patch; }
boundary
(
    inletFuel { type patch; faces ((0 1 36 0)); }
    inletAir { type patch; faces ((2 3 38 37)); }
    outlet { type patch; faces ((4 5 40 39)); }
    external
    {
        type patch;
        faces
        (
            (1 2 37 36) (3 4 39 38) (5 6 41 40) (6 13 48 41) (13 20 55 48) (20 27 62 55) (27 34 69 62)
            (28 29 64 28) (29 30 65 64) (30 31 66 65) (31 32 67 66) (32 33 68 67) (33 34 69 68)
        );
    }
    wedgeNeg
    {
        type wedge;
        faces
        (
            (0 1 8 7) (1 2 9 8) (2 3 10 9) (3 4 11 10) (4 5 12 11) (5 6 13 12)
            (7 8 15 14) (8 9 16 15) (9 10 17 16) (10 11 18 17) (11 12 19 18) (12 13 20 19)
            (14 15 22 21) (15 16 23 22) (16 17 24 23) (17 18 25 24) (18 19 26 25) (19 20 27 26)
            (21 22 29 28) (22 23 30 29) (23 24 31 30) (24 25 32 31) (25 26 33 32) (26 27 34 33)
        );
    }
    wedgePos
    {
        type wedge;
        faces
        (
            (0 36 43 7) (36 37 44 43) (37 38 45 44) (38 39 46 45) (39 40 47 46) (40 41 48 47)
            (7 43 50 14) (43 44 51 50) (44 45 52 51) (45 46 53 52) (46 47 54 53) (47 48 55 54)
            (14 50 57 21) (50 51 58 57) (51 52 59 58) (52 53 60 59) (53 54 61 60) (54 55 62 61)
            (21 57 64 28) (57 58 65 64) (58 59 66 65) (59 60 67 66) (60 61 68 67) (61 62 69 68)
        );
    }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF2'
defaultValues { N2 0.79; O2 0.21; CH4 0; }
zones { fuel { type box; box (0 0 -0.01) (0.01 0.1 0.01); values { N2 0; O2 0; CH4 1; } } }
EOF2
    } > "$c/system/gas/setFieldsDict"

    # gas fields
    local g=$c/0/gas Y
    for Y in CH4 O2 N2 Ydefault; do
        local fuel=0 int=0
        case $Y in CH4) fuel=1 ;; O2) int=0.23 ;; N2) int=0.77 ;; esac
        field "$g/$Y" volScalarField "[]" "uniform $int" \
            "inletFuel { type fixedValue; value uniform $fuel; }" \
            "inletAir { type fixedValue; value uniform $int; }" \
            "outlet { type zeroGradient; }" "gas_to_solid { type zeroGradient; }"
    done
    field "$g/T" volScalarField "[temperature]" "uniform 300" \
        '"inlet.*" { type fixedValue; value uniform 300; }' "outlet { type zeroGradient; }" \
        "gas_to_solid { type coupledTemperature; value uniform 300; qr qr; }"
    field "$g/U" volVectorField "[velocity]" "uniform (0 0 0)" \
        "inletFuel { type fixedValue; value uniform (0 0.15 0.15); }" \
        "inletAir { type fixedValue; value uniform (0 0.15 -0.15); }" \
        "outlet { type zeroGradient; }" "gas_to_solid { type slip; }"
    field "$g/G" volScalarField "[mass/time^3]" "uniform 0" \
        '"(inlet.*|outlet|gas_to_solid)" { type MarshakRadiation; emissivityMode lookup; emissivity uniform 1; value uniform 0; }'
    field "$g/alphat" volScalarField "[thermalConductivity/specificHeatCapacity]" "uniform 0" \
        '"(inlet.*|outlet)" { type calculated; value uniform 0; }' \
        "gas_to_solid { type compressible::alphatWallFunction; value uniform 0; }"
    field "$g/nut" volScalarField "[kinematicViscosity]" "uniform 0" \
        '"(inlet.*|outlet)" { type calculated; value uniform 0; }' \
        "gas_to_solid { type nutkWallFunction; value uniform 0; }"
    field "$g/k" volScalarField "[energy/mass]" "uniform 0.00016875" \
        '"inlet.*" { type turbulentIntensityKineticEnergyInlet; intensity 0.05; value uniform 0.00016875; }' \
        "outlet { type zeroGradient; }" "gas_to_solid { type kqRWallFunction; value uniform 0.00016875; }"
    field "$g/epsilon" volScalarField "[energy/mass/time]" "uniform 3.60203e-06" \
        '"inlet.*" { type turbulentMixingLengthDissipationRateInlet; mixingLength 0.1; value uniform 3.60203e-06; }' \
        "outlet { type zeroGradient; }" "gas_to_solid { type epsilonWallFunction; value uniform 3.60203e-06; }"
    field "$g/p" volScalarField "[pressure]" "uniform 10 [bar]" '".*" { type calculated; value uniform 1e6; }'
    field "$g/p_rgh" volScalarField "[pressure]" "uniform 0" \
        '"inlet.*" { type fixedFluxPressure; value uniform 0; }' "outlet { type fixedValue; value uniform 0; }" \
        "gas_to_solid { type fixedFluxPressure; value uniform 0; }"
    field "$c/0/solid/T" volScalarField "[temperature]" "uniform 300" \
        "external { type externalTemperature; h 1e3 [W/m^2/K]; Ta 350; value uniform 300; }" \
        "solid_to_gas { type coupledTemperature; value uniform 300; qrNbr qr; }"

    # gas properties
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture multicomponentMixture; transport sutherland; thermo janaf;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
species (O2 H2O CH4 CO2 N2);
defaultSpecie N2;
EOF2
      species O2 31.9988 200 5000 "3.69758 0.00061352 -1.25884e-07 1.77528e-11 -1.13644e-15 -1233.93 3.18917" \
          "3.21294 0.00112749 -5.75615e-07 1.31388e-09 -8.76855e-13 -1005.25 6.03474" 1.753e-6 139
      species H2O 18.0153 200 5000 "2.67215 0.00305629 -8.73026e-07 1.201e-10 -6.39162e-15 -29899.2 6.86282" \
          "3.38684 0.00347498 -6.3547e-06 6.96858e-09 -2.50659e-12 -30208.1 2.59023" 2.978e-7 1064
      species CH4 16.0428 200 6000 "1.63543 0.0100844 -3.36924e-06 5.34973e-10 -3.15528e-14 -10005.6 9.9937" \
          "5.14988 -0.013671 4.91801e-05 -4.84744e-08 1.66694e-11 -10246.6 -4.64132" 1.0194e-06 171.06
      species CO2 44.01 200 5000 "4.45362 0.00314017 -1.27841e-06 2.394e-10 -1.66903e-14 -48967 -0.955396" \
          "2.27572 0.00992207 -1.04091e-05 6.86669e-09 -2.11728e-12 -48373.1 10.1885" 1.503e-6 222
      species N2 28.0134 200 5000 "2.92664 0.00148798 -5.68476e-07 1.0097e-10 -6.75335e-15 -922.798 5.98053" \
          "3.29868 0.00140824 -3.96322e-06 5.64152e-09 -2.44486e-12 -1020.9 3.95037" 1.401e-6 107
    } > "$c/constant/gas/physicalProperties"
    { header dictionary chemistryProperties
      cat <<'EOF2'
chemistryType { solver EulerImplicit; }
chemistry on;
initialChemicalTimeStep 1e-07;
EulerImplicitCoeffs { cTauChem 1; }
reactions
{
    methaneReaction
    {
        type irreversibleArrhenius;
        reaction "CH4^0.2 + 2O2^1.3 = CO2 + 2H2O";
        A 6.7e12 [(mol/cm^3)^-0.5/s];
        beta 0;
        Ea 48.4 [kcal/mol];
    }
}
EOF2
    } > "$c/constant/gas/chemistryProperties"
    { header dictionary combustionProperties; echo 'combustionModel PaSR; PaSRCoeffs { Cmix 1.0; }'; } \
        > "$c/constant/gas/combustionProperties"
    { header dictionary fvModels; echo 'radiation { type radiation; libs ("libradiationModels.so"); }'; } \
        > "$c/constant/gas/fvModels"
    cp "$c/constant/gas/fvModels" "$c/constant/solid/fvModels"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 0 0);'; } \
        > "$c/constant/gas/g"
    { header uniformDimensionedScalarField pRef; echo 'dimensions [1 -1 -2 0 0 0 0]; value 10 [bar];'; } \
        > "$c/constant/gas/pRef"
    { header dictionary momentumTransport; echo 'simulationType RAS; RAS { model kEpsilon; turbulence on; }'; } \
        > "$c/constant/gas/momentumTransport"
    { header dictionary thermophysicalTransport
      echo "RAS { model nonUnityLewisEddyDiffusivity; Prt 0.85; Sct $sct; }"; } \
        > "$c/constant/gas/thermophysicalTransport"
    { header dictionary radiationProperties
      cat <<'EOF2'
radiationModel P1;
solverFreq 1;
absorptionEmissionModel constant;
constantCoeffs { absorptivity 0.01; emissivity 0.01; E 0; }
scatterModel none;
sootModel none;
EOF2
    } > "$c/constant/gas/radiationProperties"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 50; }
    equationOfState { rho 8000; }
    thermodynamics { hf 0; Cv 450; }
    transport { kappa 80; }
}
EOF2
    } > "$c/constant/solid/physicalProperties"
    { header dictionary radiationProperties
      cat <<'EOF2'
radiationModel opaqueSolid;
absorptionEmissionModel constant;
constantCoeffs { absorptivity 0; emissivity 0.1; E 0; }
scatterModel none;
sootModel none;
EOF2
    } > "$c/constant/solid/radiationProperties"

    # gas numerics
    { header dictionary fvConstraints
      cat <<'EOF2'
ignition
{
    type fixedTemperature;
    cellZone { type box; zoneType cell; box (0.01 0.1 -0.01) (0.02 0.11 0.01); }
    mode uniform;
    temperature 2000;
    fraction { type table; values ((0 0) (1e-4 1) (1 1)); }
}
EOF2
    } > "$c/system/gas/fvConstraints"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div(phi,Yi_h) Gauss upwind;
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div(phi,K) Gauss linear;
    div(phi,(p|rho)) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/gas/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "rho.*" { solver diagonal; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|h|k|epsilon|Yi).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
    "G.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nCorrectors 2; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/gas/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/solid/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers { "e.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; } }
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { e 0.7; } }
EOF2
    } > "$c/system/solid/fvSolution"
    { header dictionary fvSolution; echo 'PIMPLE { nOuterCorrectors 1; }'; } > "$c/system/fvSolution"
    { header dictionary controlDict
      cat <<EOF2
regionSolvers { gas multicomponentFluid; solid solid; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-5;
writeControl timeStep; writeInterval 20; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
adjustTimeStep no;
EOF2
    } > "$c/system/controlDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for r in gas solid; do mkdir -p "$REF/$r" "$REF/mesh/$r"; done
    mkdir -p "$REF/gas0"
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 &&
        splitMeshRegions -cellZonesOnly -overwrite > log.splitMeshRegions 2>&1 &&
        setFields -region gas > log.setFields 2>&1 &&
        foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    # (':' is kept out of the stored file names)
    for f in U p_rgh T O2 CH4 N2 CO2 H2O k epsilon G PaSR:kappa; do
        gzip -9 -n -c "$WORK/ref/$END/gas/$f" > "$REF/gas/${f/:/_}.gz"
    done
    gzip -9 -n -c "$WORK/ref/$END/solid/T" > "$REF/solid/T.gz"
    for f in $YS; do gzip -9 -n -c "$WORK/ref/0/gas/$f" > "$REF/gas0/$f.gz"; done
    for r in gas solid; do
        for f in $MESH; do gzip -9 -n -c "$WORK/ref/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    for r in gas solid; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    for f in $YS; do gunzip -c "$REF/gas0/$f.gz" > "$1/0/gas/$f"; done
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compare() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/gas" "$WORK/reference/gas" "$TOL" $GAS_NAMES &&
        python3 "$FIELDS" "$1/$END/solid" "$WORK/reference/solid" "$TOL" $SOLID_NAMES
}

rm -rf "$WORK/reference"
for r in gas solid; do mkdir -p "$WORK/reference/$r"; done
for f in U p_rgh T O2 CH4 N2 CO2 H2O k epsilon G PaSR:kappa; do
    gunzip -c "$REF/gas/${f/:/_}.gz" > "$WORK/reference/gas/$f"
done
gunzip -c "$REF/solid/T.gz" > "$WORK/reference/solid/T"
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS reverse burner"; else echo "FAIL reverse burner"; fail=1; fi
# Determinism: a second run writes the same files.
setUp "$WORK/again"
runVela "$WORK/again"
same=1
for f in "$WORK"/case/$END/gas/* "$WORK"/case/$END/solid/*; do
    cmp -s "$f" "$WORK/again/${f#"$WORK"/case/}" || { echo "  differs between runs: ${f#"$WORK"/case/}"; same=0; }
done
if [ "$same" = 1 ]; then echo "PASS determinism (two runs identical)"; else echo "FAIL determinism"; fail=1; fi
setUp "$WORK/control" 0.77
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (Sct 0.7 -> 0.77)"
fi
# Chemistry control: the activation energy 48.4 -> 48.5 kcal/mol.
setUp "$WORK/control2"
sed -i 's/Ea 48.4 \[kcal/Ea 48.5 [kcal/' "$WORK/control2/constant/gas/chemistryProperties"
grep -q "Ea 48.5" "$WORK/control2/constant/gas/chemistryProperties" || { echo "control2 edit failed"; exit 1; }
runVela "$WORK/control2"
if compare "$WORK/control2" > "$WORK/control2/compare.log" 2>&1; then
    cat "$WORK/control2/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (Ea 48.4 -> 48.5 kcal/mol)"
fi
[ "$fail" = 0 ] && echo "== foundation reverse burner validation: PASS" ||
    { echo "== foundation reverse burner validation: FAIL"; exit 1; }

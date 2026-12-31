#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's multicomponentFluid module with a
# single-step combustion model (infinitelyFastChemistry) and buoyancy,
# against stored OpenFOAM 13 results. VelaCFD runs it with its fireFoam solver
# in OpenFOAM 13's forms: the reaction from combustionProperties, the fluid
# module's buoyant pressure corrector with its lagged net force, dp/dt starting
# at zero, rho (U & g) in the energy equation, alphat predicted at the start
# of the step, the 2-D fvDOM ray weights, greyMeanCombustion absorption and
# the mixtureFraction soot model on the reaction's molar coefficients.
# The case: a 2-D box, 0.2 m x 0.4 m, 30 x 60 cells, methane entering from a
# slot in the floor into air, ignited by the reaction from the first step,
# hydrostatic initialisation, radiation solved every second step, 6 steps.
# Species and enthalpy are convected with upwind: limited multivariate
# schemes react to round-off-sized mass fractions that the linear solvers
# leave differently.
# The fire again with OpenFOAM 14's name for the absorption model,
# greyMeanReaction (its coefficients in a dictionary of that name).
# Must-fail control: the same case with C 4 instead of 5 in the combustion
# model.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_single_step_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_single_step_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_single_step_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationSingleStep"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_SINGLE_STEP13_TOL:-1e-10}
END=0.006
NAMES="U p p_rgh T CH4 O2 CO2 H2O soot G"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# dir name dimensions internal fuel floor open
scalarField() {
    { header volScalarField "$2"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    fuel { %s }\n    floor { %s }\n    open { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6" "$7"
    } > "$1/0/$2"
}

species() {  # name W As Ts high low
    printf '%s\n{\n    specie { molWeight %s; }\n' "$1" "$2"
    printf '    thermodynamics { Tlow 200; Thigh 5000; Tcommon 1000;\n        highCpCoeffs (%s);\n        lowCpCoeffs (%s); }\n' "$5" "$6"
    printf '    transport { As %s; Ts %s; }\n}\n' "$3" "$4"
}

absorber() {  # name a0 a1
    printf '    %s { Tcommon 200; Tlow 200; Thigh 2500; invTemp false;\n' "$1"
    printf '        loTcoeffs (0 0 0 0 0 0); hiTcoeffs (%s %s 0 0 0 0); }\n' "$2" "$3"
}

setUp() {  # dir C
    local c=$1 C=$2
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices
(
    (-10 0 -1) (-2 0 -1) (2 0 -1) (10 0 -1) (-10 40 -1) (-2 40 -1) (2 40 -1) (10 40 -1)
    (-10 0 1) (-2 0 1) (2 0 1) (10 0 1) (-10 40 1) (-2 40 1) (2 40 1) (10 40 1)
);
blocks
(
    hex (0 1 5 4 8 9 13 12) (12 60 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) (6 60 1) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) (12 60 1) simpleGrading (1 1 1)
);
boundary
(
    fuel { type patch; faces ((1 2 10 9)); }
    floor { type wall; faces ((0 1 9 8) (2 3 11 10)); }
    open { type patch; faces ((4 12 13 5) (5 13 14 6) (6 14 15 7) (0 8 12 4) (3 7 15 11)); }
    frontAndBack { type empty; faces ((0 4 5 1) (1 5 6 2) (2 6 7 3) (8 9 13 12) (9 10 14 13) (10 11 15 14)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver multicomponentFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 6; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,Yi_h) Gauss upwind;
    div(phi,K) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    div(Ji,Ii_h) Gauss upwind;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "rho.*" { solver diagonal; }
    "(p_rgh|ph_rgh)(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|h|Yi)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    "Ii.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0;
    hydrostaticInitialisation yes; nHydrostaticCorrectors 3;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<EOF
thermoType
{
    type hePsiThermo; mixture multicomponentMixture; transport sutherland; thermo janaf;
    energy sensibleEnthalpy; equationOfState perfectGas; specie specie;
}
species (CH4 O2 CO2 H2O N2);
defaultSpecie N2;
fuel CH4;
EOF
      species CH4 16.0428 1.0194e-06 171.06 \
          "1.63543 0.0100844 -3.36924e-06 5.34973e-10 -3.15528e-14 -10005.6 9.9937" \
          "5.14988 -0.013671 4.91801e-05 -4.84744e-08 1.66694e-11 -10246.6 -4.64132"
      species O2 31.9988 1.753e-06 139 \
          "3.69758 0.00061352 -1.25884e-07 1.77528e-11 -1.13644e-15 -1233.93 3.18917" \
          "3.21294 0.00112749 -5.75615e-07 1.31388e-09 -8.76855e-13 -1005.25 6.03474"
      species CO2 44.01 1.503e-06 222 \
          "4.45362 0.00314017 -1.27841e-06 2.394e-10 -1.66903e-14 -48967 -0.955396" \
          "2.27572 0.00992207 -1.04091e-05 6.86669e-09 -2.11728e-12 -48373.1 10.1885"
      species H2O 18.0153 2.978e-07 1064 \
          "2.67215 0.00305629 -8.73026e-07 1.201e-10 -6.39162e-15 -29899.2 6.86282" \
          "3.38684 0.00347498 -6.3547e-06 6.96858e-09 -2.50659e-12 -30208.1 2.59023"
      species N2 28.0134 1.401e-06 107 \
          "2.92664 0.00148798 -5.68476e-07 1.0097e-10 -6.75335e-15 -922.798 5.98053" \
          "3.29868 0.00140824 -3.96322e-06 5.64152e-09 -2.44486e-12 -1020.9 3.95037"
    } > "$c/constant/physicalProperties"
    { header dictionary combustionProperties
      printf 'combustionModel infinitelyFastChemistry;\n'
      printf 'infinitelyFastChemistryCoeffs { semiImplicit no; C %s; }\n' "$C"
      printf 'reaction { reaction "CH4 + 2O2 + 7.52N2 = CO2 + 2H2O + 7.52N2"; }\n'
    } > "$c/constant/combustionProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary fvModels; echo 'radiation { type radiation; libs ("libradiationModels.so"); }'; } \
        > "$c/constant/fvModels"
    { header dictionary radiationProperties
      printf 'radiation on;\nradiationModel fvDOM;\n'
      printf 'fvDOMCoeffs { nPhi 2; nTheta 0; tolerance 1e-3; maxIter 3; }\nsolverFreq 2;\n'
      printf 'absorptionEmissionModel greyMeanCombustion;\n'
      printf 'greyMeanCombustionCoeffs\n{\n    lookUpTableFileName none;\n    EhrrCoeff 0.1;\n'
      absorber CO2 0.35 -1e-4
      absorber H2O 0.25 -5e-5
      absorber CH4 0.1 0
      printf '}\nscatterModel none;\nsootModel mixtureFraction;\n'
      printf 'mixtureFractionCoeffs { nuSoot 0.05; Wsoot 12; }\n'
    } > "$c/constant/radiationProperties"
    { header uniformDimensionedVectorField g
      printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } > "$c/constant/g"
    { header uniformDimensionedScalarField hRef; printf 'dimensions [0 1 0 0 0 0 0];\nvalue 0;\n'; } \
        > "$c/constant/hRef"
    { header uniformDimensionedScalarField pRef; printf 'dimensions [1 -1 -2 0 0 0 0];\nvalue 101325;\n'; } \
        > "$c/constant/pRef"

    local d0='[0 0 0 0 0 0 0]' io='type inletOutlet; inletValue uniform'
    scalarField "$c" CH4 "$d0" 0 'type fixedValue; value uniform 1;' 'type zeroGradient;' "$io 0; value uniform 0;"
    scalarField "$c" O2 "$d0" 0.23301 'type fixedValue; value uniform 0;' 'type zeroGradient;' \
        "$io 0.23301; value uniform 0.23301;"
    scalarField "$c" N2 "$d0" 0.76699 'type fixedValue; value uniform 0;' 'type zeroGradient;' \
        "$io 0.76699; value uniform 0.76699;"
    scalarField "$c" Ydefault "$d0" 0 'type fixedValue; value uniform 0;' 'type zeroGradient;' \
        "$io 0; value uniform 0;"
    scalarField "$c" T '[0 0 0 1 0 0 0]' 300 'type fixedValue; value uniform 300;' 'type zeroGradient;' \
        "$io 300; value uniform 300;"
    scalarField "$c" soot "$d0" 0 'type calculated; value uniform 0;' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;'
    scalarField "$c" p '[1 -1 -2 0 0 0 0]' 101325 'type calculated; value uniform 101325;' \
        'type calculated; value uniform 101325;' 'type calculated; value uniform 101325;'
    scalarField "$c" p_rgh '[1 -1 -2 0 0 0 0]' 0 'type fixedFluxPressure; value uniform 0;' \
        'type fixedFluxPressure; value uniform 0;' 'type prghTotalHydrostaticPressure; value uniform 0;'
    scalarField "$c" ph_rgh '[1 -1 -2 0 0 0 0]' 0 'type fixedFluxPressure; value uniform 0;' \
        'type fixedFluxPressure; value uniform 0;' 'type fixedValue; value uniform 0;'
    local rad='emissivityMode lookup; emissivity uniform 1; value uniform 0;'
    scalarField "$c" G '[1 0 -3 0 0 0 0]' 0 "type MarshakRadiation; $rad" "type MarshakRadiation; $rad" \
        "type MarshakRadiation; $rad"
    scalarField "$c" IDefault '[1 0 -3 0 0 0 0]' 0 "type greyDiffusiveRadiation; $rad" \
        "type greyDiffusiveRadiation; $rad" "type greyDiffusiveRadiation; $rad"
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      printf '    fuel { type fixedValue; value uniform (0 0.1 0); }\n'
      printf '    floor { type noSlip; }\n'
      printf '    open { type pressureInletOutletVelocity; value uniform (0 0 0); }\n'
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$c/0/U"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 5
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/fire" 5
runVela "$WORK/fire"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/fire/$END" "$r" "$TOL" $NAMES; then
    echo "PASS methane slot fire"
else
    echo "FAIL methane slot fire"; fail=1
fi

# OpenFOAM 14's name for the absorption model (greyMeanReaction, its
# coefficients in a dictionary of that name): the same results.
setUp "$WORK/renamed" 5
sed -i 's/^absorptionEmissionModel greyMeanCombustion;/absorptionEmissionModel greyMeanReaction;/; s/^greyMeanCombustionCoeffs$/greyMeanReaction/' \
    "$WORK/renamed/constant/radiationProperties"
grep -q '^greyMeanReaction$' "$WORK/renamed/constant/radiationProperties"
runVela "$WORK/renamed"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/renamed/$END" "$r" "$TOL" $NAMES; then
    echo "PASS methane slot fire, OpenFOAM 14 greyMeanReaction name"
else
    echo "FAIL methane slot fire, OpenFOAM 14 greyMeanReaction name"; fail=1
fi

setUp "$WORK/control" 4
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the reaction rate"; fail=1
else
    echo "PASS must-fail control (C 4)"
fi

[ "$fail" = 0 ] && echo "== foundation single-step combustion (infinitelyFastChemistry) validation: PASS" ||
    { echo "== foundation single-step combustion (infinitelyFastChemistry) validation: FAIL"; exit 1; }

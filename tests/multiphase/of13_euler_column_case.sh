# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
# Sourced by the OpenFOAM 13 multiphaseEuler bubble-column gates
# (of13_euler_refiner_validation.sh, of13_euler_deforming_validation.sh):
# header, field and setUp, which writes the 3-D bubble column (10x30x4
# cells, air injected at the bottom into water, isothermal laminar phases
# with drag and virtual mass, the refiner topology changer).

header() {  # class object
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    walls { %s }\n}\n' "$5" "$6" "$7"
    } > "$1"
}

setUp() {  # dir
    local c=$1 ph
    rm -rf "$c"; mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary blockMeshDict; cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.15 0 0) (0.15 1 0) (0 1 0) (0 0 0.1) (0.15 0 0.1) (0.15 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (10 30 4) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((1 5 4 0)); }
    outlet { type patch; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict; cat <<'EOF'
defaultFieldValues ( volScalarFieldValue alpha.air 1 volScalarFieldValue alpha.water 0 );
regions
(
    boxToCell
    {
        box (0 0 -0.1) (0.15 0.701 0.2);
        fieldValues ( volScalarFieldValue alpha.air 0 volScalarFieldValue alpha.water 1 );
    }
);
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict; cat <<'EOF'
solver multiphaseEuler;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.2; deltaT 0.005;
writeControl adjustableRunTime; writeInterval 0.1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; adjustTimeStep no;
runTimeModifiable no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes; cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,alpha) Gauss vanLeer;
    div(phir,alpha,alpha) Gauss vanLeer;
    div(alphaRhoPhi,U) Gauss limitedLinearV 1;
    div(phi,U) Gauss limitedLinearV 1;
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
    { header dictionary fvSolution; cat <<'EOF'
solvers
{
    "alpha.*" { nCorrectors 1; nSubCycles 2; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    p_rghFinal { $p_rgh; }
    "pcorr.*" { $p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE
{
    nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
    faceMomentum no; VmDdtCorrection yes; dragCorrection yes;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict; cat <<'EOF'
topoChanger
{
    type refiner; libs ("libfvMeshTopoChangers.so");
    refineInterval 1; field alpha.air; lowerRefineLevel 0.01; upperRefineLevel 0.99;
    unrefineLevel 10; nBufferLayers 1; maxRefinement 1; maxCells 200000; dumpLevel false;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    { header uniformDimensionedVectorField g; echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"; } \
        > "$c/constant/g"
    { header dictionary phaseProperties; cat <<'EOF'
phases (air water);
air
{
    type pureIsothermalPhaseModel;
    diameterModel isothermal;
    isothermalCoeffs { d0 3e-3; p0 1e5; }
    residualAlpha 1e-6;
}
water
{
    type pureIsothermalPhaseModel;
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
}
surfaceTension { air_water { type constant; sigma 0.07; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer; cat <<'EOF'
drag
{
    air_dispersedIn_water { type SchillerNaumann; }
    water_dispersedIn_air { type SchillerNaumann; }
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
    for ph in air water; do
        { header dictionary "momentumTransport.$ph"; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.$ph"
    done
    { header dictionary physicalProperties.air; cat <<'EOF'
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
    { header dictionary physicalProperties.water; cat <<'EOF'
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
    field "$c/0/alpha.air" volScalarField "[0 0 0 0 0 0 0]" "uniform 1" "type fixedValue; value uniform 0.5;" \
        "type inletOutlet; phi phi.air; inletValue uniform 1; value uniform 1;" "type zeroGradient;"
    field "$c/0/alpha.water" volScalarField "[0 0 0 0 0 0 0]" "uniform 0" "type fixedValue; value uniform 0.5;" \
        "type inletOutlet; phi phi.water; inletValue uniform 0; value uniform 0;" "type zeroGradient;"
    field "$c/0/U.air" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0.1 0)" "type fixedValue; value uniform (0 0.1 0);" \
        "type pressureInletOutletVelocity; phi phi.air; value \$internalField;" "type fixedValue; value uniform (0 0 0);"
    field "$c/0/U.water" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" "type fixedValue; value uniform (0 0 0);" \
        "type pressureInletOutletVelocity; phi phi.water; value \$internalField;" "type fixedValue; value uniform (0 0 0);"
    for ph in air water; do
        field "$c/0/T.$ph" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" "type fixedValue; value uniform 300;" \
            "type inletOutlet; phi phi.$ph; inletValue uniform 300; value uniform 300;" "type zeroGradient;"
    done
    field "$c/0/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" "type calculated; value \$internalField;" \
        "type calculated; value \$internalField;" "type calculated; value \$internalField;"
    field "$c/0/p_rgh" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" "type fixedFluxPressure; value \$internalField;" \
        "type prghPressure; p \$internalField; value \$internalField;" "type fixedFluxPressure; value \$internalField;"
}

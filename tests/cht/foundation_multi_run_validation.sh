#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM Foundation's multi-region runs (foamMultiRun):
# a 2-D water channel (kOmegaSST, e energy, gravity) over a heated copper
# plate, 10 steps of chtMultiRegionFoam, written twice:
#   - as OpenFOAM v1912 expects it (constant/regionProperties,
#     thermophysicalProperties, heSolidThermo, turbulenceProperties with Prt
#     in the model coefficients, turbulentTemperatureRadCoupledMixed,
#     div(phiv,p), a scalarSemiImplicitSource on the solid h, p_rgh fixed at
#     1e5 on the outlet), run by OpenFOAM and by VelaCFD;
#   - as an OpenFOAM Foundation case: no `application`, regionSolvers in
#     controlDict, physicalProperties (constSolidThermo with uniform rho, Cv
#     and kappa for the solid, no solid p file), momentumTransport and
#     thermophysicalTransport (eddyDiffusivity Prt), coupledTemperature,
#     div(phi,(p|rho)), a heatSource fvModel and e solvers on the solid,
#     constant/pRef (p = p_rgh + rho gh + pRef, the outlet p_rgh at 0) and
#     gravity in constant/fluid/g (v1912: constant/g); run by VelaCFD (-strict).
# VelaCFD on the Foundation layout must agree with VelaCFD on the v1912
# layout to 1e-10 (only the p_rgh level differs) and with OpenFOAM v1912
# to 1e-9. Must-fail control: the Foundation heat source x 1.001.
#
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_multi_run_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v chtMultiRegionFoam >/dev/null || { echo "OpenFOAM is not sourced (chtMultiRegionFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
# The Foundation copies are checked against the same case in v1912 layout:
# VelaCFD runs them with v1912's compressible discretisation (OpenFOAM 13's
# own stress form and pressure work are validated against OpenFOAM 13 in
# the foundationBlockedChannel gate).
export VELA_V1912_FORMS=1
COMPARE="$HERE/../solvers/compare_fields.py"

header() {  # class object
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}
field() {  # file class object dimensions internal boundary-body
    { header "$2" "$3"; printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n%s\n}\n' "$4" "$5" "$6"; } > "$1"
}

c="$WORK/v1912"
rm -rf "$c" "$WORK/v1912_vela" "$WORK/foundation" "$WORK/foundation_control"
mkdir -p "$c/system" "$c/constant"

# --- the mesh: solid plate (y -0.02..0) under the channel (y 0..0.04) -------------
{ header dictionary blockMeshDict; cat << 'EOF'
convertToMeters 0.01;
vertices
(
    (0 -2 0) (10 -2 0) (10 0 0) (0 0 0) (10 4 0) (0 4 0)
    (0 -2 1) (10 -2 1) (10 0 1) (0 0 1) (10 4 1) (0 4 1)
);
blocks
(
    hex (0 1 2 3 6 7 8 9) solid (30 6 1) simpleGrading (1 1 1)
    hex (3 2 4 5 9 8 10 11) fluid (30 12 1) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((3 9 11 5)); }
    outlet { type patch; faces ((2 4 10 8)); }
    top { type wall; faces ((5 11 10 4)); }
    plate { type wall; faces ((0 6 9 3) (1 2 8 7) (0 1 7 6)); }
    frontAndBack { type empty; faces ((0 3 2 1) (6 7 8 9) (3 5 4 2) (9 8 10 11)); }
);
EOF
} > "$c/system/blockMeshDict"
{ header dictionary controlDict; cat << 'EOF'
application     chtMultiRegionFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.1;
deltaT          0.01;
writeControl    runTime;
writeInterval   0.1;
purgeWrite      0;
writeFormat     ascii;
writePrecision  17;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
adjustTimeStep  no;
maxCo           1;
maxDi           10;
EOF
} > "$c/system/controlDict"
{ header dictionary fvSchemes; printf 'ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n'
  printf 'divSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\n'
  printf 'interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n'; } > "$c/system/fvSchemes"
{ header dictionary fvSolution; printf 'PIMPLE { nOuterCorrectors 1; }\n'; } > "$c/system/fvSolution"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1) ||
    { echo "mesh generation failed"; tail "$c"/log.*; exit 1; }
rm -rf "$c/0" "$c/constant/polyMesh"

# --- regions ----------------------------------------------------------------------
mkdir -p "$c/0/fluid" "$c/0/solid" "$c/system/fluid" "$c/system/solid"
{ header dictionary regionProperties; printf 'regions (fluid (fluid) solid (solid));\n'; } > "$c/constant/regionProperties"
{ header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
    > "$c/constant/g"
{ header dictionary thermophysicalProperties; cat << 'EOF'
thermoType
{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          eConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18; }
    equationOfState { rho 998.19; }
    thermodynamics { Cv 4150; Hf 0; }
    transport { mu 1.0005e-3; Pr 6.31; }
}
EOF
} > "$c/constant/fluid/thermophysicalProperties"
{ header dictionary thermophysicalProperties; cat << 'EOF'
thermoType
{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIso;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}
mixture
{
    specie { molWeight 63.5; }
    transport { kappa 380; }
    thermodynamics { Hf 0; Cp 385; }
    equationOfState { rho 8940; }
}
EOF
} > "$c/constant/solid/thermophysicalProperties"
{ header dictionary turbulenceProperties
  printf 'simulationType RAS;\nRAS\n{\n    RASModel kOmegaSST;\n    turbulence on;\n    printCoeffs on;\n'
  printf '    kOmegaSSTCoeffs { Prt 0.85; }\n}\n'; } > "$c/constant/fluid/turbulenceProperties"
for r in fluid solid; do
    { header dictionary radiationProperties; printf 'radiation off;\nradiationModel none;\n'; } \
        > "$c/constant/$r/radiationProperties"
done
{ header dictionary fvOptions; cat << 'EOF'
plateHeat
{
    type            scalarSemiImplicitSource;
    selectionMode   all;
    volumeMode      specific;
    injectionRateSuSp { h (5e7 0); }
}
EOF
} > "$c/constant/solid/fvOptions"

{ header dictionary fvSchemes; cat << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss upwind;
    div(phi,k)      Gauss upwind;
    div(phi,omega)  Gauss upwind;
    div(phi,e)      Gauss upwind;
    div(phi,K)      Gauss linear;
    div(phiv,p)     Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
} > "$c/system/fluid/fvSchemes"
{ header dictionary fvSolution; cat << 'EOF'
solvers
{
    "(rho|rhoFinal)" { solver diagonal; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
    p_rghFinal { $p_rgh; }
    "(U|e|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|e|k|omega)Final" { $U; }
}
PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
}
relaxationFactors { equations { ".*" 1; } }
EOF
} > "$c/system/fluid/fvSolution"
{ header dictionary fvSchemes; cat << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
} > "$c/system/solid/fvSchemes"
{ header dictionary fvSolution; cat << 'EOF'
solvers
{
    h { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    hFinal { $h; }
}
PIMPLE { nNonOrthogonalCorrectors 0; }
EOF
} > "$c/system/solid/fvSolution"

E='    frontAndBack { type empty; }'
coupled='type compressible::turbulentTemperatureRadCoupledMixed; Tnbr T; qrNbr none; qr none;'
field "$c/0/fluid/U" volVectorField U "[0 1 -1 0 0 0 0]" "(0.05 0 0)" "$E
    inlet { type fixedValue; value uniform (0.05 0 0); }
    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }
    \"(top|fluid_to_solid)\" { type noSlip; }"
field "$c/0/fluid/T" volScalarField T "[0 0 0 1 0 0 0]" 300 "$E
    inlet { type fixedValue; value uniform 300; }
    outlet { type inletOutlet; inletValue uniform 300; value uniform 300; }
    top { type zeroGradient; }
    fluid_to_solid { $coupled kappaMethod fluidThermo; value uniform 300; }"
field "$c/0/fluid/p" volScalarField p "[1 -1 -2 0 0 0 0]" 1e5 "$E
    \".*\" { type calculated; value uniform 1e5; }"
field "$c/0/fluid/p_rgh" volScalarField p_rgh "[1 -1 -2 0 0 0 0]" 1e5 "$E
    \".*\" { type fixedFluxPressure; value uniform 1e5; }
    outlet { type fixedValue; value uniform 1e5; }"
field "$c/0/fluid/k" volScalarField k "[0 2 -2 0 0 0 0]" 1e-5 "$E
    inlet { type fixedValue; value uniform 1e-5; }
    outlet { type inletOutlet; inletValue uniform 1e-5; value uniform 1e-5; }
    \"(top|fluid_to_solid)\" { type kqRWallFunction; value uniform 1e-5; }"
field "$c/0/fluid/omega" volScalarField omega "[0 0 -1 0 0 0 0]" 1 "$E
    inlet { type fixedValue; value uniform 1; }
    outlet { type inletOutlet; inletValue uniform 1; value uniform 1; }
    \"(top|fluid_to_solid)\" { type omegaWallFunction; value uniform 1; }"
field "$c/0/fluid/nut" volScalarField nut "[0 2 -1 0 0 0 0]" 0 "$E
    \".*\" { type calculated; value uniform 0; }
    \"(top|fluid_to_solid)\" { type nutkWallFunction; value uniform 0; }"
field "$c/0/fluid/alphat" volScalarField alphat "[1 -1 -1 0 0 0 0]" 0 "$E
    \".*\" { type calculated; value uniform 0; }
    \"(top|fluid_to_solid)\" { type compressible::alphatWallFunction; value uniform 0; }"
field "$c/0/solid/T" volScalarField T "[0 0 0 1 0 0 0]" 300 "$E
    plate { type zeroGradient; }
    solid_to_fluid { $coupled kappaMethod solidThermo; value uniform 300; }"
field "$c/0/solid/p" volScalarField p "[1 -1 -2 0 0 0 0]" 1e5 "$E
    \".*\" { type calculated; value uniform 1e5; }"
cp -r "$c" "$WORK/v1912_vela"

# --- the Foundation layout --------------------------------------------------------
f="$WORK/foundation"
cp -r "$c" "$f"
rm -rf "$f"/log.* "$f/constant/regionProperties" "$f/constant/fluid/radiationProperties" \
    "$f/constant/solid/radiationProperties" "$f/constant/solid/fvOptions" "$f/0/solid/p"
sed -i '/^application/d' "$f/system/controlDict"
printf 'regionSolvers\n{\n    fluid fluid;\n    solid solid;\n}\n' >> "$f/system/controlDict"
mv "$f/constant/g" "$f/constant/fluid/g"
{ header dictionary pRef; printf 'dimensions [1 -1 -2 0 0 0 0];\nvalue 1e5;\n'; } > "$f/constant/fluid/pRef"
mv "$f/constant/fluid/thermophysicalProperties" "$f/constant/fluid/physicalProperties"
sed -i 's/Hf 0;/hf 0;/' "$f/constant/fluid/physicalProperties"
rm "$f/constant/fluid/turbulenceProperties"
{ header dictionary momentumTransport; printf 'simulationType RAS;\nRAS\n{\n    model kOmegaSST;\n    turbulence on;\n}\n'; } \
    > "$f/constant/fluid/momentumTransport"
{ header dictionary thermophysicalTransport; printf 'RAS\n{\n    model eddyDiffusivity;\n    Prt 0.85;\n}\n'; } \
    > "$f/constant/fluid/thermophysicalTransport"
rm "$f/constant/solid/thermophysicalProperties"
{ header dictionary physicalProperties
  printf 'thermoType constSolidThermo;\nrho { type uniform; value 8940; }\nCv { type uniform; value 385; }\n'
  printf 'kappa { type uniform; value 380; }\n'; } > "$f/constant/solid/physicalProperties"
{ header dictionary fvModels; printf 'plateHeat\n{\n    type heatSource;\n    cellZone all;\n    q 5e7;\n}\n'; } \
    > "$f/constant/solid/fvModels"
sed -i 's/div(phiv,p) /div(phi,(p|rho)) /' "$f/system/fluid/fvSchemes"
sed -i 's/^    h {/    e {/; s/hFinal { \$h; }/eFinal { $e; }/' "$f/system/solid/fvSolution"
sed -i 's/type compressible::turbulentTemperatureRadCoupledMixed; Tnbr T; qrNbr none; qr none; kappaMethod [a-zA-Z]*;/type coupledTemperature;/' \
    "$f/0/fluid/T" "$f/0/solid/T"
sed -i 's/uniform 1e5;/uniform 0;/g' "$f/0/fluid/p_rgh"
cp -r "$f" "${f}_control"
sed -i 's/q 5e7;/q 5.005e7;/' "${f}_control/constant/solid/fvModels"

# --- runs and comparisons -----------------------------------------------------------
fail=0
(cd "$c" && chtMultiRegionFoam > log.chtMultiRegionFoam 2>&1) ||
    { echo "chtMultiRegionFoam failed"; tail "$c/log.chtMultiRegionFoam"; exit 1; }
for v in "$WORK/v1912_vela" "$f" "${f}_control"; do
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "  vela failed ($v)"; tail "$v/log.vela"; fail=1; }
done
[ "$fail" -eq 0 ] || exit 1
grep -q "OpenFOAM Foundation foamMultiRun (regionSolvers): running as chtMultiRegionFoam" "$f/log.vela" ||
    { echo "  regionSolvers were not mapped to chtMultiRegionFoam"; fail=1; }
fluidFields="U T p phi k omega nut alphat"
echo "== VelaCFD, Foundation layout vs v1912 layout"
python3 "$COMPARE" "$f/0.1/fluid" "$WORK/v1912_vela/0.1/fluid" 1e-10 $fluidFields || fail=1
python3 "$COMPARE" "$f/0.1/solid" "$WORK/v1912_vela/0.1/solid" 1e-10 T || fail=1
echo "== VelaCFD, Foundation layout vs OpenFOAM v1912"
python3 "$COMPARE" "$f/0.1/fluid" "$c/0.1/fluid" 1e-9 $fluidFields || fail=1
python3 "$COMPARE" "$f/0.1/solid" "$c/0.1/solid" 1e-9 T || fail=1
echo "== VelaCFD, v1912 layout vs OpenFOAM v1912 (p_rgh too)"
python3 "$COMPARE" "$WORK/v1912_vela/0.1/fluid" "$c/0.1/fluid" 1e-9 $fluidFields p_rgh || fail=1
if python3 "$COMPARE" "${f}_control/0.1/solid" "$c/0.1/solid" 1e-9 T > "${f}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see the heat source x 1.001"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then
    echo "Foundation foamMultiRun gate FAILED"
    exit 1
fi
echo "Foundation foamMultiRun gate passed"

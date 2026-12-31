#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Buoyant heat-transfer solvers against OpenFOAM v1912: the tutorials of
# buoyantBoussinesqSimpleFoam, buoyantBoussinesqPimpleFoam, buoyantSimpleFoam
# and buoyantPimpleFoam are run by OpenFOAM and by `vela -strict` with tight
# linear-solver tolerances, and U, p_rgh, p, T, phi (and alphat and the
# turbulence fields where the case has them) are compared: the largest
# difference must be below the case's tolerance times the largest reference
# value. The Boussinesq solvers agree to about 1e-10 (tolerance 1e-7). The
# compressible ones solve for p_rgh around 1e5 Pa, so a converged pressure
# solve is only defined to about 1e-9 Pa, which moves U by ~1e-8 per step:
# their tolerance is 1e-6, over a few steps.
#
#   hotRoomSimple        buoyantBoussinesqSimpleFoam hotRoom (kEpsilon,
#                        alphatJayatillekeWallFunction, p_rgh relaxation)
#   hotRoomPimple        buoyantBoussinesqPimpleFoam hotRoom (PISO, 2 correctors)
#   hotRoomPimpleOuter   the same with the momentum predictor and 2 outer
#                        correctors (relaxed)
#   hotRoomPimpleRefined hotRoomPimple with the cells around the heater
#                        refined (non-orthogonal faces, corrected schemes)
#   BenardCells          buoyantBoussinesqPimpleFoam BenardCells (laminar)
#   iglooWithFridges     buoyantBoussinesqSimpleFoam iglooWithFridges
#                        (snappyHexMesh, kEpsilon), 3 iterations with the
#                        Debian v1912 reconstruct aliasing reproduced
#   buoyantCavity        buoyantSimpleFoam buoyantCavity (kOmegaSST, closed
#                        volume, compressible::alphatWallFunction), coarsened,
#                        continued for 5 iterations from OpenFOAM's
#                        iteration 20 (from rest, the first fluxes are
#                        round-off and h ~ 3e5 J/kg amplifies them). The
#                        frontAndBack nutUWallFunction is nutkWallFunction
#                        (nutUWallFunction is not implemented).
#   hotRoomCompressible  buoyantPimpleFoam hotRoom (kEpsilon, p_rgh with
#                        no fixed level, so p from the initial mass),
#                        coarsened; the ceiling's lumpedMassWallTemperature
#                        (not implemented) is a fixed 300 K
#   hotRoomCompressibleCN  hotRoomCompressible with CrankNicolson 0.9
#   hotRoomCompressibleOuter  the same with 2 outer correctors and
#                        relaxation
#   hotRoomBuoyantKEpsilon  hotRoomCompressible with buoyantKEpsilon
#   hotRoomBoussinesqEoS hotRoomCompressible with the Boussinesq equation of
#                        state (sutherland/janaf)
#   hotRoomCompressibleRefined  hotRoomCompressible with the cells around
#                        the heater refined (non-orthogonal faces, corrected
#                        schemes): stale fixedFluxPressure values
#   hotRadiationRoom     buoyantSimpleFoam hotRadiationRoom (P1 radiation,
#                        constantAbsorptionEmission, MarshakRadiation walls,
#                        kEpsilon), 3 iterations; G is compared too
#   radiationRoom        hotRoomCompressible with P1 radiation: emission
#                        E = 100, wall emissivity 0.5 from
#                        boundaryRadiationProperties, a
#                        MarshakRadiationFixedTemperature ceiling, solverFreq
#                        2 and 2 outer correctors (G and GFinal solvers)
#   hotRadiationRoomFvDOM  buoyantSimpleFoam hotRadiationRoomFvDOM (fvDOM, 60
#                        rays, greyDiffusiveRadiation black walls, ray
#                        relaxation), coarsened, solverFreq 1; G, four rays
#                        and qr compared
#   radiationRoomFvDOM   the same with 32 rays, grey walls (emissivity 0.6,
#                        box 0.9, so the walls reflect), E = 200, a gas
#                        emissivity that fvDOM ignores, solverFreq 2 and at
#                        most 3 sweeps (rays converge and drop out)
#   thermocoupleFvDOM    buoyantPimpleFoam thermocoupleTestCase (fvDOM,
#                        laminar), coarsened, solverFreq 2, continued from
#                        OpenFOAM's t = 0.2 (the rays read their restart
#                        files)
#   thermocoupleFvDOMFromVela  OpenFOAM continued from a time VelaCFD
#                        wrote in thermocoupleFvDOM (the rays' written
#                        mixed coefficients)
#   thermocouple2DFvDOM  the same case on a 2-D mesh (empty front and back:
#                        12 rays in the x-y plane)
#   circuitBoardBaffle1D buoyantSimpleFoam circuitBoardCooling with its 1D
#                        thermal baffle (thermalBaffle1D, a heat flux in the
#                        sheet), kEpsilon; the 3D baffle region is left out.
#                        Its control scales the baffle's conductivity
#   circuitBoardBaffle1DPower the same with the baffle's solid as
#                        hPowerSolidThermoPhysics (kappa = kappa0 (T/Tref)^n0,
#                        n0 4 at Tref 280 K); the control changes n0 by 0.1%
#   circuitBoardCooling  the whole tutorial: the 1D baffle and the 3D baffle
#                        region (thermalBaffle region model), region T
#                        compared too; the control scales its heat source Q
#   movingBox            overBuoyantPimpleDyMFoam movingBox (overset: a box
#                        oscillating through a background mesh, laminar,
#                        10 steps of 2 ms), cellTypes, rhoUf and dpdt too
#   movingBoxKEpsilon    the same with the tutorial's kEpsilon switched on
#   movingBoxKOmegaSST   the same with kOmegaSST (wall distance interpolated)
#   movingBoxRealizableKE  the same with realizableKE
#   TJunctionHeat        rhoPimpleFoam TJunction: outletMappedUniformInletHeatAddition
#                        inlet temperature (40 steps; control: Q x 1.001)
#   hotRoomWallHeatTransfer  hotRoomCompressible with a wallHeatTransfer
#                        ceiling (control: alphaWall x 1.001)
#   hotRoomLumpedMass    hotRoomCompressible with a lumpedMassWallTemperature
#                        ceiling (control: mass x 1.001)
# The radiation cases also compare the wall heat flux qr on every wall.
#
# Must-fail controls: each comparison is repeated with nu (mu for the
# compressible solvers, the absorption coefficient for the radiation cases)
# changed by 0.1% in the VelaCFD copy, and that comparison must FAIL. Determinism gates run hotRoomSimple and
# hotRoomCompressible twice with binary output and require identical bytes;
# their controls change nu (mu) by one unit in the last place and require
# different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/heatTransfer/openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v buoyantBoussinesqSimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (buoyantBoussinesqSimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
PERTURB="$HERE/../solvers/perturb_nu.py"
PATCHCMP="$HERE/../functionObjects/compare_patch_values.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/heatTransfer/buoyantBoussinesqSimpleFoam/hotRoom" ]; then TUT=$d/heatTransfer; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v buoyantBoussinesqSimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
# tutorial dst endTime writeInterval (time steps) [blockMesh cells]
tutorialCase() {
    local c=$2
    rm -rf "$c"
    cp -r "$TUT/$1" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    if [ -n "${5:-}" ]; then
        sed -i -E "s/hex \(([0-9 ]+)\) \([0-9 ]+\)/hex (\1) ($5)/" "$c/system/blockMeshDict"
    fi
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
    [ -d "$c/0" ] || cp -r "$c/0.orig" "$c/0"
    if [ -f "$c/system/setFieldsDict" ] && { [ -f "$c/0/T.orig" ] || [ -d "$c/0.orig" ]; }; then
        [ -f "$c/0/T.orig" ] && cp "$c/0/T.orig" "$c/0/T"
        (cd "$c" && setFields > log.setFields 2>&1) || { echo "$c: setFields failed"; exit 1; }
    fi
    # Function objects need the digest shim of Ubuntu's v1912 package and
    # are validated elsewhere.
    foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$4" "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry purgeWrite -set 0 "$c/system/controlDict"
    for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
}

# Refines the cells in a box around the heater 2:1 in x and z (refineMesh):
# the faces stay axis-aligned, but the cell-centre vectors across the
# refinement interface are not normal to them (up to 25 degrees), and the
# laplacian and snGrad schemes become `corrected`. The faces must stay
# axis-aligned: on tilted faces the Debian v1912 build's aliased
# reconstruct (see docs/solvers.md) changes U in every other cell.
# tutorial dst endTime writeInterval [blockMesh cells]
refinedCase() {
    tutorialCase "$1" "$2" "$3" "$4" "${5:-}"
    local c=$2
    cat > "$c/system/topoSetDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( { name refineCells; type cellSet; action new; source boxToCell; sourceInfo { box (3 -1 3) (7 3.1 7.2); } } );
EOF2
    cat > "$c/system/refineMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }
set refineCells;
coordinateSystem global;
globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }
directions (tan1 tan2 normal);
useHexTopology no;
geometricCut no;
writeMesh no;
EOF2
    (cd "$c" && topoSet > log.topoSet 2>&1 && refineMesh -overwrite > log.refineMesh 2>&1) ||
        { echo "$c: refineMesh failed"; exit 1; }
    rm -rf "$c/0" "$c/constant/polyMesh/sets"
    cp -r "$c/0.orig" "$c/0" 2>/dev/null || cp -r "$TUT/$1/0" "$c/0"
    [ -f "$c/0/T.orig" ] && cp "$c/0/T.orig" "$c/0/T"
    (cd "$c" && setFields > log.setFields 2>&1) || { echo "$c: setFields failed"; exit 1; }
    fd -entry laplacianSchemes/default -set "Gauss linear corrected" "$c/system/fvSchemes"
    fd -entry snGradSchemes/default -set corrected "$c/system/fvSchemes"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A fieldList=() app=() tol=() warm=() perturb=() qrPatches=() baffleControl=() regionFields=()\
    sourceControl=() sedControl=() alias=()
turbFields="U p_rgh p T phi alphat nut k epsilon"

c="$WORK/hotRoomSimple"
tutorialCase buoyantBoussinesqSimpleFoam/hotRoom "$c" 20 20
cases+=("hotRoomSimple 20")
app[hotRoomSimple]=buoyantBoussinesqSimpleFoam
fieldList[hotRoomSimple]=$turbFields

c="$WORK/hotRoomPimple"
tutorialCase buoyantBoussinesqPimpleFoam/hotRoom "$c" 40 20
# Every solve of this PISO case is a final one: the non-final relTol
# (set to 0 above) is never read, by OpenFOAM either.
fd -entry 'solvers/"(U|T|k|epsilon|R)"/relTol' -remove "$c/system/fvSolution"
cases+=("hotRoomPimple 40")
app[hotRoomPimple]=buoyantBoussinesqPimpleFoam
fieldList[hotRoomPimple]=$turbFields

c="$WORK/hotRoomPimpleOuter"
tutorialCase buoyantBoussinesqPimpleFoam/hotRoom "$c" 20 10
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry relaxationFactors -set '{ fields { p_rgh 0.7; p_rghFinal 1; } equations { "(U|T|k|epsilon)" 0.7; ".*Final" 1; } }' \
    "$c/system/fvSolution"
cases+=("hotRoomPimpleOuter 20")
app[hotRoomPimpleOuter]=buoyantBoussinesqPimpleFoam
fieldList[hotRoomPimpleOuter]=$turbFields

# Non-orthogonal meshes: constrainPressure only sets the fixedFluxPressure
# gradient, and the walls' stale p_rgh values (from the previous solve)
# enter grad(p_rgh) in the laplacian's non-orthogonal correction.
c="$WORK/hotRoomPimpleRefined"
refinedCase buoyantBoussinesqPimpleFoam/hotRoom "$c" 40 20
fd -entry 'solvers/"(U|T|k|epsilon|R)"/relTol' -remove "$c/system/fvSolution"
cases+=("hotRoomPimpleRefined 40")
app[hotRoomPimpleRefined]=buoyantBoussinesqPimpleFoam
fieldList[hotRoomPimpleRefined]=$turbFields

c="$WORK/BenardCells"
tutorialCase buoyantBoussinesqPimpleFoam/BenardCells "$c" 40 40
cases+=("BenardCells 40")
app[BenardCells]=buoyantBoussinesqPimpleFoam
fieldList[BenardCells]="U p_rgh p T phi"

# The snappyHexMesh tutorial: the Debian v1912 build's reconstruct aliasing
# (tensor & vector) gives U ~75 m/s in the polyhedral cells after the first
# iteration and OpenFOAM diverges within 10; Vela reproduces the defect
# (VELA_EMULATE_V1912_ALIASING=tensor) for 3 iterations. Without it Vela
# runs the case normally.
c="$WORK/iglooWithFridges"
tutorialCase buoyantBoussinesqSimpleFoam/iglooWithFridges "$c" 3 3
(cd "$c" && snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) || { echo "$c: snappyHexMesh failed"; exit 1; }
cases+=("iglooWithFridges 3")
app[iglooWithFridges]=buoyantBoussinesqSimpleFoam
fieldList[iglooWithFridges]=$turbFields
alias[iglooWithFridges]=tensor

c="$WORK/buoyantCavity"
tutorialCase buoyantSimpleFoam/buoyantCavity "$c" 25 1 "10 40 4"
sed -i 's/nutUWallFunction/nutkWallFunction/' "$c/0/nut"
cases+=("buoyantCavity 25")
app[buoyantCavity]=buoyantSimpleFoam
fieldList[buoyantCavity]="U p_rgh p T phi alphat nut k omega"
warm[buoyantCavity]=20

c="$WORK/hotRoomCompressible"
tutorialCase buoyantPimpleFoam/hotRoom "$c" 20 5 "10 5 10"
fd -entry boundaryField/ceiling -set "{ type fixedValue; value uniform 300; }" "$c/0/T"
cases+=("hotRoomCompressible 20")
app[hotRoomCompressible]=buoyantPimpleFoam
fieldList[hotRoomCompressible]="U p_rgh p T phi alphat nut k epsilon"

c="$WORK/hotRoomCompressibleOuter"
cp -r "$WORK/hotRoomCompressible" "$c"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry relaxationFactors -set \
    '{ fields { p_rgh 0.7; p_rghFinal 1; } equations { "(U|h|k|epsilon)" 0.7; ".*Final" 1; } }' \
    "$c/system/fvSolution"
cases+=("hotRoomCompressibleOuter 20")
app[hotRoomCompressibleOuter]=buoyantPimpleFoam
fieldList[hotRoomCompressibleOuter]=${fieldList[hotRoomCompressible]}

# Crank-Nicolson (ocCoeff 0.9): ddt(p_rgh) keeps its own ddt0, apart from
# dpdt's ddt0(p).
c="$WORK/hotRoomCompressibleCN"
cp -r "$WORK/hotRoomCompressible" "$c"
fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$c/system/fvSchemes"
cases+=("hotRoomCompressibleCN 20")
app[hotRoomCompressibleCN]=buoyantPimpleFoam
fieldList[hotRoomCompressibleCN]=${fieldList[hotRoomCompressible]}

# buoyantKEpsilon (compressible library): the same hotRoom with the buoyancy
# sources of k and epsilon from g & grad(rho).
c="$WORK/hotRoomBuoyantKEpsilon"
cp -r "$WORK/hotRoomCompressible" "$c"
fd -entry RAS/RASModel -set buoyantKEpsilon "$c/constant/turbulenceProperties"
cases+=("hotRoomBuoyantKEpsilon 20")
app[hotRoomBuoyantKEpsilon]=buoyantPimpleFoam
fieldList[hotRoomBuoyantKEpsilon]=${fieldList[hotRoomCompressible]}

# Equations of state without a gas law: hotRoomCompressible with Boussinesq
# (rho = rho0 (1 - beta (T - T0)), sutherland transport, janaf thermo) and
# with adiabaticPerfectFluid (rho = rho0 ((p + B)/(p0 + B))^(1/gamma), a
# water-like liquid, const/eConst with internal energy).
c="$WORK/hotRoomBoussinesqEoS"
cp -r "$WORK/hotRoomCompressible" "$c"
P="$c/constant/thermophysicalProperties"
fd -entry thermoType/equationOfState -set Boussinesq "$P"
fd -entry thermoType/transport -set sutherland "$P"
fd -entry thermoType/thermo -set janaf "$P"
fd -entry mixture/equationOfState -add "{ rho0 1.16; T0 300; beta 3.3e-3; }" "$P"
fd -entry mixture/transport -set "{ As 1.4792e-06; Ts 116; }" "$P"
fd -entry mixture/thermodynamics -set "{ Tlow 200; Thigh 3500; Tcommon 1000;
    highCpCoeffs (3.0879 0.0012459 -4.2372e-07 6.7477e-11 -3.9708e-15 -995.26 5.9597);
    lowCpCoeffs (3.5684 -0.00067873 1.5537e-06 -3.2994e-12 -4.6639e-13 -1062.35 3.7158); }" "$P"
cases+=("hotRoomBoussinesqEoS 20")
app[hotRoomBoussinesqEoS]=buoyantPimpleFoam
fieldList[hotRoomBoussinesqEoS]=${fieldList[hotRoomCompressible]}

# Before Vela kept the stale values, this case differed by 6e-3 in U.
c="$WORK/hotRoomCompressibleRefined"
refinedCase buoyantPimpleFoam/hotRoom "$c" 20 5 "10 5 10"
fd -entry boundaryField/ceiling -set "{ type fixedValue; value uniform 300; }" "$c/0/T"
cases+=("hotRoomCompressibleRefined 20")
app[hotRoomCompressibleRefined]=buoyantPimpleFoam
fieldList[hotRoomCompressibleRefined]=${fieldList[hotRoomCompressible]}

c="$WORK/hotRadiationRoom"
tutorialCase buoyantSimpleFoam/hotRadiationRoom "$c" 3 1
cases+=("hotRadiationRoom 3")
app[hotRadiationRoom]=buoyantSimpleFoam
fieldList[hotRadiationRoom]="U p_rgh p T phi alphat nut k epsilon G"
qrPatches[hotRadiationRoom]="floor ceiling fixedWalls box"

c="$WORK/radiationRoom"
cp -r "$WORK/hotRoomCompressible" "$c"
rm -rf "$c"/[1-9]* "$c"/log.*
fd -entry endTime -set 6 "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
for k in G GFinal; do
    fd -entry "solvers/$k" -add "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
done
cat > "$c/constant/radiationProperties" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object radiationProperties; }
radiation on;
radiationModel P1;
solverFreq 2;
absorptionEmissionModel constantAbsorptionEmission;
constantAbsorptionEmissionCoeffs
{
    absorptivity absorptivity [0 -1 0 0 0 0 0] 0.5;
    emissivity emissivity [0 -1 0 0 0 0 0] 0.5;
    E E [1 -1 -3 0 0 0 0] 100;
}
scatterModel none;
sootModel none;
EOF
# (written with cat: foamDictionary rewrites ".*" keys badly)
cat > "$c/constant/boundaryRadiationProperties" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object boundaryRadiationProperties; }
".*" { type lookup; emissivity 0.5; absorptivity 0.5; }
EOF
cat > "$c/0/G" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object G; }
dimensions [1 0 -3 0 0 0 0];
internalField uniform 0;
boundaryField
{
    ".*" { type MarshakRadiation; value uniform 0; }
    ceiling { type MarshakRadiationFixedTemperature; Trad uniform 350; value uniform 0; }
}
EOF
cases+=("radiationRoom 6")
app[radiationRoom]=buoyantPimpleFoam
fieldList[radiationRoom]="U p_rgh p T phi alphat nut k epsilon G"
qrPatches[radiationRoom]="floor ceiling fixedWalls"

# fvDOM radiation (discrete ordinates). The rays' GAMG solver is tightened
# like the others; a few rays are compared besides G and qr.
c="$WORK/hotRadiationRoomFvDOM"
tutorialCase buoyantSimpleFoam/hotRadiationRoomFvDOM "$c" 3 1 "3 3 3"
fd -entry solverFreq -set 1 "$c/constant/radiationProperties"
cases+=("hotRadiationRoomFvDOM 3")
app[hotRadiationRoomFvDOM]=buoyantSimpleFoam
domFields="G ILambda_0_0 ILambda_17_0 ILambda_42_0 ILambda_59_0"
fieldList[hotRadiationRoomFvDOM]="U p_rgh p T phi alphat nut k epsilon $domFields"
qrPatches[hotRadiationRoomFvDOM]="floor ceiling fixedWalls box"

c="$WORK/radiationRoomFvDOM"
cp -r "$WORK/hotRadiationRoomFvDOM" "$c"
rm -rf "$c"/[1-9]* "$c"/log.*
fd -entry endTime -set 4 "$c/system/controlDict"
cat > "$c/constant/radiationProperties" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object radiationProperties; }
radiation on;
radiationModel fvDOM;
fvDOMCoeffs { nPhi 2; nTheta 4; tolerance 1e-3; maxIter 3; }
solverFreq 2;
absorptionEmissionModel constantAbsorptionEmission;
constantAbsorptionEmissionCoeffs
{
    absorptivity absorptivity [0 -1 0 0 0 0 0] 0.5;
    emissivity emissivity [0 -1 0 0 0 0 0] 0.3;
    E E [1 -1 -3 0 0 0 0] 200;
}
scatterModel none;
sootModel none;
EOF
cat > "$c/constant/boundaryRadiationProperties" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object boundaryRadiationProperties; }
".*" { type lookup; emissivity 0.6; absorptivity 0.6; transmissivity 0; }
box { type lookup; emissivity 0.9; absorptivity 0.9; transmissivity 0; }
EOF
cases+=("radiationRoomFvDOM 4")
app[radiationRoomFvDOM]=buoyantSimpleFoam
fieldList[radiationRoomFvDOM]="U p_rgh p T phi alphat nut k epsilon G ILambda_0_0 ILambda_11_0 ILambda_20_0 ILambda_31_0"
qrPatches[radiationRoomFvDOM]="floor ceiling fixedWalls box"

c="$WORK/thermocoupleFvDOM"
tutorialCase buoyantPimpleFoam/thermocoupleTestCase "$c" 0.6 2 "6 6 6"
fd -entry solverFreq -set 2 "$c/constant/radiationProperties"
cases+=("thermocoupleFvDOM 0.6")
app[thermocoupleFvDOM]=buoyantPimpleFoam
fieldList[thermocoupleFvDOM]="U p_rgh p T phi $domFields"
qrPatches[thermocoupleFvDOM]="walls"
warm[thermocoupleFvDOM]=0.2

c="$WORK/thermocouple2DFvDOM"
tutorialCase buoyantPimpleFoam/thermocoupleTestCase "$c" 0.4 2 "8 8 1"
python3 - "$c" <<'EOF'
import glob, sys
c = sys.argv[1]
p = c + "/system/blockMeshDict"
t = open(p).read()
faces = "            (0 3 2 1)\n            (4 5 6 7)\n"
assert faces in t
t = t.replace(faces, "").replace("    }\n);\n", "    }\n    frontBack { type empty; faces ( (0 3 2 1) (4 5 6 7) ); }\n);\n", 1)
open(p, "w").write(t)
for f in glob.glob(c + "/0/*"):
    t = open(f).read()
    i = t.index("{", t.index("boundaryField"))
    open(f, "w").write(t[: i + 1] + "\n    frontBack { type empty; }\n" + t[i + 1 :])
EOF
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
fd -entry solverFreq -set 2 "$c/constant/radiationProperties"
cases+=("thermocouple2DFvDOM 0.4")
app[thermocouple2DFvDOM]=buoyantPimpleFoam
fieldList[thermocouple2DFvDOM]="U p_rgh p T phi G ILambda_0_0 ILambda_5_0 ILambda_11_0"
qrPatches[thermocouple2DFvDOM]="walls"

# 1D thermal baffle: buoyantSimpleFoam circuitBoardCooling with its
# thermalBaffle1D (thickness 5 mm, kappa 1, qs = 100 W/m2), made by
# createBaffles; the tutorial's 3D baffle (a thermalBaffle region model) is
# left out. The control scales the baffle's conductivity.
c="$WORK/circuitBoardBaffle1D"
tutorialCase buoyantSimpleFoam/circuitBoardCooling "$c" 20 10
python3 - "$c/system/createBafflesDict" <<'PYEOF'
import sys
p = sys.argv[1]
t = open(p).read()
i = t.index('#include "./0/include/baffle3DSetup"')
j = t.index("// ****", t.index("baffleFacesThermoBaffle3D"))
open(p, "w").write(t[:i] + "\n}\n" + t[j:])
PYEOF
(cd "$c" && createBaffles -overwrite > log.createBaffles 2>&1) || { echo "$c: createBaffles failed"; exit 1; }
rm -rf "$c/0/baffle3DRegion"
fd -entry SIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry SIMPLE/pRefValue -remove "$c/system/fvSolution"
cases+=("circuitBoardBaffle1D 20")
app[circuitBoardBaffle1D]=buoyantSimpleFoam
fieldList[circuitBoardBaffle1D]="U p_rgh p T phi alphat nut k epsilon"
baffleControl[circuitBoardBaffle1D]=1

# The same baffle with a power-law solid (exponentialSolidTransport).
c="$WORK/circuitBoardBaffle1DPower"
tutorialCase buoyantSimpleFoam/circuitBoardCooling "$c" 20 10
python3 - "$c/system/createBafflesDict" "$c/0/include/1DBaffle" <<'PYEOF'
import sys
p = sys.argv[1]
t = open(p).read()
i = t.index('#include "./0/include/baffle3DSetup"')
j = t.index("// ****", t.index("baffleFacesThermoBaffle3D"))
open(p, "w").write(t[:i] + "\n}\n" + t[j:])
d = sys.argv[2]
p = d + "/1DTemperatureMasterBafflePatches"
t = open(p).read()
open(p, "w").write(t.replace("hConstSolidThermoPhysics", "hPowerSolidThermoPhysics"))
p = d + "/1DbaffleSolidThermo"
t = open(p).read()
t = t.replace("kappa           1;", "kappa0 1;\n    n0 4;\n    Tref 280;")
t = t.replace("Cp              10;", "C0 10;\n    n0 0.5;\n    Tref 300;")
open(p, "w").write(t)
PYEOF
grep -q "kappa0 1;" "$c/0/include/1DBaffle/1DbaffleSolidThermo" || { echo "$c: solid not edited"; exit 1; }
(cd "$c" && createBaffles -overwrite > log.createBaffles 2>&1) || { echo "$c: createBaffles failed"; exit 1; }
# v1912's hPowerThermo writes no thermodynamics sub-dictionary, so the
# field createBaffles writes cannot be read back: put it back (the master
# side's solid serves both sides).
fd -entry "boundaryField.baffleFacesThermoBaffle1D_master.thermodynamics" \
    -set "{ Hf 0; C0 10; n0 0.5; Tref 300; }" "$c/0/T"
rm -rf "$c/0/baffle3DRegion"
fd -entry SIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry SIMPLE/pRefValue -remove "$c/system/fvSolution"
cases+=("circuitBoardBaffle1DPower 20")
app[circuitBoardBaffle1DPower]=buoyantSimpleFoam
fieldList[circuitBoardBaffle1DPower]="U p_rgh p T phi alphat nut k epsilon"
sedControl[circuitBoardBaffle1DPower]="0/T 0,/n0 +4;/s//n0 4.004;/"

# The whole tutorial: the 1D baffle and the 3D baffle (a thermalBaffle
# region model, 50 layers of a 20 mm sheet with a heat source Q, solved
# with the fluid's energy equation). Its outlet sees backflow on one face
# from the second iteration. The region's T is compared as well; the
# control scales the region's heat source.
c="$WORK/circuitBoardCooling"
tutorialCase buoyantSimpleFoam/circuitBoardCooling "$c" 10 10
(cd "$c" && createBaffles -overwrite > log.createBaffles 2>&1) || { echo "$c: createBaffles failed"; exit 1; }
fd -entry SIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry SIMPLE/pRefValue -remove "$c/system/fvSolution"
fd -entry solvers/h/tolerance -set 1e-14 "$c/system/baffle3DRegion/fvSolution"
fd -entry solvers/h/relTol -set 0 "$c/system/baffle3DRegion/fvSolution"
cases+=("circuitBoardCooling 10")
app[circuitBoardCooling]=buoyantSimpleFoam
fieldList[circuitBoardCooling]="U p_rgh p T phi alphat nut k epsilon"
regionFields[circuitBoardCooling]="baffle3DRegion T"
sourceControl[circuitBoardCooling]=baffle3DRegion/Q
tol[circuitBoardCooling]=1e-6

# overBuoyantPimpleDyMFoam movingBox: a box mesh oscillating through a
# background mesh, coupled by overset interpolation (inverseDistance stencil
# recomputed every step), laminar compressible air with gravity, rhoEqn
# solved with the overset rows, cellMask/faceMask flux masking, rhoUf
# blending on newly uncovered faces, dpdt with the mesh flux (written, as
# OpenFOAM does on a dynamic mesh). Ten fixed time steps (Courant number
# up to 0.45; a fixed step keeps the must-fail control's time names); the
# old levels of rho and p_rgh are NOT interpolated (OpenFOAM's hash order).
c="$WORK/movingBox"
rm -rf "$c" && cp -r "$TUT/overBuoyantPimpleDyMFoam/movingBox" "$c" && chmod -R u+w "$c" && rm -rf "$c"/log.*
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 && topoSet > log.topoSet.box 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "movingBox: mesh preparation failed"; exit 1; }
fd -entry libs -remove "$c/system/controlDict"  # OpenFOAM libraries (-strict reports them)
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry deltaT -set 0.002 "$c/system/controlDict"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
    fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
done
cases+=("movingBox 0.02")
app[movingBox]=overBuoyantPimpleDyMFoam
fieldList[movingBox]="U p_rgh p T phi rhoUf dpdt cellTypes"
perturb[movingBox]="$HERE/../compressible/perturb_mu.py"

# The same with the tutorial's kEpsilon model switched on (its 0/k,
# epsilon, nut and alphat files): k, epsilon, nut and alphat are
# interpolated with their old levels and the wall functions act on the
# moving box.
c="$WORK/movingBoxKEpsilon"
rm -rf "$c" && cp -r "$WORK/movingBox" "$c"
fd -entry simulationType -set RAS "$c/constant/turbulenceProperties"
cases+=("movingBoxKEpsilon 0.02")
app[movingBoxKEpsilon]=overBuoyantPimpleDyMFoam
fieldList[movingBoxKEpsilon]="U p_rgh p T phi rhoUf dpdt k epsilon nut alphat cellTypes"
perturb[movingBoxKEpsilon]="$HERE/../compressible/perturb_mu.py"
tol[movingBoxKEpsilon]=1e-6
# kOmegaSST: an omega file from the tutorial's epsilon, meshWave wall
# distance (OpenFOAM interpolates y in the interpolated cells after each
# motion, as any registered field).
c="$WORK/movingBoxKOmegaSST"
rm -rf "$c" && cp -r "$WORK/movingBoxKEpsilon" "$c"
fd -entry RAS/RASModel -set kOmegaSST "$c/constant/turbulenceProperties"
sed -e 's/\[0 2 -3 0 0 0 0\]/[0 0 -1 0 0 0 0]/; s/epsilonWallFunction/omegaWallFunction/; s/uniform 0.1/uniform 1/g' \
    -e 's/object *epsilon;/object omega;/' "$c/0/epsilon" > "$c/0/omega"
rm -f "$c/0/epsilon"
fd -entry "divSchemes/div(phi,omega)" -add "Gauss limitedLinear 1" "$c/system/fvSchemes"
fd -entry wallDist -add "{ method meshWave; }" "$c/system/fvSchemes"
sed -i 's/"(U|k|epsilon)"/"(U|k|epsilon|omega)"/; s/"(U|k|epsilon)Final"/"(U|k|epsilon|omega)Final"/' "$c/system/fvSolution"
grep -q '"(U|k|epsilon|omega)Final"' "$c/system/fvSolution" || { echo "movingBoxKOmegaSST: solver edit failed"; exit 1; }
cases+=("movingBoxKOmegaSST 0.02")
app[movingBoxKOmegaSST]=overBuoyantPimpleDyMFoam
fieldList[movingBoxKOmegaSST]="U p_rgh p T phi rhoUf dpdt k omega nut alphat cellTypes"
perturb[movingBoxKOmegaSST]="$HERE/../compressible/perturb_mu.py"
tol[movingBoxKOmegaSST]=1e-6
c="$WORK/movingBoxRealizableKE"
rm -rf "$c" && cp -r "$WORK/movingBoxKEpsilon" "$c"
fd -entry RAS/RASModel -set realizableKE "$c/constant/turbulenceProperties"
cases+=("movingBoxRealizableKE 0.02")
app[movingBoxRealizableKE]=overBuoyantPimpleDyMFoam
fieldList[movingBoxRealizableKE]="U p_rgh p T phi rhoUf dpdt k epsilon nut alphat cellTypes"
perturb[movingBoxRealizableKE]="$HERE/../compressible/perturb_mu.py"
tol[movingBoxRealizableKE]=1e-6
# rhoPimpleFoam/RAS/TJunction: outletMappedUniformInletHeatAddition at the
# inlet (outlet1's flux-weighted T plus Q/(phi Cp), clipped to [300, 500]),
# 40 fixed steps of 0.25 ms (Courant < 1). Upwind for h, k and epsilon: limitedLinear on the
# nearly uniform fields amplifies round-off differences of the summation
# order (as in the fvOptions gate).
c="$WORK/TJunctionHeat"
rm -rf "$c" && cp -r "$(dirname "$TUT")/compressible/rhoPimpleFoam/RAS/TJunction" "$c" && chmod -R u+w "$c"
rm -rf "$c"/log.*
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "TJunctionHeat: blockMesh failed"; exit 1; }
foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
for e in "adjustTimeStep no" "endTime 0.01" "deltaT 0.00025" "writeControl timeStep" "writeInterval 40" \
    "writePrecision 15" "runTimeModifiable false"; do
    fd -entry "${e%% *}" -set "${e#* }" "$c/system/controlDict"
done
for k in h k epsilon; do fd -entry "divSchemes/div(phi,$k)" -set "Gauss upwind" "$c/system/fvSchemes"; done
# OpenFOAM v1912 reads "active", not the tutorial's "enabled" (same default).
sed -i 's/enabled  *true;/active          true;/' "$c/constant/fvOptions"
cat > "$c/system/fvSolution" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers {
 "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
 "(rho|rhoFinal)" { solver diagonal; }
 "(U|k|epsilon|h)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; transonic no; nOuterCorrectors 1; nCorrectors 5; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF
cases+=("TJunctionHeat 0.01")
app[TJunctionHeat]=rhoPimpleFoam
fieldList[TJunctionHeat]="U p T rho phi k epsilon nut alphat"
tol[TJunctionHeat]=1e-6
sedControl[TJunctionHeat]="0/T s/Q  *5;/Q 5.005;/"

# wallHeatTransfer: hotRoom's ceiling exchanges heat with 280 K air through
# alphaWall 5 (kappaEff = Cp (alpha + alphat) of the turbulent wall). The
# value entry is needed: without it OpenFOAM evaluates the condition while
# the thermo is built, before the turbulence model exists, and aborts.
c="$WORK/hotRoomWallHeatTransfer"
cp -r "$WORK/hotRoomCompressible" "$c"
fd -entry boundaryField/ceiling -set "{ type wallHeatTransfer; Tinf uniform 280; alphaWall uniform 5; value uniform 300; }" "$c/0/T"
cases+=("hotRoomWallHeatTransfer 20")
app[hotRoomWallHeatTransfer]=buoyantPimpleFoam
fieldList[hotRoomWallHeatTransfer]=${fieldList[hotRoomCompressible]}
tol[hotRoomWallHeatTransfer]=1e-6
sedControl[hotRoomWallHeatTransfer]="0/T s/(alphaWall +uniform +)5;/\\15.005;/"

# lumpedMassWallTemperature outside a multi-region case (the tutorial's
# hotRoom ceiling) with a light wall (mass 0.5 kg, Cp 4100), so that its
# temperature moves within 20 steps; updated once per step at the first
# energy equation.
c="$WORK/hotRoomLumpedMass"
cp -r "$WORK/hotRoomCompressible" "$c"
fd -entry boundaryField/ceiling -set "{ type lumpedMassWallTemperature; kappaMethod fluidThermo; kappa none; mass 0.5; Cp 4100; value uniform 300; }" "$c/0/T"
cases+=("hotRoomLumpedMass 20")
app[hotRoomLumpedMass]=buoyantPimpleFoam
fieldList[hotRoomLumpedMass]=${fieldList[hotRoomCompressible]}
tol[hotRoomLumpedMass]=1e-6
sedControl[hotRoomLumpedMass]="0/T s/(mass +)0.5;/\\10.5005;/"

for n in buoyantCavity hotRoomCompressible hotRoomCompressibleCN hotRoomCompressibleOuter hotRoomCompressibleRefined hotRoomBuoyantKEpsilon hotRoomBoussinesqEoS hotRadiationRoom radiationRoom \
    hotRadiationRoomFvDOM radiationRoomFvDOM thermocoupleFvDOM thermocouple2DFvDOM; do
    tol[$n]=1e-6
    perturb[$n]="$HERE/../compressible/perturb_mu.py"
done
# The radiation controls scale the absorption coefficient instead.
perturbAbsorptivity() {  # case-dir factor
    local f="$1/constant/radiationProperties" a
    a=$(sed -n -E "s/.*absorptivity +absorptivity +\[[^]]*\] +([0-9.eE+-]+);.*/\1/p" "$f")
    [ -n "$a" ] || { echo "$1: absorptivity not found"; exit 1; }
    a=$(python3 -c "print($a * $2)")
    sed -i -E "s/(absorptivity +absorptivity +\[[^]]*\] +)([0-9.eE+-]+)/\1$a/" "$f"
    grep -q "absorptivity .* $a;" "$f" || { echo "$1: absorptivity not scaled"; exit 1; }
}

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    VELA_EMULATE_V1912_ALIASING=${alias[${name:-}]:-} "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    a=${app[$name]}
    fields=${fieldList[$name]}
    tl=${tol[$name]:-1e-7}
    pt=${perturb[$name]:-$PERTURB}
    rm -rf "$v" "${v}_control"
    # Warm start: OpenFOAM runs to warm[name], and both codes continue
    # from there.
    if [ -n "${warm[$name]:-}" ]; then
        w=${warm[$name]}
        rm -rf "$c"/[1-9]*
        fd -entry endTime -set "$w" "$c/system/controlDict"
        fd -entry writeControl -set runTime "$c/system/controlDict"
        fd -entry writeInterval -set "$w" "$c/system/controlDict"
        (cd "$c" && $a > "log.warm" 2>&1) || { echo "$name: $a (warm start) failed"; tail "$c/log.warm"; exit 1; }
        fd -entry startFrom -set latestTime "$c/system/controlDict"
        fd -entry endTime -set "$t" "$c/system/controlDict"
        fd -entry writeControl -set timeStep "$c/system/controlDict"
        fd -entry writeInterval -set 1 "$c/system/controlDict"
    fi
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $a > "log.$a" 2>&1) || { echo "$name: $a failed"; tail "$c/log.$a"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($a)" "$v/log.vela" || { echo "$name: vela did not run $a"; fail=1; }
    echo "== $name ($a, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tl" $fields || fail=1
    if [ -n "${qrPatches[$name]:-}" ]; then
        # The radiative wall heat flux (G's boundary gradient).
        python3 "$PATCHCMP" "$v/$t" "$c/$t" "$tl" qr ${qrPatches[$name]} || fail=1
    fi
    if [ -n "${regionFields[$name]:-}" ]; then
        read -r rg rfields <<<"${regionFields[$name]}"
        echo "  region $rg:"
        python3 "$COMPARE" "$v/$t/$rg" "$c/$t/$rg" "$tl" $rfields || fail=1
    fi
    # Must-fail control: nu (mu) x 1.001; absorptivity x 1.001 with radiation.
    if [ -n "${qrPatches[$name]:-}" ]; then
        perturbAbsorptivity "${v}_control" 1.001
    elif [ -n "${sourceControl[$name]:-}" ]; then
        # A region's volumetric heat source: Q = 17000 W/m3 x 1.001.
        q="${v}_control/0/${sourceControl[$name]}"
        sed -i -E 's/^(internalField +uniform +)17000;/\117017;/' "$q"
        grep -q "^internalField *uniform 17017;" "$q" || { echo "$name: heat source not scaled"; exit 1; }
    elif [ -n "${sedControl[$name]:-}" ]; then
        # A boundary-condition parameter changed by 0.1%: "<file> <sed expression>".
        read -r sf se <<<"${sedControl[$name]}"
        sed -i -E "$se" "${v}_control/$sf"
        cmp -s "${v}_control/$sf" "$c/$sf" && { echo "$name: control edit did not apply: $se"; exit 1; }
    elif [ -n "${baffleControl[$name]:-}" ]; then
        # The baffle's conductivity (kappa of its transport sub-dictionary).
        sed -i -E '0,/^( +kappa +)1;/s//\11.001;/' "${v}_control/0/T"
        grep -q "kappa *1.001;" "${v}_control/0/T" || { echo "$name: baffle kappa not scaled"; exit 1; }
    else
        python3 "$pt" "${v}_control" 1.001 > /dev/null
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tl" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see nu x 1.001"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# hotRadiationRoomFvDOMEntries: the rays' written entries per patch, as
# OpenFOAM writes them, in a run started from 0 (greyDiffusiveRadiation's
# mixed coefficients: OpenFOAM v2412 and later restart the wall intensities
# at zero without them; v1912's restart recomputes them first).
if [ -z "${VELA_CASES:-}" ] || [[ hotRadiationRoomFvDOM =~ $VELA_CASES ]]; then
    echo "== hotRadiationRoomFvDOMEntries"
    python3 - "$WORK/hotRadiationRoomFvDOM_vela/3/ILambda_0_0" "$WORK/hotRadiationRoomFvDOM/3/ILambda_0_0" <<'EOF' || fail=1
import re, sys
def keys(path):
    s = open(path).read()
    s = s[s.index("boundaryField"):]
    s = s[s.index("{") + 1:]
    out = {}
    for m in re.finditer(r"(\w+)\s*\{([^{}]*)\}", s):
        out[m.group(1)] = {l.split()[0] for l in m.group(2).split(";") if l.strip()}
    return out
v, o = keys(sys.argv[1]), keys(sys.argv[2])
bad = {p: sorted(o[p] - v.get(p, set())) for p in o if o[p] - v.get(p, set())}
if bad:
    print("  ILambda_0_0: entries OpenFOAM writes and VelaCFD does not:", bad)
    sys.exit(1)
print("  ILambda_0_0: every entry OpenFOAM writes is written")
EOF
fi

# thermocoupleFvDOMFromVela: OpenFOAM continued from a time VelaCFD wrote
# in thermocoupleFvDOM, against OpenFOAM continued from its own files at that
# time (OpenFOAM's restart is not its uninterrupted run). The ray conditions
# (greyDiffusiveRadiation) must carry their mixed coefficients: without
# refValue OpenFOAM restarts the wall intensities at zero.
if [ -z "${VELA_CASES:-}" ] || [[ thermocoupleFvDOMFromVela =~ $VELA_CASES ]]; then
    src="$WORK/thermocoupleFvDOM_vela" o="$WORK/thermocoupleFvDOM" d="$WORK/thermocoupleFvDOMFromVela"
    mid=$(cd "$src" 2>/dev/null && ls -d [0-9]* 2>/dev/null | sort -g | awk '$1 > 0.2 && $1 < 0.6' | sed -n 2p)
    if [ -n "$mid" ] && [ -f "$o/0.6/T" ]; then
        echo "== thermocoupleFvDOMFromVela (OpenFOAM from VelaCFD's $mid)"
        for k in "$d" "${d}_of"; do rm -rf "$k" && mkdir -p "$k"; done
        cp -r "$src/constant" "$src/system" "$src/$mid" "$d/"
        cp -r "$o/constant" "$o/system" "$o/$mid" "${d}_of/"
        for k in "$d" "${d}_of"; do fd -entry startFrom -set latestTime "$k/system/controlDict"; done
        (cd "${d}_of" && buoyantPimpleFoam > log.buoyantPimpleFoam 2>&1) ||
            { echo "  OpenFOAM's own restart failed"; tail -5 "${d}_of/log.buoyantPimpleFoam"; exit 1; }
        if (cd "$d" && buoyantPimpleFoam > log.buoyantPimpleFoam 2>&1); then
            python3 "$COMPARE" "$d/0.6" "${d}_of/0.6" 1e-6 U p_rgh p T $domFields || fail=1
        else
            echo "  OpenFOAM could not continue from VelaCFD's files"; tail -5 "$d/log.buoyantPimpleFoam"; fail=1
        fi
    else
        echo "thermocoupleFvDOMFromVela: needs thermocoupleFvDOM's runs"; fail=1
    fi
fi

# wallHeatFlux with radiation: the function object subtracts the radiative
# flux qr. Ubuntu's v1912 package aborts on any `functions` entry
# (dictionary::digest()), so OpenFOAM runs with a small LD_PRELOAD shim, as
# in tests/functionObjects/openfoam_validation.sh.
if [ -z "${VELA_CASES:-}" ] || [[ hotRadiationRoomWallHeatFlux =~ $VELA_CASES ]]; then
    PRELOAD=""
    if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
        mkdir -p "$WORK/shim"
        printf '%s\n' '#include <string.h>' \
            'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
            > "$WORK/shim/digest.c"
        cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
        PRELOAD="$WORK/shim/libdigest.so"
    fi
    c="$WORK/hotRadiationRoomWallHeatFlux"
    rm -rf "$c" "${c}_vela" "${c}_control" && cp -r "$WORK/hotRadiationRoom" "$c"
    rm -rf "$c"/[1-9]* "$c"/log.* "$c/postProcessing"
    fd -entry endTime -set 2 "$c/system/controlDict"
    printf 'functions { whf { type wallHeatFlux; libs ("libfieldFunctionObjects.so"); writeControl writeTime; } }\n' \
        >> "$c/system/controlDict"
    cp -r "$c" "${c}_vela"
    cp -r "$c" "${c}_control"
    # Control: the flux without the radiative part (qr names no field).
    sed -i 's/type wallHeatFlux;/type wallHeatFlux; qr none;/' "${c}_control/system/controlDict"
    (cd "$c" && LD_PRELOAD="$PRELOAD" buoyantSimpleFoam > log.buoyantSimpleFoam 2>&1) ||
        { echo "hotRadiationRoomWallHeatFlux: buoyantSimpleFoam failed"; tail "$c/log.buoyantSimpleFoam"; exit 1; }
    echo "== hotRadiationRoomWallHeatFlux (wallHeatFlux with qr, t = 2)"
    whfPatches="floor ceiling fixedWalls box"
    if vela "${c}_vela" "${c}_vela/log.vela" && vela "${c}_control" "${c}_control/log.vela"; then
        python3 "$PATCHCMP" "${c}_vela/2" "$c/2" 1e-6 wallHeatFlux $whfPatches || fail=1
        if python3 "$PATCHCMP" "${c}_control/2" "$c/2" 1e-6 wallHeatFlux $whfPatches > "${c}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison without qr"; cat "${c}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "hotRadiationRoomWallHeatFlux: vela failed"; tail "${c}_vela/log.vela" "${c}_control/log.vela"; fail=1
    fi
fi

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gates: the same run twice gives identical bytes (binary
# output); one ULP in nu (mu) gives different bytes.
# determinism <case> <end time> <perturb script> <label>
determinism() {
    local src=$1 end=$2 pt=$3 label=$4 d="$WORK/${1}_determinism" k dfail=0
    for k in 1 2 ulp; do
        rm -rf "$d$k" && cp -r "$WORK/$src" "$d$k"
        rm -rf "$d$k"/[1-9]* "$d$k"/log.buoyant*
        fd -entry startFrom -set startTime "$d$k/system/controlDict"
        fd -entry endTime -set "$end" "$d$k/system/controlDict"
        fd -entry writeControl -set runTime "$d$k/system/controlDict"
        fd -entry writeInterval -set "$end" "$d$k/system/controlDict"
        fd -entry writeFormat -set binary "$d$k/system/controlDict"
    done
    python3 "$pt" "${d}ulp" ulp > /dev/null
    for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
    echo "== determinism ($label, binary output)"
    if [ "$dfail" -ne 0 ]; then fail=1; return; fi
    local files=${fieldList[$src]}
    if cmp -s <(cd "${d}1/$end" && cat $files) <(cd "${d}2/$end" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/$end" && cat $files) <(cd "${d}ulp/$end" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
}
determinism hotRoomSimple 10 "$PERTURB" "hotRoomSimple, 10 iterations"
determinism hotRoomCompressible 20 "$HERE/../compressible/perturb_mu.py" "hotRoomCompressible, 10 steps"

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all buoyant heat-transfer validation gates passed"

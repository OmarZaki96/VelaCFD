#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's steady buoyant heat transfer (the PIMPLE
# loop in SIMPLE mode, steadyState ddt) against stored OpenFOAM 13 results:
#
# room:  `solver fluid` with a Boussinesq hConst gas (OpenFOAM 13's
#        equation-of-state enthalpy p/rho), kEpsilon and
#        alphatJayatillekeWallFunction walls, a hot floor patch, pRefCell,
#        nCorrectors 2 and field (p_rgh) and equation relaxation. A coarse
#        fluid/hotRoomBoussinesqSteady.
# board: foamMultiRun { fluid fluid; baffle3D solid; } steady (a coarse
#        multiRegion/CHT/circuitBoardCooling): a perfect gas channel with
#        kEpsilon, a heated 3-D solid baffle coupled through
#        coupledTemperature and a 1-D thermalBaffle1D<eConstSolidThermoPhysics>
#        baffle pair (mappedWall, qs 100 W/m^2).
# exchanger: foamMultiRun { porous fluid; air fluid; } steady (a coarse
#        multiRegion/CHT/heatExchanger): water (eConst, rPolynomial) in a
#        porous block that overlaps the air cylinder, coupled through
#        interRegionHeatTransfer (constant htc, Av; intersection weights,
#        the master's overlap mask) and interRegionPorosityForce
#        (DarcyForchheimer in a rotated frame); the air has kEpsilon and an
#        MRF rotor with MRFnoSlip blades.
#
# Checked: OpenFOAM 13's steady stage order (all regions' predictors, then
# the pressure correctors, nCorrectors of them), rho = thermo.rho() relaxed
# before the steady corrector, the steady mass correction from the stored
# thermo density, the incompressible pressure reference, K and the pressure
# work in steady runs, the Jayatilleke wall alphat and the 1-D baffle's
# solid kappa.
# 5 iterations each with the tutorials' schemes and tight linear solvers;
# tolerance 1e-8 (temperatures relative to their change from 300 K).
# Must-fail controls: Boussinesq beta 3e-3 -> 3.03e-3 (room), baffle qs
# 100 -> 101 W/m^2 (board), htc 10 -> 10.1 (exchanger).
# Also the residualControl stop of a steady foamMultiRun (OpenFOAM 13
# pimpleMultiRegionControl: every region's fields, solids' e) on the board,
# with the iteration OpenFOAM 13 stops at.
#
# The board and exchanger meshes (blockMesh, createZones,
# extrudeToRegionMesh, createBaffles from the tutorials' dictionaries, mesh
# coarsened) and the board's initial fields are stored with the reference;
# the room's are made by vela.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_steady_heat_transfer_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_steady_heat_transfer_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_steady_heat_transfer_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationSteadyHeatTransfer"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_STEADY_HEAT_TRANSFER_TOL:-1e-8}
END=5
ROOM_NAMES="U p_rgh p T@300 k epsilon alphat"
FLUID_NAMES="U p_rgh T@300 k epsilon alphat"
SOLID_NAMES="T@300"
AIR_NAMES="U p_rgh T@300 k epsilon alphat"
WATER_NAMES="T@350 p_rgh"
MESH="points faces owner neighbour boundary"
FLUID0="U p p_rgh T k epsilon nut alphat"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

controlDict() {  # file solver-lines
    { header dictionary controlDict
      printf '%s\n' "$2"
      cat <<EOF2
startFrom startTime;
startTime 0;
stopAt endTime;
endTime $END;
deltaT 1;
writeControl timeStep;
writeInterval $END;
writeFormat ascii;
writePrecision 17;
timeFormat general;
timePrecision 6;
EOF2
    } > "$1"
}

tightSolvers() {  # p-name other-regex
    cat <<EOF2
solvers
{
    $1 { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    "$2" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
EOF2
}

gas() {  # file eos-entries
    { header dictionary physicalProperties
      cat <<EOF2
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState $2; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight $3; }
    $4
    thermodynamics { Cp $5; hf 0; }
    transport { mu $6; Pr $7; }
}
EOF2
    } > "$1"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '}\n'
    } > "$f"
}

ras() {
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; }\n'
    } > "$1"
}

gravity() {
    { header uniformDimensionedVectorField g
      printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'
    } > "$1"
}

# ---------------------------------------------------------------- room
setUpRoom() {  # dir [beta]
    local c=$1 beta=${2:-3e-03}
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    controlDict "$c/system/controlDict" "solver fluid;"
    { header dictionary blockMeshDict
      cat <<'EOF2'
convertToMeters 1;
vertices ((0 0 0) (10 0 0) (10 5 0) (0 5 0) (0 0 10) (10 0 10) (10 5 10) (0 5 10));
blocks (hex (0 1 2 3 4 5 6 7) (10 5 10) simpleGrading (1 1 1));
boundary
(
    floor { type wall; faces ((1 5 4 0)); }
    ceiling { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (0 3 2 1) (4 5 6 7)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF2'
defaultValues { T 300; }
zones
{
    hotFaces
    {
        type box; zoneType face;
        box (4 -1000 4) (6 1e-5 6);
        values { T 600; }
    }
}
EOF2
    } > "$c/system/setFieldsDict"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,h) bounded Gauss upwind;
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div(phi,K) bounded Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      tightSolvers p_rgh "(U|h|k|epsilon)"
      cat <<'EOF2'
PIMPLE { nCorrectors 2; pRefCell 0; pRefValue 0; }
relaxationFactors
{
    fields { p_rgh 0.7; }
    equations { U 0.2; h 0.6; "(k|epsilon)" 0.7; }
}
EOF2
    } > "$c/system/fvSolution"
    gas "$c/constant/physicalProperties" Boussinesq 28.9 \
        "equationOfState { rho0 1; T0 300; beta $beta; }" 1000 1e-05 0.7
    ras "$c/constant/momentumTransport"
    gravity "$c/constant/g"
    local walls="floor ceiling fixedWalls" w
    local u=() t=() k=() e=() n=() a=() p=() r=()
    for w in $walls; do
        u+=("$w { type noSlip; }")
        k+=("$w { type kqRWallFunction; value uniform 0.1; }")
        e+=("$w { type epsilonWallFunction; value uniform 0.01; }")
        n+=("$w { type nutkWallFunction; value uniform 0; }")
        a+=("$w { type compressible::alphatJayatillekeWallFunction; Prt 0.85; value uniform 0; }")
        p+=("$w { type calculated; value uniform 0; }")
        r+=("$w { type fixedFluxPressure; value uniform 0; }")
    done
    t=("floor { type fixedValue; value uniform 300; }" "ceiling { type fixedValue; value uniform 300; }"
       "fixedWalls { type zeroGradient; }")
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' "${u[@]}"
    field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300' "${t[@]}"
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.1' "${k[@]}"
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 0.01' "${e[@]}"
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' "${n[@]}"
    field "$c/0/alphat" volScalarField '[1 -1 -1 0 0 0 0]' 'uniform 0' "${a[@]}"
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' "${p[@]}"
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' "${r[@]}"
}

# ---------------------------------------------------------------- board
setUpBoard() {  # dir
    local c=$1
    rm -rf "$c"
    for d in 0/fluid 0/baffle3D constant/fluid constant/baffle3D system/fluid system/baffle3D; do
        mkdir -p "$c/$d"
    done
    controlDict "$c/system/controlDict" "regionSolvers { fluid fluid; baffle3D solid; }"
    { header dictionary fvSolution; printf 'PIMPLE { nOuterCorrectors 1; }\n'; } > "$c/system/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss limitedLinear 0.2;
    div(phi,K) bounded Gauss limitedLinear 0.2;
    div(phi,h) bounded Gauss limitedLinear 0.2;
    div(phi,k) bounded Gauss limitedLinear 0.2;
    div(phi,epsilon) bounded Gauss limitedLinear 0.2;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF2
    } > "$c/system/fluid/fvSchemes"
    { header dictionary fvSolution
      tightSolvers p_rgh "(U|h|k|epsilon)"
      cat <<'EOF2'
PIMPLE { momentumPredictor yes; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors
{
    rho 1.0;
    p_rgh 0.7;
    U 0.3;
    h 0.7;
    "(k|epsilon)" 0.3;
}
EOF2
    } > "$c/system/fluid/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF2
    } > "$c/system/baffle3D/fvSchemes"
    { header dictionary fvSolution
      printf 'solvers\n{\n    "e.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }\n}\n'
      printf 'PIMPLE { nNonOrthogonalCorrectors 0; }\n'
    } > "$c/system/baffle3D/fvSolution"
    gas "$c/constant/fluid/physicalProperties" perfectGas 28.96 "" 1004.4 1.831e-05 0.705
    ras "$c/constant/fluid/momentumTransport"
    gravity "$c/constant/fluid/g"
    { header uniformDimensionedScalarField pRef
      printf 'dimensions [1 -1 -2 0 0 0 0];\nvalue 1e5;\n'
    } > "$c/constant/fluid/pRef"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 20; }
    transport { kappa 0.01; }
    thermodynamics { hf 0; Cv 15; }
    equationOfState { rho 80; }
}
EOF2
    } > "$c/constant/baffle3D/physicalProperties"
    { header dictionary fvModels
      printf 'cylinderHeat { type heatSource; cellZone all; q 17000; }\n'
    } > "$c/constant/baffle3D/fvModels"
}

# ---------------------------------------------------------------- exchanger
setUpExchanger() {  # dir [htc]
    local c=$1 htc=${2:-10}
    rm -rf "$c"
    for d in 0/air 0/porous constant/air constant/porous system/air system/porous; do mkdir -p "$c/$d"; done
    controlDict "$c/system/controlDict" "regionSolvers { porous fluid; air fluid; }"
    { header dictionary fvSolution; printf 'PIMPLE { nOuterCorrectors 1; }\n'; } > "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport sutherland; thermo janaf;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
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
EOF2
    } > "$c/constant/air/physicalProperties"
    { header dictionary physicalProperties
      cat <<'EOF2'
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
    transport { mu 1e-3; Pr 2.289; }
}
EOF2
    } > "$c/constant/porous/physicalProperties"
    ras "$c/constant/air/momentumTransport"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/porous/momentumTransport"
    { header dictionary thermophysicalTransport; printf 'laminar { model Fourier; }\n'; } \
        > "$c/constant/porous/thermophysicalTransport"
    for r in air porous; do
        { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n'; } \
            > "$c/constant/$r/g"
    done
    { header uniformDimensionedScalarField pRef; printf 'dimensions [1 -1 -2 0 0 0 0];\nvalue 1e5;\n'; } \
        > "$c/constant/air/pRef"
    { header dictionary MRFProperties
      printf 'MRF { cellZone rotor; origin (0.25 0.25 0.25); axis (0 0 1); omega 500 [rpm]; }\n'
    } > "$c/constant/air/MRFProperties"
    { header dictionary fvModels
      cat <<'EOF2'
airToPorous
{
    type interRegionHeatTransfer;
    libs ("libinterRegionFvModels.so");
    nbrRegion porous;
    master false;
    interpolationMethod intersection;
    semiImplicit no;
}
porosity
{
    type interRegionPorosityForce;
    libs ("libinterRegionFvModels.so");
    interRegionPorosityForceCoeffs
    {
        nbrRegion porous;
        interpolationMethod intersection;
        type DarcyForchheimer;
        d (-1000 -1000 1e4);
        f (0 0 0);
        coordinateSystem
        {
            type cartesian;
            origin (0 0 0);
            coordinateRotation { type axesRotation; e1 (0 1 0); e2 (0 0 1); }
        }
    }
}
EOF2
    } > "$c/constant/air/fvModels"
    { header dictionary fvModels
      cat <<EOF2
porousToAir
{
    type interRegionHeatTransfer;
    libs ("libinterRegionFvModels.so");
    nbrRegion air;
    master true;
    interpolationMethod intersection;
    semiImplicit no;
    Av 200;
    heatTransferCoefficientModel constant;
    constantCoeffs { htc $htc; }
}
EOF2
    } > "$c/constant/porous/fvModels"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,e) bounded Gauss upwind;
    div(phi,K) bounded Gauss upwind;
    div(phi,(p|rho)) Gauss upwind;
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited corrected 0.33; }
interpolationSchemes { default linear; }
snGradSchemes { default limited corrected 0.33; }
EOF2
    } > "$c/system/air/fvSchemes"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,e) bounded Gauss upwind;
    div(phi,(p|rho)) bounded Gauss upwind;
    div(phi,K) bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF2
    } > "$c/system/porous/fvSchemes"
    for r in air porous; do
        { header dictionary fvSolution
          tightSolvers '"p_rgh.*"' "(U|e|k|epsilon).*"
          cat <<'EOF2'
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors
{
    fields { rho 1; p_rgh 0.7; }
    equations { U 0.3; e 0.3; k 0.3; epsilon 0.3; }
}
EOF2
        } > "$c/system/$r/fvSolution"
    done
    local aw="walls inlet outlet blades"
    field "$c/0/air/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300' "walls { type zeroGradient; }" \
        "inlet { type fixedValue; value uniform 300; }" \
        "outlet { type inletOutlet; inletValue uniform 300; value uniform 300; }" "blades { type zeroGradient; }"
    field "$c/0/air/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' "walls { type noSlip; }" \
        "inlet { type fixedValue; value uniform (0 0 5); }" \
        "outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }" "blades { type MRFnoSlip; }"
    local w a=() k=() e=() n=() p=() r=()
    for w in $aw; do
        case $w in
        inlet|outlet)
            a+=("$w { type calculated; value uniform 0; }"); n+=("$w { type calculated; value uniform 0; }") ;;
        *)
            a+=("$w { type compressible::alphatWallFunction; value uniform 0; }")
            n+=("$w { type nutkWallFunction; value uniform 0; }") ;;
        esac
        case $w in
        inlet) k+=("$w { type fixedValue; value uniform 0.375; }"); e+=("$w { type fixedValue; value uniform 0.54; }") ;;
        outlet) k+=("$w { type zeroGradient; }"); e+=("$w { type zeroGradient; }") ;;
        *) k+=("$w { type kqRWallFunction; value uniform 0.375; }")
           e+=("$w { type epsilonWallFunction; value uniform 0.54; }") ;;
        esac
        p+=("$w { type calculated; value uniform 100000; }")
        if [ "$w" = outlet ]; then r+=("$w { type fixedValue; value uniform 0; }")
        else r+=("$w { type fixedFluxPressure; }"); fi
    done
    field "$c/0/air/alphat" volScalarField '[1 -1 -1 0 0 0 0]' 'uniform 0' "${a[@]}"
    field "$c/0/air/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' "${n[@]}"
    field "$c/0/air/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.375' "${k[@]}"
    field "$c/0/air/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 0.54' "${e[@]}"
    field "$c/0/air/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 100000' "${p[@]}"
    field "$c/0/air/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' "${r[@]}"
    field "$c/0/porous/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 350' \
        "inlet { type fixedValue; value uniform 400; }" \
        "outlet { type inletOutlet; inletValue uniform 350; value uniform 350; }" "fixedWalls { type zeroGradient; }"
    field "$c/0/porous/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0.01 0 0)' \
        "inlet { type fixedValue; value uniform (0.01 0 0); }" \
        "outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }" "fixedWalls { type noSlip; }"
    field "$c/0/porous/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 100000' \
        "inlet { type calculated; value uniform 100000; }" "outlet { type calculated; value uniform 100000; }" \
        "fixedWalls { type calculated; value uniform 100000; }"
    field "$c/0/porous/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 100000' \
        "inlet { type fixedFluxPressure; }" "outlet { type fixedValue; value uniform 100000; }" \
        "fixedWalls { type fixedFluxPressure; }"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    T13="$FOAM_TUTORIALS/multiRegion/CHT/circuitBoardCooling"
    [ -d "$T13" ] || { echo "OpenFOAM 13 tutorials not found"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/room" "$REF/fluid" "$REF/baffle3D" "$REF/fluid0" "$REF/baffle3D0"
    for r in fluid baffle3D; do mkdir -p "$REF/mesh/$r"; done
    setUpRoom "$WORK/refRoom"
    (cd "$WORK/refRoom" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { tail -20 "$WORK"/refRoom/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in U p_rgh p T k epsilon alphat; do gzip -9 -n -c "$WORK/refRoom/$END/$f" > "$REF/room/$f.gz"; done
    # The board: the tutorial's meshing on a coarser block and baffle.
    b="$WORK/refBoard"
    setUpBoard "$b"
    cp -r "$T13/include" "$T13/constant/geometry" "$b/"
    mv "$b/geometry" "$b/constant/"
    for f in blockMeshDict createZonesDict createBafflesDict.baffle1D \
        extrudeToRegionMeshDict.extrudeFromInternalFaces; do
        cp "$T13/system/fluid/$f" "$b/system/fluid/"
    done
    sed -i 's/(50 40 1)/(25 20 1)/' "$b/system/fluid/blockMeshDict"
    sed -i 's/nLayers *50;/nLayers 10;/' "$b/system/fluid/extrudeToRegionMeshDict.extrudeFromInternalFaces"
    grep -q "(25 20 1)" "$b/system/fluid/blockMeshDict" || { echo "blockMeshDict edit failed"; exit 1; }
    grep -q "nLayers 10;" "$b/system/fluid/extrudeToRegionMeshDict.extrudeFromInternalFaces" ||
        { echo "extrude edit failed"; exit 1; }
    rm -rf "$b/0"; cp -r "$T13/0" "$b/0"
    for f in "$b"/0/fluid/*.orig; do mv "$f" "${f%.orig}"; done
    (cd "$b" && blockMesh -region fluid > log.blockMesh 2>&1 &&
        createZones -region fluid > log.createZones 2>&1 &&
        extrudeToRegionMesh -region fluid \
            -dict system/fluid/extrudeToRegionMeshDict.extrudeFromInternalFaces > log.extrude 2>&1 &&
        createBaffles -region fluid -dict system/fluid/createBafflesDict.baffle1D > log.createBaffles 2>&1) ||
        { tail -20 "$b"/log.*; echo "OpenFOAM meshing failed"; exit 1; }
    for r in fluid baffle3D; do
        for f in $MESH; do gzip -9 -n -c "$b/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    for f in $FLUID0; do gzip -9 -n -c "$b/0/fluid/$f" > "$REF/fluid0/$f.gz"; done
    gzip -9 -n -c "$b/0/baffle3D/T" > "$REF/baffle3D0/T.gz"
    (cd "$b" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$b/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
    for f in U p_rgh T k epsilon alphat; do gzip -9 -n -c "$b/$END/fluid/$f" > "$REF/fluid/$f.gz"; done
    gzip -9 -n -c "$b/$END/baffle3D/T" > "$REF/baffle3D/T.gz"
    # The exchanger: the tutorial's meshing, cells coarsened.
    X13="$FOAM_TUTORIALS/multiRegion/CHT/heatExchanger"
    x="$WORK/refExchanger"
    setUpExchanger "$x"
    for r in air porous; do cp "$X13/system/$r/blockMeshDict" "$x/system/$r/"; done
    cp "$X13"/system/air/createZonesDict.* "$X13/system/air/createBafflesDict" "$x/system/air/"
    sed -i 's/(30 30 30)/(6 6 10)/' "$x/system/air/blockMeshDict"
    sed -i 's/(40 30 30)/(14 6 2)/' "$x/system/porous/blockMeshDict"
    grep -q "(6 6 10)" "$x/system/air/blockMeshDict" && grep -q "(14 6 2)" "$x/system/porous/blockMeshDict" ||
        { echo "exchanger blockMeshDict edit failed"; exit 1; }
    (cd "$x" && blockMesh -region air > log.blockMesh.air 2>&1 && blockMesh -region porous > log.blockMesh.porous 2>&1 &&
        createZones -region air -dict createZonesDict.1 > log.createZones.1 2>&1 &&
        createBaffles -region air > log.createBaffles 2>&1 &&
        createZones -region air -dict createZonesDict.2 > log.createZones.2 2>&1) ||
        { tail -20 "$x"/log.*; echo "OpenFOAM meshing failed"; exit 1; }
    mkdir -p "$REF/mesh/air" "$REF/mesh/porous" "$REF/air" "$REF/porous"
    for r in air porous; do
        for f in $MESH cellZones; do
            [ -f "$x/constant/$r/polyMesh/$f" ] && gzip -9 -n -c "$x/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"
        done
    done
    (cd "$x" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$x/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
    for f in U p_rgh T k epsilon alphat; do gzip -9 -n -c "$x/$END/air/$f" > "$REF/air/$f.gz"; done
    for f in T p_rgh; do gzip -9 -n -c "$x/$END/porous/$f" > "$REF/porous/$f.gz"; done
    # The exchanger on 2 processors (simple (2 1 1)), OpenFOAM 13's own
    # decomposed run: it differs from the serial one (near-wall distance
    # and epsilon on the processor faces).
    xp="$WORK/refExchangerPar"
    rm -rf "$xp"
    cp -r "$x" "$xp"
    rm -rf "${xp:?}/$END" "${xp:?}"/processor*
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n' \
        > "$xp/system/decomposeParDict"
    (cd "$xp" && decomposePar -allRegions > log.decomposePar 2>&1 &&
        mpirun --oversubscribe -np 2 foamMultiRun -parallel > log.foamMultiRun 2>&1 &&
        reconstructPar -allRegions > log.reconstructPar 2>&1) ||
        { tail -20 "$xp"/log.*; echo "OpenFOAM decomposed run failed"; exit 1; }
    mkdir -p "$REF/airPar" "$REF/porousPar"
    for f in U p_rgh T k epsilon alphat; do gzip -9 -n -c "$xp/$END/air/$f" > "$REF/airPar/$f.gz"; done
    for f in T p_rgh; do gzip -9 -n -c "$xp/$END/porous/$f" > "$REF/porousPar/$f.gz"; done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runRoom() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
}

prepareBoard() {  # dir [sed-on-T]
    local r f
    for r in fluid baffle3D; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    for f in $FLUID0; do gunzip -c "$REF/fluid0/$f.gz" > "$1/0/fluid/$f"; done
    gunzip -c "$REF/baffle3D0/T.gz" > "$1/0/baffle3D/T"
    if [ -n "${2:-}" ]; then
        sed -i "$2" "$1/0/fluid/T"
    fi
}

runBoard() {  # dir [sed-on-T]
    prepareBoard "$@"
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

runExchanger() {  # dir
    local r f
    for r in air porous; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in "$REF/mesh/$r"/*.gz; do gunzip -c "$f" > "$1/constant/$r/polyMesh/$(basename "$f" .gz)"; done
    done
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compareExchanger() {  # dir [reference suffix]
    local sfx=${2:-}
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/air" "$WORK/reference/air$sfx" "$TOL" $AIR_NAMES &&
        python3 "$FIELDS" "$1/$END/porous" "$WORK/reference/porous$sfx" "$TOL" $WATER_NAMES
}

compareRoom() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END" "$WORK/reference/room" "$TOL" $ROOM_NAMES
}

compareBoard() {  # dir [reference suffix]
    local sfx=${2:-}
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/fluid" "$WORK/reference/fluid$sfx" "$TOL" $FLUID_NAMES &&
        python3 "$FIELDS" "$1/$END/baffle3D" "$WORK/reference/baffle3D$sfx" "$TOL" $SOLID_NAMES
}

rm -rf "$WORK/reference"
for d in room fluid baffle3D air porous airPar porousPar fluidOuter2 baffle3DOuter2; do
    mkdir -p "$WORK/reference/$d"
    for f in "$REF/$d"/*.gz; do b=$(basename "$f" .gz); gunzip -c "$f" > "$WORK/reference/$d/$b"; done
done
fail=0

setUpRoom "$WORK/room"
runRoom "$WORK/room"
if compareRoom "$WORK/room"; then echo "PASS steady Boussinesq room"; else echo "FAIL steady Boussinesq room"; fail=1; fi

setUpBoard "$WORK/board"
runBoard "$WORK/board"
if compareBoard "$WORK/board"; then echo "PASS steady circuit board"; else echo "FAIL steady circuit board"; fail=1; fi

setUpExchanger "$WORK/exchanger"
runExchanger "$WORK/exchanger"
if compareExchanger "$WORK/exchanger"; then echo "PASS steady heat exchanger"; else echo "FAIL steady heat exchanger"; fail=1; fi

# OpenFOAM 13's pimpleMultiRegionControl runs nOuterCorrectors outer
# iterations in steady (SIMPLE-mode) cases too (Vela ran one before).
setUpBoard "$WORK/outer2"
sed -i 's/nOuterCorrectors 1;/nOuterCorrectors 2;/' "$WORK/outer2/system/fvSolution"
grep -q "nOuterCorrectors 2;" "$WORK/outer2/system/fvSolution" || { echo "outer2 edit failed"; exit 1; }
runBoard "$WORK/outer2"
if compareBoard "$WORK/outer2" Outer2; then echo "PASS steady board, nOuterCorrectors 2"; else echo "FAIL steady board, nOuterCorrectors 2"; fail=1; fi
if compareBoard "$WORK/outer2" > "$WORK/outer2/compare1.log" 2>&1; then
    echo "must-fail control PASSED: one and two outer iterations look the same"; fail=1
else
    echo "PASS must-fail control (two outer iterations differ from one)"
fi

# Determinism: a second board run writes the same files.
setUpBoard "$WORK/again"
runBoard "$WORK/again"
same=1
for f in "$WORK"/board/$END/fluid/* "$WORK"/board/$END/baffle3D/*; do
    [ -f "$f" ] || continue
    cmp -s "$f" "$WORK/again/${f#"$WORK"/board/}" || { echo "  differs between runs: ${f#"$WORK"/board/}"; same=0; }
done
if [ "$same" = 1 ]; then echo "PASS determinism (two runs identical)"; else echo "FAIL determinism"; fail=1; fi

# Multi-region runs report keywords nothing read: a misspelt one in a
# region's fvSolution stops a -strict run (before, it went unnoticed).
setUpBoard "$WORK/typo"
echo 'PIMPEL { nNonOrthogonalCorrectors 1; }' >> "$WORK/typo/system/fluid/fvSolution"
prepareBoard "$WORK/typo"
if (cd "$WORK/typo" && "$BUILD/vela" -strict > log.vela 2>&1); then
    echo "must-fail control PASSED: a misspelt region keyword went unreported"; fail=1
elif grep -q "unread.*system/fluid/fvSolution: PIMPEL" "$WORK/typo/log.vela"; then
    echo "PASS must-fail control (a misspelt region keyword stops a -strict run)"
else
    tail -n 5 "$WORK/typo/log.vela"; echo "FAIL misspelt region keyword: not the expected notice"; fail=1
fi

setUpRoom "$WORK/control" 3.03e-03
runRoom "$WORK/control"
if compareRoom "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (beta 3e-3 -> 3.03e-3)"
fi

setUpBoard "$WORK/control2"
runBoard "$WORK/control2" 's/qs *uniform 100;/qs uniform 101;/'
grep -q "uniform 101;" "$WORK/control2/0/fluid/T" || { echo "control2 edit failed"; exit 1; }
if compareBoard "$WORK/control2" > "$WORK/control2/compare.log" 2>&1; then
    cat "$WORK/control2/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (baffle qs 100 -> 101 W/m^2)"
fi
setUpExchanger "$WORK/control3" 10.1
runExchanger "$WORK/control3"
if compareExchanger "$WORK/control3" > "$WORK/control3/compare.log" 2>&1; then
    cat "$WORK/control3/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (htc 10 -> 10.1)"
fi
# Convergence: residualControl in every region (fluid U 0.1, h 0.05,
# "(k|epsilon)" 0.1; solid e 0.01). OpenFOAM 13 stops the board after
# iteration 4 ("PIMPLE solution converged in 4 iterations", time 4 written,
# no 5); with the solid's e at 0.005 it runs all 5 (its e residual stays
# above 0.0054): the control that the solids' residuals are checked.
setUpResidualControl() {  # dir solid-e
    setUpBoard "$1"
    sed -i 's/^PIMPLE { momentumPredictor yes; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }/PIMPLE { momentumPredictor yes; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; residualControl { U 0.1; h 0.05; "(k|epsilon)" 0.1; } }/' \
        "$1/system/fluid/fvSolution"
    sed -i "s/^PIMPLE { nNonOrthogonalCorrectors 0; }/PIMPLE { nNonOrthogonalCorrectors 0; residualControl { e $2; } }/" \
        "$1/system/baffle3D/fvSolution"
    grep -q residualControl "$1/system/fluid/fvSolution" && grep -q residualControl "$1/system/baffle3D/fvSolution" ||
        { echo "residualControl edit failed"; exit 1; }
}
setUpResidualControl "$WORK/converged" 0.01
runBoard "$WORK/converged"
if grep -q "PIMPLE solution converged in 4 iterations" "$WORK/converged/log.vela" &&
    [ -d "$WORK/converged/4/fluid" ] && [ ! -d "$WORK/converged/5" ]; then
    echo "PASS residualControl stop (iteration 4, as OpenFOAM 13)"
else
    echo "FAIL residualControl stop (OpenFOAM 13: converged in 4 iterations)"; fail=1
fi
setUpResidualControl "$WORK/control4" 0.005
runBoard "$WORK/control4"
if grep -q "solution converged" "$WORK/control4/log.vela" || [ ! -d "$WORK/control4/$END" ]; then
    echo "must-fail control FAILED: stopped although the solid's e residual is above 0.005"; fail=1
else
    echo "PASS must-fail control (solid e 0.01 -> 0.005 runs all $END iterations)"
fi
# Decomposed exchanger (2 processors, simple (2 1 1)): the inter-region
# heat transfer and porosity map against the other region's cells on every
# processor. Compared with OpenFOAM 13's own 2-processor run, which moves
# the air by 5e-4 from its serial run: the kEpsilon wall functions keep
# epsilon's processor values stale and the processor patches take the
# neighbour cell's near-wall distance (with laminar air the serial and
# decomposed runs agree to 1e-13).
if command -v mpirun > /dev/null; then
    if [ -z "${MPIRUN:-}" ]; then
        MPIRUN="mpirun --oversubscribe"
        [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
    fi
    runExchangerDecomposed() {  # dir
        local r f
        for r in air porous; do
            mkdir -p "$1/constant/$r/polyMesh"
            for f in "$REF/mesh/$r"/*.gz; do gunzip -c "$f" > "$1/constant/$r/polyMesh/$(basename "$f" .gz)"; done
        done
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n' \
            > "$1/system/decomposeParDict"
        # shellcheck disable=SC2086 # MPIRUN holds its options
        (cd "$1" && "$BUILD/vela" decomposePar -allRegions > log.decomposePar 2>&1 &&
            OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
            "$BUILD/vela" reconstructPar -allRegions > log.reconstructPar 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
    }
    setUpExchanger "$WORK/exchangerPar"
    runExchangerDecomposed "$WORK/exchangerPar"
    if compareExchanger "$WORK/exchangerPar" Par; then echo "PASS decomposed heat exchanger (2 processors)"; else
        echo "FAIL decomposed heat exchanger (2 processors)"; fail=1
    fi
    setUpExchanger "$WORK/control5" 10.1
    runExchangerDecomposed "$WORK/control5"
    if compareExchanger "$WORK/control5" Par > "$WORK/control5/compare.log" 2>&1; then
        cat "$WORK/control5/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
    else
        echo "PASS must-fail control (decomposed, htc 10 -> 10.1)"
    fi
else
    echo "SKIPPED decomposed heat exchanger (mpirun not found)"
fi
[ "$fail" = 0 ] && echo "== foundation steady heat transfer validation: PASS" ||
    { echo "== foundation steady heat transfer validation: FAIL"; exit 1; }

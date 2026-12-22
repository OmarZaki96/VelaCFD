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
# 100 -> 101 W/m^2 (board).
#
# The board meshes and initial fields (blockMesh, createZones,
# extrudeToRegionMesh, createBaffles from the tutorial's dictionaries, mesh
# coarsened) are stored with the reference; the room's are made by vela.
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
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runRoom() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
}

runBoard() {  # dir [sed-on-T]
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
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compareRoom() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END" "$WORK/reference/room" "$TOL" $ROOM_NAMES
}

compareBoard() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/fluid" "$WORK/reference/fluid" "$TOL" $FLUID_NAMES &&
        python3 "$FIELDS" "$1/$END/baffle3D" "$WORK/reference/baffle3D" "$TOL" $SOLID_NAMES
}

rm -rf "$WORK/reference"
for d in room fluid baffle3D; do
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

# Determinism: a second board run writes the same files.
setUpBoard "$WORK/again"
runBoard "$WORK/again"
same=1
for f in "$WORK"/board/$END/fluid/* "$WORK"/board/$END/baffle3D/*; do
    [ -f "$f" ] || continue
    cmp -s "$f" "$WORK/again/${f#"$WORK"/board/}" || { echo "  differs between runs: ${f#"$WORK"/board/}"; same=0; }
done
if [ "$same" = 1 ]; then echo "PASS determinism (two runs identical)"; else echo "FAIL determinism"; fail=1; fi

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
[ "$fail" = 0 ] && echo "== foundation steady heat transfer validation: PASS" ||
    { echo "== foundation steady heat transfer validation: FAIL"; exit 1; }

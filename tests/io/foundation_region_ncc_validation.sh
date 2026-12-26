#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 non-conformal couples BETWEEN regions
# (createNonConformalCouples with an owner/neighbour pair in two regions:
# nonConformalMappedWall patches) against stored OpenFOAM 13 results.
# A 2-D channel of air (perfect gas, hConst, laminar, no p_rgh) over a
# steel block heated from below (fixed 400 K). The block is narrower than
# the channel, shifted, and has another resolution (14 cells against 20),
# so the interface has partly overlapping faces and uncovered ends
# (nonConformalError faces on the original wall patches). 20 fixed steps
# of 2e-3 s, upwind convection, tight solver tolerances; tolerance 1e-8
# (T relative to its change from 300 K).
# Must-fail control: steel kappa 50 -> 55.
#
# Moving case: the whole fluid region translates along the interface
# (solidBody linearMotion, 0.12 m/s, about one fluid cell over the run)
# over the static block, so every step restitches the couple with another
# overlap (the speed keeps the face edges of the two sides from ever
# lining up: zero-width overlaps there are round-off decisions):
# the mapped faces' fields are carried across the restitch (faces of
# newly covered parts take OpenFOAM's per-condition values),
# movingMappedWallVelocity on the fluid side, kEpsilon with wall
# functions on the mapped faces and the wall distance across them.
# Tolerance 1e-7 (the fluid T changes only 0.03 K, and the near-
# incompressible pressure solves agree to about 1e-10 of the flow per
# step); must-fail control: speed 0.12 -> 0.14 m/s.
#
# Swap case: the fluid region's meshToMesh topology changer swaps at
# 0.02 s to a finer fluid mesh (25x10 cells; the mover, a
# velocityComponentLaplacian at rest, only carries the changer). The whole
# multi-region solver is rebuilt there: the fluid on the new mesh from its
# mapped fields, the solid from its state, the couple stitched again.
# The couple's faces carry their values through their original faces
# (conformed before the swap, mapped, unconformed on the new stitch, no
# condition evaluated), the original patches are mapped by poly face
# overlap. Tolerance 1e-8 (passes at about 1e-9); must-fail control: no
# swap.
#
# The region meshes (blockMesh, splitMeshRegions -cellZonesOnly,
# createNonConformalCouples) are stored with the reference.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_region_ncc_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_region_ncc_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_region_ncc_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationRegionNcc"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_REGION_NCC_TOL:-1e-8}
TOL_MOVING=${VELA_REGION_NCC_MOVING_TOL:-1e-7}
TOL_SWAP=${VELA_REGION_NCC_SWAP_TOL:-1e-8}
END=0.04
FLUID_NAMES="U p T@300"
SOLID_NAMES="T@300"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUpMoving() {  # dir speed: the fluid region translates, kEpsilon
    local c=$1 speed=$2
    { header dictionary dynamicMeshDict
      cat <<EOF
mover
{
    type motionSolver; libs ("libfvMotionSolvers.so"); motionSolver solidBody;
    cellZone all; solidBodyMotionFunction linearMotion; velocity ($speed 0 0);
}
EOF
    } > "$c/constant/fluid/dynamicMeshDict"
    { header dictionary momentumTransport
      echo 'simulationType RAS; RAS { model kEpsilon; turbulence on; }'; } > "$c/constant/fluid/momentumTransport"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    "(top|fluidNonCouple)" { type movingWallVelocity; value uniform (0 0 0); }
    "fluidSolid.*" { type movingMappedWallVelocity; value uniform (0 0 0); }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/fluid/U"
    turbulence "$c" k 0.0015 '[0 2 -2 0 0 0 0]' kqRWallFunction fixedValue
    turbulence "$c" epsilon 0.003 '[0 2 -3 0 0 0 0]' epsilonWallFunction fixedValue
    turbulence "$c" nut 0 '[0 2 -1 0 0 0 0]' nutkWallFunction calculated
    turbulence "$c" alphat 0 '[1 -1 -1 0 0 0 0]' compressible::alphatWallFunction calculated
}

turbulence() {  # dir field value dimensions wall-type inlet-type
    { header volScalarField "$2"
      cat <<EOF
dimensions $4;
internalField uniform $3;
boundaryField
{
    inlet { type $6; value uniform $3; }
    outlet { type zeroGradient; }
    "(top|fluidNonCouple|fluidSolid.*)" { type $5; value uniform $3; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$1/0/fluid/$2"
}

setUpSwap() {  # dir [swap times]: the fluid's meshToMesh changer
    local c=$1 times=${2:-0.02}
    { header dictionary dynamicMeshDict
      cat <<EOF
mover
{
    type motionSolver; libs ("libfvMotionSolvers.so");
    motionSolver velocityComponentLaplacian; component x; diffusivity uniform;
}
topoChanger
{
    type meshToMesh; region fluid; libs ("libmeshToMeshTopoChanger.so");
    times ($times); timeDelta 1e-6;
}
EOF
    } > "$c/constant/fluid/dynamicMeshDict"
    { header pointScalarField pointMotionUx
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform 0;
boundaryField
{
    ".*" { type fixedValue; value uniform 0; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/fluid/pointMotionUx"
    sed -i 's/^\( *\)"rho\.\*" { solver diagonal; }$/&\n\1"cellMotionUx.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }/' \
        "$c/system/fluid/fvSolution"
}

setUp() {  # dir [steel kappa] [fluid speed: moving case] [fluid cells (x y)]
    local c=$1 kappa=${2:-50} speed=${3:-} cells=${4:-20 8}
    rm -rf "$c"
    mkdir -p "$c/0/fluid" "$c/0/solid" "$c/constant/fluid" "$c/constant/solid" "$c/system/fluid" "$c/system/solid"
    { header dictionary blockMeshDict
      cat <<EOF
convertToMeters 1;
vertices
(
    (0.013 -0.01 0) (0.083 -0.01 0) (0.083 0 0) (0.013 0 0)
    (0.013 -0.01 0.01) (0.083 -0.01 0.01) (0.083 0 0.01) (0.013 0 0.01)
    (0 0 0) (0.1 0 0) (0.1 0.02 0) (0 0.02 0)
    (0 0 0.01) (0.1 0 0.01) (0.1 0.02 0.01) (0 0.02 0.01)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) solid (14 4 1) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) fluid ($cells 1) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((8 12 15 11)); }
    outlet { type patch; faces ((9 10 14 13)); }
    top { type wall; faces ((11 15 14 10)); }
    fluidNonCouple { type wall; faces ((8 9 13 12)); }
    heater { type wall; faces ((0 1 5 4)); }
    solidSides { type wall; faces ((0 4 7 3) (1 2 6 5)); }
    solidNonCouple { type wall; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary createNonConformalCouplesDict
      cat <<'EOF'
fields no;
nonConformalCouples
{
    fluidSolid
    {
        owner { region fluid; patch fluidNonCouple; }
        neighbour { region solid; patch solidNonCouple; }
    }
}
EOF
    } > "$c/system/createNonConformalCouplesDict"
    { header dictionary controlDict
      cat <<EOF
regionSolvers { fluid fluid; solid solid; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 2e-3;
writeControl timeStep; writeInterval 20; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSolution; echo 'PIMPLE { nOuterCorrectors 1; }'; } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/fluid/g"
    { header dictionary physicalProperties
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; Hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/fluid/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/fluid/momentumTransport"
    { header dictionary physicalProperties
      cat <<EOF
thermoType constSolidThermo;
rho { type uniform; value 8000; }
Cv { type uniform; value 450; }
kappa { type uniform; value $kappa; }
EOF
    } > "$c/constant/solid/physicalProperties"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    "(top|fluidNonCouple|fluidSolid.*)" { type noSlip; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/fluid/U"
    [ -z "$speed" ] || setUpMoving "$c" "$speed"
    { header volScalarField p
      cat <<'EOF'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 1e5;
boundaryField
{
    outlet { type fixedValue; value uniform 1e5; }
    "(inlet|top|fluidNonCouple)" { type zeroGradient; }
    "fluidSolid.*" { type fixedFluxPressure; value uniform 1e5; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/fluid/p"
    { header volScalarField T
      cat <<'EOF'
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    inlet { type fixedValue; value uniform 300; }
    outlet { type zeroGradient; }
    "(top|fluidNonCouple)" { type zeroGradient; }
    "fluidSolid.*" { type coupledTemperature; value uniform 300; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/fluid/T"
    { header volScalarField T
      cat <<'EOF'
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    heater { type fixedValue; value uniform 400; }
    "(solidSides|solidNonCouple)" { type zeroGradient; }
    "fluidSolid.*" { type coupledTemperature; value uniform 300; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/solid/T"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss upwind;
    div(phi,h) Gauss upwind;
    div(phi,K) Gauss upwind;
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div(phi,(p|rho)) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fluid/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "rho.*" { solver diagonal; }
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|h|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor yes; nCorrectors 2; nNonOrthogonalCorrectors 0; correctMeshPhi no; }
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fluid/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/solid/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers { "e.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; } }
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/solid/fvSolution"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for r in fluid solid; do mkdir -p "$REF/$r" "$REF/moving/$r" "$REF/swap/$r" "$REF/mesh/$r"; done
    mkdir -p "$REF/mesh/fine/fluid"
    setUp "$WORK/ref"
    setUp "$WORK/refMoving" 50 0.12
    setUp "$WORK/refSwap"
    setUpSwap "$WORK/refSwap"
    setUp "$WORK/refFine" 50 "" "25 10"
    for c in refFine ref refMoving refSwap; do
        [ "$c" = refSwap ] && mkdir -p "$WORK/$c/constant/meshes/0.02/fluid" &&
            cp -r "$WORK/refFine/constant/fluid/polyMesh" "$WORK/$c/constant/meshes/0.02/fluid/"
        (cd "$WORK/$c" && blockMesh > log.blockMesh 2>&1 &&
            splitMeshRegions -cellZonesOnly -overwrite > log.splitMeshRegions 2>&1 &&
            rm -f 0/cellToRegion 0/*/cellToRegion &&
            createNonConformalCouples -overwrite > log.createNonConformalCouples 2>&1 &&
            { [ "$c" = refFine ] || foamMultiRun > log.foamMultiRun 2>&1; }) ||
            { tail -n 20 "$WORK/$c"/log.*; echo "OpenFOAM failed"; exit 1; }
    done
    for f in U p T; do gzip -9 -n -c "$WORK/refSwap/$END/fluid/$f" > "$REF/swap/fluid/$f.gz"; done
    gzip -9 -n -c "$WORK/refSwap/$END/solid/T" > "$REF/swap/solid/T.gz"
    for f in $MESH; do gzip -9 -n -c "$WORK/refFine/constant/fluid/polyMesh/$f" > "$REF/mesh/fine/fluid/$f.gz"; done
    for f in U p T; do gzip -9 -n -c "$WORK/ref/$END/fluid/$f" > "$REF/fluid/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/$END/solid/T" > "$REF/solid/T.gz"
    for f in U p T k epsilon nut; do gzip -9 -n -c "$WORK/refMoving/$END/fluid/$f" > "$REF/moving/fluid/$f.gz"; done
    gzip -9 -n -c "$WORK/refMoving/$END/solid/T" > "$REF/moving/solid/T.gz"
    for r in fluid solid; do
        gzip -9 -n -c "$WORK/refMoving/$END/$r/fvMesh/polyFaces" > "$REF/moving/$r/polyFaces.gz"
    done
    for r in fluid solid; do
        for f in $MESH; do gzip -9 -n -c "$WORK/ref/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir [swap: the fluid mesh swapped to]
    for r in fluid solid; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    if [ "${2:-}" = swap ]; then
        mkdir -p "$1/constant/meshes/0.02/fluid/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/fine/fluid/$f.gz" > "$1/constant/meshes/0.02/fluid/polyMesh/$f"; done
    fi
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compare() {  # dir [reference dir] [fluid fields] [tolerance]
    local ref=${2:-$WORK/reference} names=${3:-$FLUID_NAMES} tol=${4:-$TOL}
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/fluid" "$ref/fluid" "$tol" $names &&
        python3 "$FIELDS" "$1/$END/solid" "$ref/solid" "$tol" $SOLID_NAMES
}

rm -rf "$WORK/reference" "$WORK/referenceMoving" "$WORK/referenceSwap"
for r in fluid solid; do mkdir -p "$WORK/reference/$r" "$WORK/referenceMoving/$r" "$WORK/referenceSwap/$r"; done
for f in U p T; do gunzip -c "$REF/swap/fluid/$f.gz" > "$WORK/referenceSwap/fluid/$f"; done
gunzip -c "$REF/swap/solid/T.gz" > "$WORK/referenceSwap/solid/T"
for f in U p T; do gunzip -c "$REF/fluid/$f.gz" > "$WORK/reference/fluid/$f"; done
gunzip -c "$REF/solid/T.gz" > "$WORK/reference/solid/T"
for f in U p T k epsilon nut; do gunzip -c "$REF/moving/fluid/$f.gz" > "$WORK/referenceMoving/fluid/$f"; done
gunzip -c "$REF/moving/solid/T.gz" > "$WORK/referenceMoving/solid/T"
MOVING_NAMES="$FLUID_NAMES k epsilon nut"
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS inter-region non-conformal couple"; else echo "FAIL inter-region non-conformal couple"; fail=1; fi
setUp "$WORK/control" 55
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (steel kappa 50 -> 55)"
fi
setUp "$WORK/moving" 50 0.12
runVela "$WORK/moving"
if compare "$WORK/moving" "$WORK/referenceMoving" "$MOVING_NAMES" "$TOL_MOVING"; then
    echo "PASS moving inter-region non-conformal couple"
else
    echo "FAIL moving inter-region non-conformal couple"; fail=1
fi
# The stitched faces as OpenFOAM 13 writes them at the time (without them
# OpenFOAM 13 cannot read the time's fields).
for r in fluid solid; do
    if cmp -s <(sed -n '/^dimensions/,$p' "$WORK/moving/$END/$r/fvMesh/polyFaces" 2>/dev/null) \
        <(gunzip -c "$REF/moving/$r/polyFaces.gz" | sed -n '/^dimensions/,$p'); then
        echo "PASS moving couple's $END/$r/fvMesh/polyFaces"
    else
        echo "FAIL moving couple's $END/$r/fvMesh/polyFaces differs from OpenFOAM 13's"; fail=1
    fi
done
setUp "$WORK/movingControl" 50 0.14
runVela "$WORK/movingControl"
if compare "$WORK/movingControl" "$WORK/referenceMoving" "$MOVING_NAMES" "$TOL_MOVING" > "$WORK/movingControl/compare.log" 2>&1; then
    cat "$WORK/movingControl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (moving speed 0.12 -> 0.14 m/s)"
fi
setUp "$WORK/swap"
setUpSwap "$WORK/swap"
runVela "$WORK/swap" swap
if compare "$WORK/swap" "$WORK/referenceSwap" "$FLUID_NAMES" "$TOL_SWAP"; then
    echo "PASS fluid region mesh swap (meshToMesh)"
else
    echo "FAIL fluid region mesh swap (meshToMesh)"; fail=1
fi
setUp "$WORK/swapControl"
setUpSwap "$WORK/swapControl" 1
runVela "$WORK/swapControl" swap
if compare "$WORK/swapControl" "$WORK/referenceSwap" "$FLUID_NAMES" "$TOL_SWAP" > "$WORK/swapControl/compare.log" 2>&1; then
    cat "$WORK/swapControl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (no swap)"
fi
[ "$fail" = 0 ] && echo "== foundation region non-conformal couple validation: PASS" ||
    { echo "== foundation region non-conformal couple validation: FAIL"; exit 1; }

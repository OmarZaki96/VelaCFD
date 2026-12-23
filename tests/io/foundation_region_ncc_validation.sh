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
END=0.04
FLUID_NAMES="U p T@300"
SOLID_NAMES="T@300"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir [steel kappa]
    local c=$1 kappa=${2:-50}
    rm -rf "$c"
    mkdir -p "$c/0/fluid" "$c/0/solid" "$c/constant/fluid" "$c/constant/solid" "$c/system/fluid" "$c/system/solid"
    { header dictionary blockMeshDict
      cat <<'EOF'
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
    hex (8 9 10 11 12 13 14 15) fluid (20 8 1) simpleGrading (1 1 1)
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
    "(U|h).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor yes; nCorrectors 2; nNonOrthogonalCorrectors 0; }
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
    for r in fluid solid; do mkdir -p "$REF/$r" "$REF/mesh/$r"; done
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 &&
        splitMeshRegions -cellZonesOnly -overwrite > log.splitMeshRegions 2>&1 &&
        rm -f 0/cellToRegion 0/*/cellToRegion &&
        createNonConformalCouples -overwrite > log.createNonConformalCouples 2>&1 &&
        foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in U p T; do gzip -9 -n -c "$WORK/ref/$END/fluid/$f" > "$REF/fluid/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/$END/solid/T" > "$REF/solid/T.gz"
    for r in fluid solid; do
        for f in $MESH; do gzip -9 -n -c "$WORK/ref/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    for r in fluid solid; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compare() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/fluid" "$WORK/reference/fluid" "$TOL" $FLUID_NAMES &&
        python3 "$FIELDS" "$1/$END/solid" "$WORK/reference/solid" "$TOL" $SOLID_NAMES
}

rm -rf "$WORK/reference"
for r in fluid solid; do mkdir -p "$WORK/reference/$r"; done
for f in U p T; do gunzip -c "$REF/fluid/$f.gz" > "$WORK/reference/fluid/$f"; done
gunzip -c "$REF/solid/T.gz" > "$WORK/reference/solid/T"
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
[ "$fail" = 0 ] && echo "== foundation region non-conformal couple validation: PASS" ||
    { echo "== foundation region non-conformal couple validation: FAIL"; exit 1; }

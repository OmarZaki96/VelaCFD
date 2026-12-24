#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 13 foamMultiRun fluid region without
# p_rgh against stored OpenFOAM 13 results. OpenFOAM 13's fluid module is
# buoyant only when the region has a p_rgh field: without one it solves p
# (UEqn == -grad(p), the single-region pressure corrector), ignores g
# (constant/fluid/g is there and is not zero) and writes p only.
# A 2-D channel of air (perfect gas, hConst, laminar) over a steel block
# heated from below (fixed 400 K); the two regions meet at a
# coupledTemperature wall. 20 fixed steps of 2e-3 s, upwind convection,
# tight solver tolerances; tolerance 1e-9 (T relative to its change from
# 300 K).
# Must-fail control: steel kappa 50 -> 55.
#
# The region meshes (blockMesh, splitMeshRegions -cellZonesOnly) are
# stored with the reference.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_non_buoyant_region_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_non_buoyant_region_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_non_buoyant_region_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationNonBuoyantRegion"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_NON_BUOYANT_REGION_TOL:-1e-9}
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
    (0 -0.01 0) (0.1 -0.01 0) (0.1 0 0) (0 0 0) (0.1 0.02 0) (0 0.02 0)
    (0 -0.01 0.01) (0.1 -0.01 0.01) (0.1 0 0.01) (0 0 0.01) (0.1 0.02 0.01) (0 0.02 0.01)
);
blocks
(
    hex (0 1 2 3 6 7 8 9) solid (20 4 1) simpleGrading (1 1 1)
    hex (3 2 4 5 9 8 10 11) fluid (20 8 1) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((3 9 11 5)); }
    outlet { type patch; faces ((2 4 10 8)); }
    top { type wall; faces ((5 11 10 4)); }
    heater { type wall; faces ((0 1 7 6)); }
    solidSides { type wall; faces ((0 6 9 3) (1 2 8 7)); }
    frontAndBack { type empty; faces ((0 3 2 1) (6 7 8 9) (3 5 4 2) (9 8 10 11)); }
);
EOF
    } > "$c/system/blockMeshDict"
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
    "(top|fluid_to_solid)" { type noSlip; }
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
    "(inlet|top|fluid_to_solid)" { type zeroGradient; }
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
    top { type zeroGradient; }
    fluid_to_solid { type coupledTemperature; value uniform 300; }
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
    solidSides { type zeroGradient; }
    solid_to_fluid { type coupledTemperature; value uniform 300; }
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
if [ -e "$WORK/case/$END/fluid/p_rgh" ]; then
    echo "FAIL: p_rgh written for a region without buoyancy"; fail=1
fi
if compare "$WORK/case"; then echo "PASS non-buoyant fluid region"; else echo "FAIL non-buoyant fluid region"; fail=1; fi
setUp "$WORK/control" 55
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (steel kappa 50 -> 55)"
fi
[ "$fail" = 0 ] && echo "== foundation non-buoyant region validation: PASS" ||
    { echo "== foundation non-buoyant region validation: FAIL"; exit 1; }

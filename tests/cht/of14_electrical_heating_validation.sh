#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's solidElectricalConduction fvModel in a
# steady foamMultiRun case, against stored OpenFOAM 14 results (as in the
# multiRegion/CHT/hotWire tutorial).
# A 2-D channel of air (perfect gas, hConst, kOmegaSST with wall functions,
# p without p_rgh, steady: the fluid module's PIMPLE loop in SIMPLE mode
# with relaxation) over a steel bar (constant kappa) that carries a current
# between its two ends (electric potential phi fixed at +-0.005 V). The
# conductivity is a fieldFunction of T (a polynomial), so the Joule heating
# div(I*interpolate(phi)) and the temperature are coupled; the bar's base
# is held at 300 K and the top is a non-conformal couple to the channel
# floor (nonConformalMappedWall, 14 solid against 20 fluid faces, shifted:
# the fluid faces under the couple are covered, so the wall distance of
# kOmegaSST comes from the couple's own faces). 10 iterations, upwind
# convection, tight solver tolerances, tolerance 1e-8 (T relative to its
# change from 300 K). The current I and the conductivity (writeSigma) are
# compared too, and the heating power integrated by volIntegrate.
# Must-fail control: the conductivity's slope -1.38e5 -> -1.2e5.
#
# The region meshes (blockMesh, splitMeshRegions -cellZones all,
# createNonConformalCouples) are stored with the reference.
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/cht/of14_electrical_heating_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_electrical_heating_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_electrical_heating_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14ElectricalHeating"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_ELECTRICAL_HEATING_TOL:-1e-8}
END=10
FLUID_NAMES="U p T@300 k omega nut alphat"
SOLID_NAMES="T@300 phi sigma I"
MESH="points faces owner neighbour boundary"
POWER="postProcessing/solid/volIntegrate(div((I*interpolate(phi))),region=solid)"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# OpenFOAM 14's banner: Vela reads the release from it.
banner() {
    cat <<'X'
/*--------------------------------*- C++ -*----------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Version:  14
     \\/     M anipulation  |
\*---------------------------------------------------------------------------*/
X
}

turbulence() {  # dir field value dimensions wall-type inlet-type
    { header volScalarField "$2"
      cat <<EOF
dimensions $4;
internalField uniform $3;
boundaryField
{
    inlet { type $6; value uniform $3; }
    outlet { type inletOutlet; inletValue uniform $3; value uniform $3; }
    "(top|fluidSolid.*)" { type $5; value uniform $3; }
    fluidNonCouple { type zeroGradient; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$1/0/fluid/$2"
}

setUp() {  # dir [conductivity slope]
    local c=$1 slope=${2:--1.38e5}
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
    base { type wall; faces ((0 1 5 4)); }
    positive { type wall; faces ((0 4 7 3)); }
    negative { type wall; faces ((1 2 6 5)); }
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
    { banner
      header dictionary controlDict
      cat <<EOF
regionSolvers { fluid fluid; solid solid; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
adjustTimeStep no;
cacheTemporaryObjects (div((I*interpolate(phi))));
functions
{
    // #includeFunc volIntegrate(region=solid, div((I*interpolate(phi)))), expanded
    "volIntegrate(div((I*interpolate(phi))),region=solid)"
    {
        type volFieldValue; libs ("libfieldFunctionObjects.so");
        writeControl timeStep; writeInterval 1; writeFields false; cellZone all;
        operation volIntegrate; region solid; fields (div((I*interpolate(phi))));
    }
}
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
    { header dictionary momentumTransport
      echo 'simulationType RAS; RAS { model kOmegaSST; turbulence on; }'; } > "$c/constant/fluid/momentumTransport"
    { header dictionary physicalProperties
      cat <<'EOF'
thermoType
{
    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 55.8; }
    equationOfState { rho 8000; }
    thermodynamics { Cv 450; hf 0; }
    transport { kappa 50; }
}
EOF
    } > "$c/constant/solid/physicalProperties"
    { header dictionary fvModels
      cat <<EOF
solidElectricalConduction
{
    type solidElectricalConduction;
    sigma { type fieldFunction; field T; function { type polynomial; coeffs (7.61e7 $slope); } }
    writeSigma yes;
}
EOF
    } > "$c/constant/solid/fvModels"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (1 0 0); }
    "(top|fluidSolid.*)" { type noSlip; }
    fluidNonCouple { type zeroGradient; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/fluid/U"
    turbulence "$c" k 0.0015 '[0 2 -2 0 0 0 0]' kqRWallFunction fixedValue
    turbulence "$c" omega 10 '[0 0 -1 0 0 0 0]' omegaWallFunction fixedValue
    turbulence "$c" nut 0 '[0 2 -1 0 0 0 0]' nutkWallFunction calculated
    turbulence "$c" alphat 0 '[1 -1 -1 0 0 0 0]' compressible::alphatWallFunction calculated
    { header volScalarField p
      cat <<'EOF'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 1e5;
boundaryField
{
    outlet { type fixedValue; value uniform 1e5; }
    "(inlet|top|fluidSolid.*)" { type fixedFluxPressure; value uniform 1e5; }
    fluidNonCouple { type zeroGradient; }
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
    outlet { type inletOutlet; inletValue uniform 300; value uniform 300; }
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
    base { type fixedValue; value uniform 300; }
    "(positive|negative|solidNonCouple)" { type zeroGradient; }
    "fluidSolid.*" { type coupledTemperature; value uniform 300; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/solid/T"
    { header volScalarField phi
      cat <<'EOF'
dimensions [1 2 -3 0 0 -1 0];
internalField uniform 0;
boundaryField
{
    positive { type fixedValue; value uniform 0.005; }
    negative { type fixedValue; value uniform -0.005; }
    "(base|solidNonCouple|fluidSolid.*)" { type zeroGradient; }
    "nonConformalError.*" { type nonConformalError; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/solid/phi"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,h) bounded Gauss upwind;
    div(phi,K) bounded Gauss upwind;
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
    } > "$c/system/fluid/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    rho { solver diagonal; }
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|h|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor yes; nCorrectors 2; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { U 0.5; h 0.7; k 0.7; omega 0.7; } }
EOF
    } > "$c/system/fluid/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/solid/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    e { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    phi { $e; }
}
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
        splitMeshRegions -cellZones all -overwrite > log.splitMeshRegions 2>&1 &&
        rm -f 0/cellToRegion 0/*/cellToRegion &&
        createNonConformalCouples -overwrite > log.createNonConformalCouples 2>&1 &&
        foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -n 20 "$WORK/ref"/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in U p T k omega nut alphat; do gzip -9 -n -c "$WORK/ref/$END/fluid/$f" > "$REF/fluid/$f.gz"; done
    for f in T phi sigma I; do gzip -9 -n -c "$WORK/ref/$END/solid/$f" > "$REF/solid/$f.gz"; done
    cp "$WORK/ref/$POWER"/*/volFieldValue.dat "$REF/power.dat"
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
        python3 "$FIELDS" "$1/$END/solid" "$WORK/reference/solid" "$TOL" $SOLID_NAMES &&
        python3 - "$1/$POWER"/*/volFieldValue.dat "$REF/power.dat" "$TOL" <<'EOF'
import sys
def last(p):
    rows = [l.split() for l in open(p) if l.strip() and not l.startswith("#")]
    return float(rows[-1][0]), float(rows[-1][1])
(ta, a), (tb, b) = last(sys.argv[1]), last(sys.argv[2])
rel = abs(a - b) / abs(b)
print(f"  heating power at {ta:g}: {a:.12e} (OpenFOAM {b:.12e}, rel {rel:.2e})")
sys.exit(0 if ta == tb and rel < float(sys.argv[3]) else 1)
EOF
}

rm -rf "$WORK/reference"
for r in fluid solid; do mkdir -p "$WORK/reference/$r"; done
for f in U p T k omega nut alphat; do gunzip -c "$REF/fluid/$f.gz" > "$WORK/reference/fluid/$f"; done
for f in T phi sigma I; do gunzip -c "$REF/solid/$f.gz" > "$WORK/reference/solid/$f"; done
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS solid electrical conduction"; else echo "FAIL solid electrical conduction"; fail=1; fi
setUp "$WORK/control" -1.2e5
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (conductivity slope -1.38e5 -> -1.2e5)"
fi
[ "$fail" = 0 ] && echo "== OpenFOAM 14 solid electrical conduction validation: PASS" ||
    { echo "== OpenFOAM 14 solid electrical conduction validation: FAIL"; exit 1; }

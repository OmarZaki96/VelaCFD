#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 foamMultiRun regions in an engine case
# (the pieces of multiRegion/CHT/engine2Valve2D before its first mesh
# swap) against stored OpenFOAM 13 results:
#   - an engine user time (controlDict userTime engine, rpm): time names,
#     the time step and the end time in crank-angle degrees (CAD);
#   - a solid region moving with solidBody sixDoFMotion, its translation a
#     `scale` Function1 with xScale (constant 1 [s/CAD]) of a
#     crankConnectingRodMotion taken from another file
#     ($../motion!piston);
#   - mapped walls between the regions with `method intersection` (14
#     solid faces against 20 fluid faces, the solid sliding along them):
#     the coupled temperatures area-weighted, the overlaps recomputed as
#     the solid moves;
#   - a non-buoyant fluid region (no p_rgh, no g file) whose inlet
#     temperature is a `table` with `format csv` and units ([CAD] [K]).
# Air (perfect gas, laminar) over a steel block heated from below, 20 steps
# of 0.5 CAD at 60 rpm, upwind, tight tolerances; tolerance 1e-8 (T
# relative to its change from 300 K).
# Must-fail controls: stroke 0.1 -> 0.3; the mapped walls without
# `method intersection` (nearest face).
#
# The region meshes (blockMesh -region) are stored with the reference.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_engine_regions_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_engine_regions_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_engine_regions_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationEngineRegions"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_ENGINE_REGIONS_TOL:-1e-8}
END=10
FLUID_NAMES="U p T@300"
SOLID_NAMES="T@300"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir [stroke] [method]
    local c=$1 stroke=${2:-0.1} method=${3-method intersection;}
    rm -rf "$c"
    mkdir -p "$c/0/fluid" "$c/0/solid" "$c/constant/fluid" "$c/constant/solid" "$c/system/fluid" "$c/system/solid"
    { header dictionary blockMeshDict
      cat <<EOF
convertToMeters 1;
vertices
(
    (0 0 0) (0.1 0 0) (0.1 0.02 0) (0 0.02 0)
    (0 0 0.01) (0.1 0 0.01) (0.1 0.02 0.01) (0 0.02 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) (20 8 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    top { type wall; faces ((3 7 6 2)); }
    fluidSolid
    {
        type mappedWall; neighbourRegion solid; neighbourPatch solidFluid; $method
        matchTolerance 1; // the solid slides along the fluid: centres differ
        faces ((0 1 5 4));
    }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/fluid/blockMeshDict"
    { header dictionary blockMeshDict
      cat <<EOF
convertToMeters 1;
vertices
(
    (0 -0.01 0) (0.1 -0.01 0) (0.1 0 0) (0 0 0)
    (0 -0.01 0.01) (0.1 -0.01 0.01) (0.1 0 0.01) (0 0 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) (14 4 1) simpleGrading (1 1 1) );
boundary
(
    heater { type wall; faces ((0 1 5 4)); }
    solidSides { type wall; faces ((0 4 7 3) (1 2 6 5)); }
    solidFluid
    {
        type mappedWall; neighbourRegion fluid; neighbourPatch fluidSolid; $method
        matchTolerance 1; // the solid slides along the fluid: centres differ
        faces ((3 7 6 2));
    }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/solid/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
regionSolvers { fluid fluid; solid solid; }
userTime { type engine; rpm 60; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.5;
writeControl timeStep; writeInterval 20; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSolution; echo 'PIMPLE { nOuterCorrectors 1; }'; } > "$c/system/fvSolution"
    # The piston motion, taken by the solid's mover from this file.
    { header dictionary motion
      echo "piston { type crankConnectingRodMotion; conRodLength 0.15; stroke $stroke; }"; } > "$c/constant/motion"
    { header dictionary dynamicMeshDict
      cat <<'EOF'
mover
{
    type motionSolver; motionSolver solidBody;
    // crankConnectingRodMotion is registered by the multiValveEngine library.
    libs ("libfvMotionSolvers.so" "libfvMeshMoversMultiValveEngine.so");
    cellZone all; solidBodyMotionFunction sixDoFMotion; CofG (0 0 0);
    translation
    {
        type scale;
        xScale constant 1 [s/CAD];
        scale { $../motion!piston; }
        value constant (1 0 0);
    }
    rotation zero;
}
EOF
    } > "$c/constant/solid/dynamicMeshDict"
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
      cat <<'EOF'
thermoType constSolidThermo;
rho { type uniform; value 8000; }
Cv { type uniform; value 450; }
kappa { type uniform; value 50; }
EOF
    } > "$c/constant/solid/physicalProperties"
    printf 'CAD,K\n0,300\n5,330\n10,320\n' > "$c/constant/inletT"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    "(top|fluidSolid)" { type noSlip; }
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
    "(inlet|top)" { type zeroGradient; }
    fluidSolid { type fixedFluxPressure; value uniform 1e5; }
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
    inlet
    {
        type uniformFixedValue;
        uniformValue
        {
            type table; format csv; file "constant/inletT"; nHeaderLine 1;
            units ([CAD] [K]); columns (0 1); mergeSeparators no;
        }
        value uniform 300;
    }
    outlet { type zeroGradient; }
    top { type zeroGradient; }
    fluidSolid { type coupledTemperature; value uniform 300; }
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
    solidFluid { type coupledTemperature; value uniform 300; }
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
    (cd "$WORK/ref" && blockMesh -region fluid > log.blockMesh.fluid 2>&1 &&
        blockMesh -region solid > log.blockMesh.solid 2>&1 &&
        foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -n 20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in U p T; do gzip -9 -n -c "$WORK/ref/$END/fluid/$f" > "$REF/fluid/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/$END/solid/T" > "$REF/solid/T.gz"
    gzip -9 -n -c "$WORK/ref/$END/solid/polyMesh/points" > "$REF/solid/points.gz"
    for r in fluid solid; do
        for f in $MESH; do gzip -9 -n -c "$WORK/ref/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir (meshes from the reference)
    for r in fluid solid; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
        # The stored boundary carries the method of the blockMeshDict.
        grep -q 'method intersection' "$1/system/$r/blockMeshDict" ||
            sed -i '/method *intersection;/d' "$1/constant/$r/polyMesh/boundary"
    done
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

# The moved solid points against OpenFOAM 13's (largest difference).
comparePoints() {  # case-points reference-points
    python3 - "$1" "$2" "$TOL" <<'PY'
import re, sys
def points(path):
    s = open(path).read()
    m = re.search(r"\n(\d+)\s*\n\(", s)
    n = int(m.group(1))
    v = re.findall(r"\(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)", s[m.end() - 1:])
    return [tuple(map(float, x)) for x in v[:n]]
a, b = points(sys.argv[1]), points(sys.argv[2])
d = max(max(abs(x - y) for x, y in zip(p, q)) for p, q in zip(a, b)) if len(a) == len(b) else float("inf")
print(f"  solid points: max |diff| = {d:.3e} (n {len(a)} / {len(b)})")
sys.exit(0 if d <= 0.1 * float(sys.argv[3]) else 1)
PY
}

compare() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/fluid" "$WORK/reference/fluid" "$TOL" $FLUID_NAMES &&
        python3 "$FIELDS" "$1/$END/solid" "$WORK/reference/solid" "$TOL" $SOLID_NAMES &&
        comparePoints "$1/$END/solid/polyMesh/points" "$WORK/reference/solid/points"
}

rm -rf "$WORK/reference"
for r in fluid solid; do mkdir -p "$WORK/reference/$r"; done
for f in U p T; do gunzip -c "$REF/fluid/$f.gz" > "$WORK/reference/fluid/$f"; done
gunzip -c "$REF/solid/T.gz" > "$WORK/reference/solid/T"
gunzip -c "$REF/solid/points.gz" > "$WORK/reference/solid/points"
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS engine regions"; else echo "FAIL engine regions"; fail=1; fi
control() {  # name label setUp-arguments...
    local name=$1 label=$2
    shift 2
    setUp "$WORK/$name" "$@"
    runVela "$WORK/$name"
    # Fields only: the points alone would catch a stroke change.
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/$name/$END/fluid" "$WORK/reference/fluid" "$TOL" $FLUID_NAMES > "$WORK/$name/compare.log" 2>&1; then
        cat "$WORK/$name/compare.log"
        echo "must-fail control PASSED: the comparison cannot see $label"; fail=1
    else
        grep FAILED "$WORK/$name/compare.log" | head -n 1
        echo "PASS must-fail control ($label)"
    fi
}
control control "stroke 0.1 -> 0.3" 0.3
control nearest "nearest-face mapped walls" 0.1 ""
[ "$fail" = 0 ] && echo "== foundation engine regions validation: PASS" ||
    { echo "== foundation engine regions validation: FAIL"; exit 1; }

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# createBaffles with controlDict `libs (thermalBaffleModels)`: the baffle
# conditions are built as their own classes and write their own form.
#   - compressible::thermalBaffle1D<hConstSolidThermoPhysics> on a wall
#     pair: mixed entries, mappedPatchBase entries, and on the owner side
#     (lower patch index) thickness, qs and the solid;
#   - compressible::thermalBaffle on a mappedWall pair: the first patch
#     naming the region writes the region model and extrudes the region
#     mesh constant/<region>/polyMesh (v2412: bottom names the fluid patch,
#     top and the fluid's slave patch get the offsets);
#   - the wall functions take their library form (v2412: blending).
# A synthetic case (box, two plane STL baffles written here, wall
# functions, a 4-layer region): every file of the case must match
#   - OpenFOAM v1912, run live (CI's OpenFOAM): same tokens and numbers
#     (compare_trees.py), and the createBaffles log from "Create mesh" on;
#   - OpenFOAM v2412: identical files and log, against the output v2412
#     wrote (stored gzipped in tests/utilities/data/createBafflesThermal2412;
#     CI has no v2412).
# Must-fail control: the region thickness 0.0100001 instead of 0.01 must
# FAIL against both. MAKE_REFERENCE=1 with v2412 sourced rewrites the
# reference.
#
# Usage: source <OpenFOAM v1912>/etc/bashrc;
#        tests/utilities/create_baffles_thermal_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "create_baffles_thermal_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: create_baffles_thermal_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/createBafflesThermal2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

banner() {  # version -> FoamFile banner line text
    printf '/*--------------------------------*- C++ -*----------------------------------*\\\n'
    printf '| =========                 |                                                 |\n'
    printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
    printf '|  \\\\    /   O peration     | Version:  %-38s|\n' "$1"
    printf '|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n'
    printf '|    \\\\/     M anipulation  |                                                 |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
}

header() {  # version class object [location]
    banner "$1"
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n' "$2"
    [ -n "${4:-}" ] && printf '    location    "%s";\n' "$4"
    printf '    object      %s;\n}\n\n' "$3"
}

stlPlane() {  # file name x y0 y1 z0 z1: a plane x = const as two triangles
    local f=$1 n=$2 x=$3 y0=$4 y1=$5 z0=$6 z1=$7
    {
        echo "solid $n"
        printf 'facet normal 1 0 0\nouter loop\nvertex %s %s %s\nvertex %s %s %s\nvertex %s %s %s\nendloop\nendfacet\n' \
            "$x" "$y0" "$z0" "$x" "$y1" "$z0" "$x" "$y1" "$z1"
        printf 'facet normal 1 0 0\nouter loop\nvertex %s %s %s\nvertex %s %s %s\nvertex %s %s %s\nendloop\nendfacet\n' \
            "$x" "$y0" "$z0" "$x" "$y1" "$z1" "$x" "$y0" "$z1"
        echo "endsolid $n"
    } > "$f"
}

wallField() {  # name class dims internal wall-entry inlet outlet [extra baffle entries]
    local n=$1 cls=$2 dims=$3 in=$4 wall=$5 inlet=$6 outlet=$7
    header "$VERSION" "$cls" "$n" 0
    cat << EOF
dimensions      $dims;

internalField   uniform $in;

boundaryField
{
    floor { $wall }
    ceiling { $wall }
    inlet { $inlet }
    outlet { $outlet }
    sides { type empty; }
}
EOF
}

makeCase() {  # dir version thickness
    local c=$1 t=$3
    VERSION=$2
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant/triSurface" "$c/0/include"
    header "$VERSION" dictionary controlDict system > "$c/system/controlDict"
    cat >> "$c/system/controlDict" << 'EOF'
application     buoyantSimpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         10;
deltaT          1;
writeControl    timeStep;
writeInterval   10;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;
libs            (thermalBaffleModels);
EOF
    header "$VERSION" dictionary blockMeshDict system > "$c/system/blockMeshDict"
    cat >> "$c/system/blockMeshDict" << 'EOF'
vertices ((0 0 0) (1 0 0) (1 0.4 0) (0 0.4 0) (0 0 0.05) (1 0 0.05) (1 0.4 0.05) (0 0.4 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (25 10 1) simpleGrading (1 1 1));
boundary
(
    floor { type wall; faces ((1 5 4 0)); }
    ceiling { type wall; faces ((3 7 6 2)); }
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    sides { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    for d in fvSchemes fvSolution; do
        header "$VERSION" dictionary "$d" system > "$c/system/$d"
    done
    cat >> "$c/system/fvSchemes" << 'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    echo 'SIMPLE { }' >> "$c/system/fvSolution"
    # The region the 3-D baffle builds: its schemes, solution and fields.
    mkdir -p "$c/system/sheetRegion" "$c/0/sheetRegion"
    header "$VERSION" dictionary fvSchemes system/sheetRegion > "$c/system/sheetRegion/fvSchemes"
    cat >> "$c/system/sheetRegion/fvSchemes" << 'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    header "$VERSION" dictionary fvSolution system/sheetRegion > "$c/system/sheetRegion/fvSolution"
    cat >> "$c/system/sheetRegion/fvSolution" << 'EOF'
solvers { h { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0; } }
nNonOrthCorr 0;
EOF
    header "$VERSION" volScalarField T 0/sheetRegion > "$c/0/sheetRegion/T"
    cat >> "$c/0/sheetRegion/T" << 'EOF'
dimensions      [0 0 0 1 0 0 0];

internalField   uniform 310;

boundaryField
{
    bottom { type compressible::thermalBaffle; kappaMethod solidThermo; value uniform 310; }
    top { type compressible::thermalBaffle; kappaMethod solidThermo; value uniform 310; }
    side { type zeroGradient; }
}
EOF
    header "$VERSION" volScalarField p 0/sheetRegion > "$c/0/sheetRegion/p"
    cat >> "$c/0/sheetRegion/p" << 'EOF'
dimensions      [1 -1 -2 0 0 0 0];

internalField   uniform 100000;

boundaryField
{
    ".*" { type calculated; value uniform 100000; }
}
EOF
    stlPlane "$c/constant/triSurface/sheet1D.stl" sheet1D 0.3 -0.01 0.21 -0.01 0.06
    stlPlane "$c/constant/triSurface/sheet3D.stl" sheet3D 0.62 0.19 0.41 -0.01 0.06
    header "$VERSION" dictionary createBafflesDict system > "$c/system/createBafflesDict"
    cat >> "$c/system/createBafflesDict" << EOF
internalFacesOnly true;
baffles
{
    sheetThin
    {
        type        searchableSurface;
        surface     triSurfaceMesh;
        name        sheet1D.stl;
        patchPairs
        {
            type            wall;
            patchFields
            {
                #include "<case>/0/include/walls"
                T
                {
                    type            compressible::thermalBaffle1D<hConstSolidThermoPhysics>;
                    thickness       uniform 0.002;
                    qs              uniform 40;
                    transport { kappa 3.5; }
                    thermodynamics { Hf 0; Cp 450; }
                    equationOfState { rho 7800; }
                    specie { molWeight 50; }
                    value           uniform 305;
                }
            }
        }
    }
    sheetThick
    {
        type        searchableSurface;
        surface     triSurfaceMesh;
        name        sheet3D.stl;
        patchPairs
        {
            type            mappedWall;
            sampleMode      nearestPatchFace;
            sameGroup       off;
            patchFields
            {
                #include "<case>/0/include/walls"
                T
                {
                    type            compressible::thermalBaffle;
                    kappaMethod     fluidThermo;
                    value           uniform 310;
                    region          sheetRegion;
                    active          yes;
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
                        specie { molWeight 30; }
                        transport { kappa 0.2; }
                        thermodynamics { Hf 0; Cp 900; }
                        equationOfState { rho 1200; }
                    }
                    radiation
                    {
                        radiationModel  opaqueSolid;
                        absorptionEmissionModel none;
                        scatterModel    none;
                        transmissivityModel none;
                    }
                    extrudeModel    linearNormal;
                    nLayers         4;
                    expansionRatio  1;
                    columnCells     false;
                    linearNormalCoeffs { thickness $t; }
                }
            }
        }
    }
}
EOF
    header "$VERSION" dictionary walls > "$c/0/include/walls"
    cat >> "$c/0/include/walls" << 'EOF'
alphat { type compressible::alphatWallFunction; value uniform 0; }
epsilon { type epsilonWallFunction; value uniform 0.02; }
k { type kqRWallFunction; value uniform 0.03; }
nut { type nutkWallFunction; value uniform 0; }
p { type calculated; value uniform 100000; }
p_rgh { type fixedFluxPressure; }
U { type fixedValue; value uniform (0 0 0); }
EOF
    wallField T volScalarField '[0 0 0 1 0 0 0]' 300 'type zeroGradient;' \
        'type fixedValue; value uniform 300;' 'type inletOutlet; inletValue uniform 300; value uniform 300;' > "$c/0/T"
    wallField U volVectorField '[0 1 -1 0 0 0 0]' '(0.2 0 0)' 'type noSlip;' \
        'type fixedValue; value uniform (0.2 0 0);' 'type zeroGradient;' > "$c/0/U"
    wallField p volScalarField '[1 -1 -2 0 0 0 0]' 100000 'type calculated; value uniform 100000;' \
        'type calculated; value uniform 100000;' 'type calculated; value uniform 100000;' > "$c/0/p"
    wallField p_rgh volScalarField '[1 -1 -2 0 0 0 0]' 100000 'type fixedFluxPressure;' \
        'type fixedFluxPressure;' 'type fixedValue; value uniform 100000;' > "$c/0/p_rgh"
    wallField alphat volScalarField '[1 -1 -1 0 0 0 0]' 0 'type compressible::alphatWallFunction; value uniform 0;' \
        'type calculated; value uniform 0;' 'type calculated; value uniform 0;' > "$c/0/alphat"
    wallField nut volScalarField '[0 2 -1 0 0 0 0]' 0 'type nutkWallFunction; value uniform 0;' \
        'type calculated; value uniform 0;' 'type calculated; value uniform 0;' > "$c/0/nut"
    wallField k volScalarField '[0 2 -2 0 0 0 0]' 0.03 'type kqRWallFunction; value uniform 0.03;' \
        'type fixedValue; value uniform 0.03;' 'type zeroGradient;' > "$c/0/k"
    wallField epsilon volScalarField '[0 2 -3 0 0 0 0]' 0.02 'type epsilonWallFunction; value uniform 0.02;' \
        'type fixedValue; value uniform 0.02;' 'type zeroGradient;' > "$c/0/epsilon"
}

logBody() { sed -n '/^Create mesh/,$p' "$1"; }

runCase() {  # dir version thickness tool... -> case meshed and baffled
    local c=$1 v=$2 t=$3
    shift 3
    makeCase "$c" "$v" "$t"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    (cd "$c" && "$@" createBaffles -overwrite > log.createBaffles 2>&1)
}

bundle() {  # case dir -> bundle file and .log
    python3 "$HERE/case_bundle.py" "$1" "$2" .
    logBody "$1/log.createBaffles" > "$2.log"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v createBaffles > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    runCase "$WORK/ref2412" v2412 0.01 env
    rm -rf "${REF:?}" && mkdir -p "$REF"
    bundle "$WORK/ref2412" "$WORK/ref2412.bundle"
    gzip -9n -c "$WORK/ref2412.bundle" > "$REF/case.gz"
    gzip -9n -c "$WORK/ref2412.bundle.log" > "$REF/case.log.gz"
    echo "reference written to $REF"
    exit 0
fi

command -v createBaffles > /dev/null || { echo "OpenFOAM is not sourced (createBaffles not found)"; exit 1; }
fail=0

compare1912() {  # vela case, openfoam case -> 0 when they match
    python3 "$HERE/compare_trees.py" "$2" "$1" log.blockMesh log.createBaffles > "$1.cmp" 2>&1 || return 1
    cmp -s <(logBody "$2/log.createBaffles") <(logBody "$1/log.createBaffles") || return 1
}

compare2412() {  # vela case -> 0 when identical to the reference
    bundle "$1" "$1.bundle"
    cmp -s <(gunzip -c "$REF/case.gz") "$1.bundle" && cmp -s <(gunzip -c "$REF/case.log.gz") "$1.bundle.log"
}

echo "== OpenFOAM v1912 (live)"
runCase "$WORK/of1912" v1912 0.01 env
runCase "$WORK/vela1912" v1912 0.01 "$BUILD/vela"
if compare1912 "$WORK/vela1912" "$WORK/of1912"; then echo "PASS v1912"; else
    echo "FAIL v1912"; cat "$WORK/vela1912.cmp"; diff <(logBody "$WORK/of1912/log.createBaffles") \
        <(logBody "$WORK/vela1912/log.createBaffles") | head -20 || true; fail=1; fi

echo "== OpenFOAM v2412 (stored)"
runCase "$WORK/vela2412" v2412 0.01 "$BUILD/vela"
if compare2412 "$WORK/vela2412"; then echo "PASS v2412"; else
    echo "FAIL v2412"; diff <(gunzip -c "$REF/case.gz") "$WORK/vela2412.bundle" | head -20 || true; fail=1; fi

echo "== must-fail control (region thickness 0.0100001)"
runCase "$WORK/ctl1912" v1912 0.0100001 "$BUILD/vela"
runCase "$WORK/ctl2412" v2412 0.0100001 "$BUILD/vela"
if compare1912 "$WORK/ctl1912" "$WORK/of1912" || compare2412 "$WORK/ctl2412"; then
    echo "must-fail control PASSED: the comparison cannot see the thickness"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== createBafflesThermal validation: PASS"; else
    echo "== createBafflesThermal validation: FAIL"; exit 1; fi

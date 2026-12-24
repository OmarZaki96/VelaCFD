#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's outletMappedUniformInlet form (the
# lagrangian/reactingParcelFoam/airRecirculationRoom tutorial's): an
# `outlets` dictionary of outlet patches, each with an optional offset,
# fraction and timeDelay (Function1s of time), and an optional uniformValue
# added to the sum. Once per time step each outlet stores its flux average
# times fraction plus offset (its area average when no flux leaves it) at
# t + timeDelay; the inlet is the sum, over the outlets whose first stored
# time has come, of the stored values interpolated at t, plus uniformValue.
# The case is a 2-D channel (scalarTransportFoam, 30 steps) whose inlet T
# maps two outlets: outletA with fraction 0.9, offset 5 and a 1.5-step
# delay (values between stored times, the start before the first one has
# come), outletB with fraction 0.5 and an offset table, plus a uniformValue
# table. The Ubuntu OpenFOAM v1912 that CI installs has no such form, so the
# fields are compared with what OpenFOAM v2412 computed for the same case,
# stored gzipped in data/v2412OutletMappedInlet (17 digits).
# Must-fail controls: outletA's offset 1% higher, and its delay 1 step in
# place of 1.5, must FAIL against the reference; a non-empty mapField (a
# restart with delayed values) must be refused.
#
# MAKE_REFERENCE=1 with OF2412RUN="<runner>" (runs `<runner> <case dir>
# <cmd>` in an OpenFOAM v2412 environment) rewrites the reference.
#
# Usage: tests/solvers/v2412_outlet_mapped_inlet_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_outlet_mapped_inlet_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_outlet_mapped_inlet_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412OutletMappedInlet"
FIELDS="$HERE/compare_fields.py"
END=0.3
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

header() {  # <class> <object>
    cat <<EOT
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       $1;
    object      $2;
}
EOT
}

makeCase() {  # <dir> [outletA offset] [outletA delay] [mapField entry]
    local c=$1 off=${2:-5} delay=${3:-0.015} map=${4:-}
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary controlDict; cat <<EOT
application     scalarTransportFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         $END;
deltaT          0.01;
writeControl    timeStep;
writeInterval   30;
purgeWrite      0;
writeFormat     ascii;
writePrecision  17;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
EOT
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict; cat <<'EOT'
scale 1;
vertices
(
    (0 0 0) (2 0 0) (2 0.25 0) (0 0.25 0) (0 0 0.1) (2 0 0.1) (2 0.25 0.1) (0 0.25 0.1)
    (2 0.5 0) (0 0.5 0) (2 0.5 0.1) (0 0.5 0.1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (40 5 1) simpleGrading (1 1 1)
    hex (3 2 8 9 7 6 10 11) (40 6 1) simpleGrading (1 1.5 1)
);
boundary
(
    inlet { type patch; faces ((0 4 7 3) (3 7 11 9)); }
    outletA { type patch; faces ((1 2 6 5)); }
    outletB { type patch; faces ((2 8 10 6)); }
    walls { type wall; faces ((0 1 5 4) (9 11 10 8)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (3 9 8 2) (7 6 10 11)); }
);
EOT
    } > "$c/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'EOT'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,T) Gauss linearUpwind grad(T); }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOT
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; cat <<'EOT'
solvers { T { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 1000; } }
SIMPLE { nNonOrthogonalCorrectors 0; }
EOT
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo "DT              0.01;"; } > "$c/constant/transportProperties"
    { header volVectorField U; cat <<'EOT'
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (1 0.02 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outletA { type zeroGradient; }
    outletB { type zeroGradient; }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
EOT
    } > "$c/0/U"
    { header volScalarField T; cat <<EOT
dimensions      [0 0 0 1 0 0 0];
internalField   uniform 300;
boundaryField
{
    inlet
    {
        type            outletMappedUniformInlet;
        outlets
        {
            outletA
            {
                offset          $off;
                fraction        0.9;
                timeDelay       $delay;
                $map
            }
            outletB
            {
                offset          table ((0 1) (0.3 4));
                fraction        0.5;
            }
        }
        uniformValue    table ((0 25) (0.3 15));
        value           uniform 320;
    }
    outletA { type zeroGradient; }
    outletB { type zeroGradient; }
    walls { type fixedValue; value uniform 290; }
    frontAndBack { type empty; }
}
EOT
    } > "$c/0/T"
    if [ -n "$MAKE_REFERENCE" ]; then
        chmod -R a+rwX "$c"
        $OF2412RUN "$c" blockMesh > "$c/log.blockMesh" 2>&1 || { echo "blockMesh failed in $c"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
    fi
}

if [ -n "$MAKE_REFERENCE" ]; then
    c="$WORK/reference"
    makeCase "$c"
    $OF2412RUN "$c" scalarTransportFoam > "$c/log.run" 2>&1 || { echo "OpenFOAM failed in $c"; tail -20 "$c/log.run"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    gzip -9 -n -c "$c/$END/T" > "$REF/T.gz"
    echo "reference written to $REF"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
gunzip -c "$REF/T.gz" > "$ref/T"

compare() {  # <case dir>
    python3 "$FIELDS" "$1/$END" "$ref" 1e-10 T@300
}

runVela() {  # <case dir>
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
echo "== channel, inlet T a v2412 outletMappedUniformInlet of two outlets (scalarTransportFoam), 30 steps, against stored OpenFOAM v2412 results"
c="$WORK/run"
makeCase "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

control() {  # <label> <makeCase arguments after the dir...>
    local label=$1 c="$WORK/control"
    shift
    makeCase "$c" "$@"
    runVela "$c"
    if compare "$c" > /dev/null; then
        echo "  $label: the field matches the reference  FAILED"
        fail=1
    else
        echo "  $label: the field differs from the reference, as it should"
    fi
}
control "outletA offset 1% higher" 5.05
control "outletA delay 1 step in place of 1.5" 5 0.01

c="$WORK/restart"
makeCase "$c" 5 0.015 "mapField (1 2); mapTime (0 0.01);"
if (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1); then
    echo "  a non-empty mapField: ran  FAILED"
    fail=1
elif grep -q "a non-empty mapField" "$c/log.vela"; then
    echo "  a non-empty mapField: refused by name, as it should"
else
    echo "  a non-empty mapField: wrong failure  FAILED"
    tail -5 "$c/log.vela"
    fail=1
fi

[ $fail -eq 0 ] && echo "v2412 outletMappedUniformInlet: matches OpenFOAM v2412" ||
    { echo "v2412 outletMappedUniformInlet: FAILED"; exit 1; }

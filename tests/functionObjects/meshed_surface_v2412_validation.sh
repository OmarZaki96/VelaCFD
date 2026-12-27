#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's meshedSurface sampling and
# surfaceFieldValue weightFields, against stored output of OpenFOAM v2412
# (tests/functionObjects/data/meshedSurfaceV2412, 17 digits; rhoSimpleFoam
# squareBend samples an oversized surface this way). The case: pisoFoam
# kEpsilon in a 0.1 x 0.1 x 0.01 lid-driven cavity (20 x 20 cells), 3 steps,
# and:
#   surfaces (raw) of a triangulated plane twice the cavity's size through
#   its middle: meshedSurface with source cells, maxDistance and
#   defaultValue (faces farther than maxDistance from every cell centre
#   take the default, zero for fields without one), face values and point
#   values (interpolate true: v2412's point scheme defaults to cellPoint);
#   surfaceFieldValue weightedAreaAverage with weightFields (k epsilon none)
#   (the product of the scalar weights).
# Surface files and the table must agree within 1e-9 of their largest value.
# Must-fail control: maxDistance 0.02 -> 0.03 must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/meshed_surface_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "meshed_surface_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: meshed_surface_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/meshedSurfaceV2412"
TOL=${VELA_FO_TOL:-1e-9}
END=0.015
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

header() {
    cat <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
\\*---------------------------------------------------------------------------*/
EOF
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

turbField() {  # case name class dimensions value wall
    { header "$3" "$2"
      cat <<EOF
dimensions $4;
internalField uniform $5;
boundaryField
{
    "(movingWall|fixedWalls)" { $6 }
    frontAndBack { type empty; }
}
EOF
    } > "$1/0/$2"
}

# A 10 x 10 grid of quads (two triangles each) over -0.05..0.15 in x and y
# at z = 0.005.
writeObj() {
    python3 - "$1" <<'EOF'
import sys
n = 10
with open(sys.argv[1], 'w') as f:
    for j in range(n + 1):
        for i in range(n + 1):
            f.write('v %.17g %.17g 0.005\n' % (-0.05 + 0.2 * i / n, -0.05 + 0.2 * j / n))
    for j in range(n):
        for i in range(n):
            a = j * (n + 1) + i + 1
            b, c, d = a + 1, a + n + 2, a + n + 1
            f.write('f %d %d %d\nf %d %d %d\n' % (a, b, c, a, c, d))
EOF
}

makeCase() {  # dir maxDistance
    local c=$1 md=$2
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant/triSurface" "$c/system"
    writeObj "$c/constant/triSurface/plane.obj"
    { header dictionary blockMeshDict
      cat <<'EOF'
scale 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application pisoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.005;
writeControl timeStep; writeInterval 3; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    sampleMesh
    {
        type surfaces; libs (sampling); writeControl writeTime; surfaceFormat raw;
        formatOptions { raw { precision 17; } }
        fields (p U k);
        surfaces
        {
            meshed { type meshedSurface; surface plane.obj; source cells; maxDistance $md;
                defaultValue { p 7; U (1 2 3); } }
            meshedPoints { \$meshed; interpolate true; }
        }
    }
    wallAverage
    {
        type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch; name movingWall;
        operation weightedAreaAverage; weightField k; weightFields (k epsilon none); fields (p k);
        writeFields false; surfaceFormat vtk; formatOptions { default { verbose true; } }
        writePrecision 17; writeControl timeStep; writeInterval 1;
    }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss limitedLinearV 1;
    div(phi,k) Gauss limitedLinear 1;
    div(phi,epsilon) Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo "transportModel Newtonian; nu 1e-05;"; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      echo "simulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs on; }"; } \
        > "$c/constant/turbulenceProperties"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type fixedValue; value uniform (1 0 0); }
    fixedWalls { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    "(movingWall|fixedWalls)" { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
    turbField "$c" k volScalarField "[0 2 -2 0 0 0 0]" 0.00325 "type kqRWallFunction; value uniform 0.00325;"
    turbField "$c" epsilon volScalarField "[0 2 -3 0 0 0 0]" 0.000765 \
        "type epsilonWallFunction; value uniform 0.000765;"
    turbField "$c" nut volScalarField "[0 2 -1 0 0 0 0]" 0 "type nutkWallFunction; value uniform 0;"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 0.02
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    cp -r "$of/postProcessing/sampleMesh" "$of/postProcessing/wallAverage" "$REF/"
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . -strict > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

# Every reference file (raw surfaces and the table): the same layout and
# numbers within TOL of the file's largest magnitude.
compareAll() {  # case
    python3 - "$1/postProcessing" "$REF" "$TOL" <<'EOF'
import re, sys
from pathlib import Path
NUM = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')
got, ref, tol = Path(sys.argv[1]), Path(sys.argv[2]), float(sys.argv[3])
bad = 0
for r in sorted(p for p in ref.rglob('*') if p.is_file()):
    g = got / r.relative_to(ref)
    if not g.is_file():
        print('  missing', g); bad += 1; continue
    ra = [l for l in r.read_text().splitlines()]
    ga = [l for l in g.read_text().splitlines()]
    rh = [l for l in ra if l.startswith('#')]
    gh = [l for l in ga if l.startswith('#')]
    rv = [float(x) for l in ra if not l.startswith('#') for x in NUM.findall(l)]
    gv = [float(x) for l in ga if not l.startswith('#') for x in NUM.findall(l)]
    if [h.split() for h in rh] != [h.split() for h in gh] or len(rv) != len(gv):
        print('  layout differs:', r.relative_to(ref)); bad += 1; continue
    scale = max([abs(x) for x in rv] + [1e-300])
    d = max([abs(a - b) for a, b in zip(rv, gv)] + [0.0]) / scale
    print('  %-50s rel %.2e %s' % (r.relative_to(ref), d, 'OK' if d <= tol else 'FAILED'))
    bad += d > tol
sys.exit(1 if bad else 0)
EOF
}

fail=0
c=$WORK/cavity
makeCase "$c" 0.02
runCase "$c" || fail=1
if [ $fail = 0 ]; then
    echo "-- postProcessing"
    compareAll "$c" || fail=1
fi
echo "-- must-fail control (maxDistance 0.03)"
ctl=$WORK/control
makeCase "$ctl" 0.03
if runCase "$ctl" && ! compareAll "$ctl" > /dev/null; then
    echo "  must-fail control: detected (as required)"
else
    echo "  must-fail control NOT detected"; fail=1
fi
if [ $fail = 0 ]; then
    echo "== meshedSurface v2412 validation: PASS"
else
    echo "== meshedSurface v2412 validation: FAILED"; exit 1
fi

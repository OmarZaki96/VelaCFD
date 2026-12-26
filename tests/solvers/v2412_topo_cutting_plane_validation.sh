#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's default cuttingPlane, isoSurface and
# distanceSurface algorithm (isoMethod topo), which OpenFOAM v1912 (CI's) does not have: marching
# tetrahedra over the face-triangle/cell-centre decomposition, cut points
# snapped to an edge end within 1% of the edge, and each cell's triangles
# merged into the polygons of their outer loops (regularise diagcell, the
# default, also drops the points cut on face diagonals; cell keeps them;
# none keeps the triangles). The surfaces are sampled from fields OpenFOAM
# v2412 computed (stored in tests/solvers/data/v2412TopoCuttingPlane with
# its surfaces and surfaceFieldValue output, 17 digits), with the solver's
# -postProcess, so only the cutting and sampling are compared.
#
# The case: a 2-D 0.1 x 0.1 m lid-driven box (20 x 20 graded cells,
# icoFoam), 2 steps of 0.005 s. Six cuttingPlanes in the raw format (cell
# values and, with interpolate, cellPoint point values; offsets; bounds;
# regularise none and cell; snap false), four isoSurfaces of p (isoValues,
# bounds, regularise none and cell, isoSurfaceTopo), four distanceSurfaces
# (a closed polyhedron at distance 0 and unsigned 0.003, a tilted open
# surface at 0.002 and -0.001) and surfaceFieldValue
# (areaIntegrate(p), areaNormalIntegrate(U)) on two sampled cuttingPlanes,
# within 1e-12 of the largest reference magnitude.
# Must-fail control: plane a with regularise none (triangles) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_topo_cutting_plane_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_topo_cutting_plane_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_topo_cutting_plane_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412TopoCuttingPlane"
TOL=${VELA_TOPO_TOL:-1e-12}
END=0.01
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <regularise of plane a>
    local c=$1 ra=$2
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { hdr dictionary blockMeshDict; cat <<'X'
convertToMeters 0.1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (2 0.5 1));
boundary
(
    lid { type wall; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { hdr dictionary controlDict; cat <<X
application icoFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime $END;
deltaT 0.005; writeControl timeStep; writeInterval 2; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    cuts
    {
        type surfaces; libs (sampling); writeControl timeStep; writeInterval 2;
        surfaceFormat raw; fields (p U); interpolationScheme cellPoint;
        surfaces
        {
            a { type cuttingPlane; point (0.031 0.047 0.005); normal (1 0.4 0.2); interpolate false; regularise $ra; }
            b { type cuttingPlane; point (0.05 0.05 0.005); normal (0 1 0); interpolate true; }
            c { type cuttingPlane; point (0.06 0.02 0.003); normal (0.3 1 0.5); interpolate true; regularise none; }
            d
            {
                type cuttingPlane; point (0.04 0.04 0.005); normal (-1 1 0); interpolate false;
                bounds (0.01 0.01 -1) (0.08 0.09 1); offsets (0 0.01);
            }
            e { type cuttingPlane; point (0.06 0.02 0.003); normal (0.3 1 0.5); interpolate false; regularise cell; }
            f { type cuttingPlane; point (0.06 0.02 0.003); normal (0.3 1 0.5); interpolate false; snap false; }
        }
    }
    isos
    {
        type surfaces; libs (sampling); writeControl timeStep; writeInterval 2;
        surfaceFormat raw; fields (p U); interpolationScheme cellPoint;
        surfaces
        {
            i1 { type isoSurface; isoField p; isoValue 0; interpolate true; }
            i2
            {
                type isoSurface; isoField p; isoValues (-0.05 0.05); interpolate false;
                bounds (0.01 0.01 -1) (0.09 0.08 1);
            }
            i3 { type isoSurface; isoField p; isoValue 0.02; interpolate false; regularise none; }
            i4 { type isoSurfaceTopo; isoField p; isoValue -0.02; interpolate true; regularise cell; }
        }
    }
    dists
    {
        type surfaces; libs (sampling); writeControl timeStep; writeInterval 2;
        surfaceFormat raw; fields (p U); interpolationScheme cellPoint;
        surfaces
        {
            d1 { type distanceSurface; surfaceType triSurfaceMesh; surfaceName ball.obj; distance 0; interpolate false; }
            d2
            {
                type distanceSurface; surfaceType triSurfaceMesh; surfaceName tilt.stl; distance 0.002; signed true;
                interpolate true;
            }
            d3
            {
                type distanceSurface; surfaceType triSurfaceMesh; surfaceName tilt.stl; distance -0.001;
                interpolate false; regularise cell;
            }
            d4
            {
                type distanceSurface; surfaceType triSurfaceMesh; surfaceName ball.obj; distance 0.003; signed false;
                interpolate false;
            }
        }
    }
    flowA
    {
        type surfaceFieldValue; libs (fieldFunctionObjects); writeControl timeStep; writeInterval 1;
        regionType sampledSurface; name a;
        sampledSurfaceDict { type cuttingPlane; point (0.031 0.047 0.005); normal (1 0.4 0.2); }
        operation areaIntegrate; fields (p); writeFields false;
    }
    flowC
    {
        type surfaceFieldValue; libs (fieldFunctionObjects); writeControl timeStep; writeInterval 1;
        regionType sampledSurface; name c;
        sampledSurfaceDict { type cuttingPlane; point (0.06 0.02 0.003); normal (0.3 1 0.5); }
        operation areaNormalIntegrate; fields (U); writeFields false;
    }
}
X
    } > "$c/system/controlDict"
    { hdr dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
X
    } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; }
    pFinal { $p; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
X
    } > "$c/system/fvSolution"
    { hdr dictionary transportProperties; echo "nu 0.01;"; } > "$c/constant/transportProperties"
    mkdir -p "$c/constant/triSurface"
    cat > "$c/constant/triSurface/tilt.stl" <<'X'
solid tilt
facet normal 0 0 1
outer loop
vertex -0.1 -0.1 0.0
vertex 0.2 -0.1 0.01
vertex 0.2 0.2 0.003
endloop
endfacet
facet normal 0 0 1
outer loop
vertex -0.1 -0.1 0.0
vertex 0.2 0.2 0.003
vertex -0.1 0.2 0.008
endloop
endfacet
endsolid tilt
X
    cat > "$c/constant/triSurface/ball.obj" <<'X'
v 0.05 0.05 -0.05
v 0.09 0.05 0.005
v 0.05 0.09 0.005
v 0.01 0.05 0.005
v 0.05 0.01 0.005
v 0.05 0.05 0.06
f 1 2 3
f 1 3 4
f 1 4 5
f 1 5 2
f 6 3 2
f 6 4 3
f 6 5 4
f 6 2 5
X
    { hdr volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { lid { type zeroGradient; } walls { type zeroGradient; } frontAndBack { type empty; } }
X
    } > "$c/0/p"
    { hdr volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    lid { type fixedValue; value uniform (1 0 0); }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
X
    } > "$c/0/U"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" diagcell
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && icoFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/fields" "$REF/cuts" "$REF/isos" "$REF/dists" "$REF/flowA" "$REF/flowC"
    for f in U p phi; do cp "$of/$END/$f" "$REF/fields/"; done
    cp "$of/postProcessing/cuts/$END/"*.raw "$REF/cuts/"
    cp "$of/postProcessing/isos/$END/"*.raw "$REF/isos/"
    cp "$of/postProcessing/dists/$END/"*.raw "$REF/dists/"
    cp "$of/postProcessing/flowA/0/surfaceFieldValue.dat" "$REF/flowA/"
    cp "$of/postProcessing/flowC/0/surfaceFieldValue.dat" "$REF/flowC/"
    echo "references written to $REF"
    exit 0
fi

# Rows of numbers of two files, within TOL of the largest reference
# magnitude of each column (at least 1e-3 of the file's; surfaceFieldValue: the end time's row; the
# reference also holds the first step's).
compareTables() {  # <vela file> <reference file> [last: the last rows only]
    python3 - "$1" "$2" "$TOL" "${3:-}" <<'PY'
import sys
def rows(p):
    out = []
    for line in open(p):
        if not line.strip() or line.startswith('#'):
            continue
        out.append([float(x) for x in line.split()])
    return out
a, r, tol = rows(sys.argv[1]), rows(sys.argv[2]), float(sys.argv[3])
if sys.argv[4] == "last":
    a, r = a[-1:], r[-1:]
name = sys.argv[2].split('/')[-2] + '/' + sys.argv[2].split('/')[-1]
if len(a) != len(r) or any(len(x) != len(y) for x, y in zip(a, r)):
    print(f"  {name}: {len(a)} rows, reference {len(r)}  FAILED")
    sys.exit(1)
worst = 0.0
top = max([1e-300] + [abs(v) for y in r for v in y])
for j in range(len(r[0]) if r else 0):
    scale = max(abs(y[j]) for y in r)
    scale = max(scale, 1e-3 * top)  # p on its 0 iso-surface is round-off
    worst = max([worst] + [abs(x[j] - y[j]) / scale for x, y in zip(a, r)])
ok = worst <= tol
print(f"  {name}: {len(r)} rows, rel {worst:.2e}" + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}

runCase() {  # <dir>
    local c=$1
    mkdir -p "$c/$END"
    cp "$REF/fields/"* "$c/$END/"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" -case . -postProcess -latestTime -strict > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

compareAll() {  # <dir>
    local c=$1 bad=0 f
    for f in "$REF/cuts/"*.raw "$REF/isos/"*.raw "$REF/dists/"*.raw; do
        compareTables "$c/postProcessing/$(basename "$(dirname "$f")")/$END/$(basename "$f")" "$f" || bad=1
    done
    for f in flowA flowC; do
        compareTables "$(ls "$c/postProcessing/$f/"*/surfaceFieldValue.dat)" "$REF/$f/surfaceFieldValue.dat" last || bad=1
    done
    return $bad
}

fail=0
c=$WORK/case
makeCase "$c" diagcell
if runCase "$c"; then
    compareAll "$c" || fail=1
else
    fail=1
fi
ctl=$WORK/control
makeCase "$ctl" none
if runCase "$ctl"; then
    if compareAll "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (plane a regularise none) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (plane a regularise none): FAIL as required"
    fi
else
    fail=1
fi
if [ $fail = 0 ]; then
    echo "v2412 topo cuttingPlane/isoSurface/distanceSurface validation: PASS"
else
    echo "v2412 topo cuttingPlane/isoSurface/distanceSurface validation: FAIL"
    exit 1
fi

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 forms that the NACA4412 LES tutorial
# uses: SpalartAllmarasDDES with `shielding ZDES2020` (the ZDES mode 2
# shielding, which needs the wall normals), wallDist exactDistance with
# nRequired (the unit normal of each cell's nearest wall triangle), and the
# DEShybrid scheme's optional nut limiter (the GAM extension, here 10).
# OpenFOAM v1912, which CI installs, has none of them, so the results are
# compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/zdes2412 (17 digits).
#
# Case: a 2-D channel 2 x 0.5 (40 x 16 cells, graded towards both walls)
# with a circular-arc bump on the lower wall, non-uniform start fields
# (U, p, nuTilda vary from cell to cell), pimpleFoam with
# SpalartAllmarasDDES (ZDES2020, delta maxDeltaxyz), DEShybrid linear /
# linearUpwind convection with nutLim 10, nutUSpaldingWallFunction walls,
# 3 steps of 0.002 s, every linear solver converged to 1e-14. U, p,
# nuTilda and nut must agree within 1e-8 of their largest reference value.
# Must-fail controls: the standard shielding instead of ZDES2020, and
# DEShybrid without the nut limiter, must each FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/zdes2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "zdes2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: zdes2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/zdes2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {
    cat <<EOB
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOB
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir shielding nutLim: the case (nutLim empty = not given).
makeCase() {
    local c=$1 shielding=$2 nutLim=$3
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict
      cat <<'EOD'
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.006; deltaT 0.002;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
libs (turbulenceModelSchemes);
EOD
    } > "$c/system/controlDict"
    { banner; header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (2 0 0) (2 0.5 0) (0 0.5 0) (0 0 0.05) (2 0 0.05) (2 0.5 0.05) (0 0.5 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (40 16 1) simpleGrading (1 ((0.5 0.5 6) (0.5 0.5 0.1667)) 1));
edges (arc 0 1 (1 0.12 0) arc 4 5 (1 0.12 0.05));
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
 frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { banner; header dictionary fvSchemes
      cat <<EOD
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none;
    div(phi,U) Gauss DEShybrid linear linearUpwind grad(U) delta 0.65 1 1 0 1 1 $nutLim;
    div(phi,nuTilda) Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method exactDistance; nRequired yes; }
EOD
    } > "$c/system/fvSchemes"
    { banner; header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p|pcorr)Final" { $p; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|nuTilda)Final" { $U; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
EOD
    } > "$c/system/fvSolution"
    { banner; header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } > "$c/constant/transportProperties"
    { banner; header dictionary turbulenceProperties
      echo "simulationType LES; LES { LESModel SpalartAllmarasDDES; SpalartAllmarasDDESCoeffs { $shielding }"
      echo '  turbulence on; printCoeffs off; delta maxDeltaxyz; maxDeltaxyzCoeffs { deltaCoeff 2; } }'; } > "$c/constant/turbulenceProperties"
    # Non-uniform start fields by cell index (blockMesh numbers i fastest).
    python3 - "$c/0" <<'PY'
import math, sys
d = sys.argv[1]
nx, ny = 40, 16
def head(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
def vals(f):
    return "%d\n(\n%s\n)" % (nx * ny, "\n".join(f(i, j) for j in range(ny) for i in range(nx)))
s = lambda i, j: math.sin(0.37 * i + 0.5) * math.cos(0.61 * j + 0.2)
U = vals(lambda i, j: "(%r %r 0)" % (1.0 + 0.2 * s(i, j), 0.05 * math.sin(0.23 * i * j + 0.4)))
p = vals(lambda i, j: "%r" % (0.1 * math.cos(0.29 * i - 0.17 * j)))
nt = vals(lambda i, j: "%r" % (3e-4 * (1.2 + math.sin(0.43 * i) * math.sin(0.71 * j + 0.3))))
with open(d + "/U", "w") as f:
    f.write(head("volVectorField", "U", "[0 1 -1 0 0 0 0]") + "internalField nonuniform List<vector> " + U + ";\n"
            "boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }\n"
            "  walls { type noSlip; } frontAndBack { type empty; } }\n")
with open(d + "/p", "w") as f:
    f.write(head("volScalarField", "p", "[0 2 -2 0 0 0 0]") + "internalField nonuniform List<scalar> " + p + ";\n"
            "boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }\n"
            "  walls { type zeroGradient; } frontAndBack { type empty; } }\n")
with open(d + "/nuTilda", "w") as f:
    f.write(head("volScalarField", "nuTilda", "[0 2 -1 0 0 0 0]") + "internalField nonuniform List<scalar> " + nt + ";\n"
            "boundaryField { inlet { type fixedValue; value uniform 3e-4; } outlet { type zeroGradient; }\n"
            "  walls { type fixedValue; value uniform 0; } frontAndBack { type empty; } }\n")
with open(d + "/nut", "w") as f:
    f.write(head("volScalarField", "nut", "[0 2 -1 0 0 0 0]") + "internalField uniform 0;\n"
            "boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }\n"
            "  walls { type nutUSpaldingWallFunction; value uniform 0; tolerance 1e-9; } frontAndBack { type empty; } }\n")
PY
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    fi
}

FIELDS_LIST="U p nuTilda nut"
TIMES="0.002 0.004 0.006"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" "shielding ZDES2020;" 10.0
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name shielding nutLim: Vela on that case.
run() {
    makeCase "$WORK/$1" "$2" "$3"
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare name: every stored time and field within TOL.
compare() {
    local ok=0 t f c=$1
    for t in $TIMES; do
        mkdir -p "$WORK/ref/$t"
        for f in $FIELDS_LIST; do gunzip -c "$REF/$t/$f.gz" > "$WORK/ref/$t/$f"; done
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$WORK/$c/$t" "$WORK/ref/$t" "$TOL" $FIELDS_LIST || ok=1
    done
    return $ok
}

run zdes "shielding ZDES2020;" 10.0
echo "== ZDES2020, exactDistance nRequired, DEShybrid nutLim 10 (must PASS)"
compare zdes || { echo "FAIL: zdes2412"; exit 1; }
run standard "" 10.0
echo "== standard shielding (must FAIL)"
if compare standard; then
    echo "FAIL: the must-fail control (standard shielding) passed"
    exit 1
fi
run nolimit "shielding ZDES2020;" ""
echo "== DEShybrid without the nut limiter (must FAIL)"
if compare nolimit; then
    echo "FAIL: the must-fail control (no nut limiter) passed"
    exit 1
fi
echo "PASS: zdes2412 (and its must-fail controls failed as they should)"

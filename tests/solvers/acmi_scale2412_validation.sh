#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's cyclicACMI forms:
# - the time-varying `scale` of a cyclicACMI pair (a Function1 of time on
#   the owner patch, cyclicACMIPolyPatch::updateAreas): each time step the
#   overlap mask, clamped to [0, 1], is multiplied by the scale and kept
#   within [tol, 1 - tol], and the face areas of both halves and of their
#   nonOverlapPatches follow;
# - v2412's area split of a pair (coupled face max(tol, mask), its
#   nonOverlapPatch face 1 - min(max(mask, tol), 1 - tol));
# - the wall distance's "more cyclic than wall" rule (a nonOverlapPatch face
#   with at most half of its area as wall seeds no distance and corrects no
#   cell; kOmegaSST's meshWave y).
# OpenFOAM v1912, which CI installs, has none of these, so the results are
# compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/acmiScale2412 (17 digits).
#
# Case: a channel 2 x 1 x 0.1 whose right half is a taller block (y from
# -0.5 to 1.5), coupled at x = 1 through a cyclicACMI pair whose
# nonOverlapPatches are walls; non-uniform start fields, kOmegaSST with
# wall functions (omega zeroGradient on the nonOverlapPatches: v2412 cannot
# start an omegaWallFunction there), upwind convection, pimpleFoam, 8 steps
# of 1 ms while the scale goes from 1 down to 0.2, every linear solver
# converged to 1e-14.
# U, p, phi, k, omega and nut must agree within 1e-8 of their largest
# reference value. Must-fail control: the same case without the scale must
# FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/acmi_scale2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "acmi_scale2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: acmi_scale2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/acmiScale2412"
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

# makeCase dir scaled mesher: the case (scaled: true or false).
makeCase() {
    local c=$1 scaled=$2 mesher=$3 scale=""
    [ "$scaled" = true ] && scale="scale table ((0 1) (0.002 1) (0.006 0.2));"
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict
      cat <<'EOD'
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.008; deltaT 0.001;
writeControl timeStep; writeInterval 2; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
    } > "$c/system/controlDict"
    { banner; header dictionary blockMeshDict
      cat <<EOD
vertices (
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)
    (1 -0.5 0) (2 -0.5 0) (2 1.5 0) (1 1.5 0) (1 -0.5 0.1) (2 -0.5 0.1) (2 1.5 0.1) (1 1.5 0.1)
);
blocks (
    hex (0 1 2 3 4 5 6 7) (12 7 1) simpleGrading (1 3 1)
    hex (8 9 10 11 12 13 14 15) (9 13 1) simpleGrading (1 1 1)
);
boundary (
    AMI1 { type cyclicACMI; neighbourPatch AMI2; nonOverlapPatch AMI1nonOverlap; $scale faces ((1 2 6 5)); }
    AMI1nonOverlap { type wall; faces ((1 2 6 5)); }
    AMI2 { type cyclicACMI; neighbourPatch AMI1; nonOverlapPatch AMI2nonOverlap; faces ((8 12 15 11)); }
    AMI2nonOverlap { type wall; faces ((8 12 15 11)); }
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((9 10 14 13)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (8 9 13 12) (11 15 14 10)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { banner; header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div(phi,k) Gauss upwind; div(phi,omega) Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOD
    } > "$c/system/fvSchemes"
    { banner; header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|k|omega)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOD
    } > "$c/system/fvSolution"
    { banner; header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-3;'; } > "$c/constant/transportProperties"
    { banner; header dictionary turbulenceProperties; echo 'simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }'; } > "$c/constant/turbulenceProperties"
    # The mesh: OpenFOAM v2412's blockMesh, stored with the reference
    # (Vela's blockMesh does not write v2412 cyclicACMI patches); without
    # the scale for the control.
    if [ "$mesher" = openfoam ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    else
        mkdir -p "$c/constant/polyMesh"
        for f in boundary faces neighbour owner points; do
            gunzip -c "$REF/polyMesh/$f.gz" > "$c/constant/polyMesh/$f"
        done
        if [ "$scaled" != true ]; then
            python3 - "$c/constant/polyMesh/boundary" <<'PY'
import re, sys
s = open(sys.argv[1]).read()
s, n = re.subn(r"\n\s*scale\s+table;\s*scaleCoeffs\s*\{[^{}]*\}", "", s)
assert n == 1, n
open(sys.argv[1], "w").write(s)
PY
        fi
    fi
    # Non-uniform start fields from the cell centres (blockMesh numbers the
    # left block first, i fastest).
    python3 - "$c/0" <<'PY'
import math, sys
d = sys.argv[1]
cells = []
for j in range(7):
    for i in range(12):
        cells.append(((i + 0.5) / 12, j))
for j in range(13):
    for i in range(9):
        cells.append((1 + (i + 0.5) / 9, j))
n = len(cells)
def head(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
def field(cls, kind, name, dims, vals, patches):
    zero = "(0 0 0)" if kind == "vector" else "0"
    return (head(cls, name, dims) + "internalField nonuniform List<%s> %d\n(\n%s\n);\n" % (kind, n, "\n".join(vals)) +
            "boundaryField {\n" + patches +
            "  AMI1 { type cyclicACMI; value uniform %s; } AMI2 { type cyclicACMI; value uniform %s; }\n"
            "  frontAndBack { type empty; }\n}\n" % (zero, zero))
U = ["(%r %r 0)" % (1 + 0.3 * math.sin(3.1 * x + 0.2 * k), 0.1 * math.cos(2.3 * x + 0.7 * k)) for k, (x, j) in enumerate(cells)]
p = ["%r" % (0.2 * math.cos(1.7 * x + 0.11 * k)) for k, (x, j) in enumerate(cells)]
kk = ["%r" % (0.01 * (1 + 0.4 * math.sin(2.1 * x + 0.3 * k))) for k, (x, j) in enumerate(cells)]
om = ["%r" % (20 * (1 + 0.3 * math.cos(1.3 * x + 0.17 * k))) for k, (x, j) in enumerate(cells)]
nut = ["0" for _ in cells]
walls = "AMI1nonOverlap AMI2nonOverlap walls".split()
def wallsOf(spec):
    return "".join("  %s { %s }\n" % (w, spec) for w in walls)
with open(d + "/U", "w") as f:
    f.write(field("volVectorField", "vector", "U", "[0 1 -1 0 0 0 0]", U,
                  "  inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }\n" +
                  wallsOf("type noSlip;")))
with open(d + "/p", "w") as f:
    f.write(field("volScalarField", "scalar", "p", "[0 2 -2 0 0 0 0]", p,
                  "  inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }\n" +
                  wallsOf("type zeroGradient;")))
with open(d + "/k", "w") as f:
    f.write(field("volScalarField", "scalar", "k", "[0 2 -2 0 0 0 0]", kk,
                  "  inlet { type fixedValue; value uniform 0.01; } outlet { type zeroGradient; }\n" +
                  wallsOf("type kqRWallFunction; value uniform 0.01;")))
with open(d + "/omega", "w") as f:
    f.write(field("volScalarField", "scalar", "omega", "[0 0 -1 0 0 0 0]", om,
                  "  inlet { type fixedValue; value uniform 20; } outlet { type zeroGradient; }\n" +
                  "  AMI1nonOverlap { type zeroGradient; } AMI2nonOverlap { type zeroGradient; }\n"
                  "  walls { type omegaWallFunction; value uniform 20; }\n"))
with open(d + "/nut", "w") as f:
    f.write(field("volScalarField", "scalar", "nut", "[0 2 -1 0 0 0 0]", nut,
                  "  inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }\n" +
                  wallsOf("type nutkWallFunction; value uniform 0;")))
PY
}

FIELDS_LIST="U p phi k omega nut"
TIMES="0.002 0.004 0.006 0.008"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" true openfoam
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF/polyMesh"
    for f in boundary faces neighbour owner points; do
        gzip -9n -c "$WORK/ref/constant/polyMesh/$f" > "$REF/polyMesh/$f.gz"
    done
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name scaled: Vela on that case.
run() {
    makeCase "$WORK/$1" "$2" vela
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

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

run scaled true
echo "== cyclicACMI scale (must PASS)"
compare scaled || { echo "FAIL: acmiScale2412"; exit 1; }
run unscaled false
echo "== without the scale (must FAIL)"
if compare unscaled; then
    echo "FAIL: the must-fail control (no scale) passed"
    exit 1
fi
echo "PASS: acmiScale2412 (and its must-fail control failed as it should)"

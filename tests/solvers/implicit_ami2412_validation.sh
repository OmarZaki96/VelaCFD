#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's implicit cyclicAMI coupling
# (`useImplicit true` on the pressure's cyclicAMI patches,
# lduPrimitiveMeshAssembly): every overlap of an owner-side face f with a
# neighbour-side face g is a matrix face with the owner side's coefficient
# w(f, g) a_f in both rows, the neighbour cells' diagonals take those
# instead of their own faces' coefficients, and the flux of the
# neighbour-side faces comes from the same overlap coefficients. OpenFOAM
# v1912, which CI installs, has no such option, so the results are compared
# with what OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/implicitAmi2412 (17 digits).
#
# Case: a channel 2 x 1 x 0.1 split at x = 1 into two blocks meshed
# differently (12 x 7 cells graded in y on the left, 9 x 10 on the right),
# coupled through a cyclicAMI pair, non-uniform start fields, laminar
# simpleFoam, 3 iterations, every linear solver converged to 1e-14 (p by
# PCG/DIC). U, p and phi must agree within 1e-8 of their largest reference
# value. Must-fail control: the same case without useImplicit (the explicit
# AMI coupling) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/implicit_ami2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "implicit_ami2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: implicit_ami2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/implicitAmi2412"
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

# makeCase dir implicit mesher: the case (implicit: true or false).
makeCase() {
    local c=$1 implicit=$2 mesher=$3
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict
      cat <<'EOD'
application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 3; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
    } > "$c/system/controlDict"
    { banner; header dictionary blockMeshDict
      cat <<'EOD'
vertices (
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)
    (1 0 0) (2 0 0) (2 1 0) (1 1 0) (1 0 0.1) (2 0 0.1) (2 1 0.1) (1 1 0.1)
);
blocks (
    hex (0 1 2 3 4 5 6 7) (12 7 1) simpleGrading (1 3 1)
    hex (8 9 10 11 12 13 14 15) (9 10 1) simpleGrading (1 0.5 1)
);
boundary (
    AMI1 { type cyclicAMI; neighbourPatch AMI2; transform noOrdering; faces ((1 2 6 5)); }
    AMI2 { type cyclicAMI; neighbourPatch AMI1; transform noOrdering; faces ((8 12 15 11)); }
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((9 10 14 13)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (8 9 13 12) (11 15 14 10)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { banner; header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
    } > "$c/system/fvSchemes"
    { banner; header dictionary fvSolution
      cat <<'EOD'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; pRefCell 0; pRefValue 0; }
relaxationFactors { equations { U 0.9; } }
EOD
    } > "$c/system/fvSolution"
    { banner; header dictionary transportProperties; echo 'transportModel Newtonian; nu 0.01;'; } > "$c/constant/transportProperties"
    { banner; header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    if [ "$mesher" = openfoam ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    fi
    # Non-uniform start fields from the cell centres (blockMesh numbers the
    # left block first, i fastest).
    python3 - "$c/0" "$implicit" <<'PY'
import math, sys
d, implicit = sys.argv[1], sys.argv[2]
cells = []
for j in range(7):
    for i in range(12):
        cells.append((i + 0.5) / 12)
for j in range(10):
    for i in range(9):
        cells.append(1 + (i + 0.5) / 9)
n = len(cells)
def head(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
U = "\n".join("(%r %r 0)" % (1 + 0.3 * math.sin(3.1 * x + 0.2 * k), 0.1 * math.cos(2.3 * x + 0.7 * k))
              for k, x in enumerate(cells))
p = "\n".join("%r" % (0.2 * math.cos(1.7 * x + 0.11 * k)) for k, x in enumerate(cells))
ami = "type cyclicAMI;" + (" useImplicit true;" if implicit == "true" else "")
with open(d + "/U", "w") as f:
    f.write(head("volVectorField", "U", "[0 1 -1 0 0 0 0]") +
            "internalField nonuniform List<vector> %d\n(\n%s\n);\n" % (n, U) +
            "boundaryField { AMI1 { type cyclicAMI; } AMI2 { type cyclicAMI; }\n"
            "  inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }\n"
            "  walls { type noSlip; } frontAndBack { type empty; } }\n")
with open(d + "/p", "w") as f:
    f.write(head("volScalarField", "p", "[0 2 -2 0 0 0 0]") +
            "internalField nonuniform List<scalar> %d\n(\n%s\n);\n" % (n, p) +
            "boundaryField { AMI1 { %s } AMI2 { %s }\n" % (ami, ami) +
            "  inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }\n"
            "  walls { type zeroGradient; } frontAndBack { type empty; } }\n")
PY
}

FIELDS_LIST="U p phi"
TIMES="1 2 3"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v simpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" true openfoam
    (cd "$WORK/ref" && simpleFoam > log.simpleFoam 2>&1) || { tail -30 "$WORK/ref/log.simpleFoam"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name implicit: Vela on that case.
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

run implicit true
echo "== useImplicit true (must PASS)"
compare implicit || { echo "FAIL: implicitAmi2412"; exit 1; }
run explicit false
echo "== explicit AMI coupling (must FAIL)"
if compare explicit; then
    echo "FAIL: the must-fail control (explicit coupling) passed"
    exit 1
fi
echo "PASS: implicitAmi2412 (and its must-fail control failed as it should)"

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's turbulentDigitalFilterInlet, the form
# the planeChannel and oneCellThickPlaneChannel tutorials use: `mean` and
# `R` as PatchFunction1 entries (mappedFile; the mean changes in time),
# the random numbers on a virtual n.x x n.y grid mapped to the patch by
# faceAreaWeightAMI or nearestFaceAMI, Gaussian and exponential kernels,
# the forward-stepwise variant (fsm), vector U and scalar T (transported by
# the scalarTransport function object, which v2412 writes after solving:
# needs PR 474's v2412 scalarTransport write order).
# OpenFOAM v1912, which CI installs, has none of this, so the results are
# compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/dfm2412 (17 digits). v2412 seeds the inlet's random
# generator with the wall-clock time; the reference comes from a copy of
# the v2412 condition seeded with 1234 (type dfmFixed, built from the v2412
# source with only the seed changed), and Vela runs with
# VELA_DIGITAL_FILTER_SEED=1234.
#
# Cases: a channel 4 x 2 x 2 (24 x 12 x 12 cells, graded towards both
# walls, cyclic sides), pisoFoam with Smagorinsky, 6 steps of 0.005 s,
# every linear solver converged to 1e-14. dfm: U digital filter (Gaussian,
# faceAreaWeightAMI over a 7 x 9 grid that does not line up with the
# faces), T exponential with nearestFaceAMI; fsm: both forward-stepwise.
# U, p, nut and T must agree within 1e-8 of their largest reference value.
# Must-fail control: the dfm case with another seed must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced and DFM_LIB set to the
# fixed-seed library rewrites the stored reference.
#
# Usage: tests/solvers/dfm2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "dfm2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: dfm2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/dfm2412"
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

# makeCase dir inlet: the case; inlet = dfm or fsm, the U and T inlet
# settings. TYPE (environment) is the inlet type the case names
# (turbulentDigitalFilterInlet; the reference build uses its fixed-seed copy).
makeCase() {
    local c=$1 variant=$2
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict
      cat <<EOD
application pisoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 0.005;
writeControl timeStep; writeInterval 6; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
${LIBS:-}
functions
{
    T
    {
        type scalarTransport; libs (solverFunctionObjects);
        field T; D 0.01; resetOnStartUp false;
    }
}
EOD
    } > "$c/system/controlDict"
    { banner; header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (4 0 0) (4 1 0) (0 1 0) (0 0 2) (4 0 2) (4 1 2) (0 1 2)
          (4 2 0) (0 2 0) (4 2 2) (0 2 2));
blocks (hex (0 1 2 3 4 5 6 7) (24 6 12) simpleGrading (1 4 1)
        hex (3 2 8 9 7 6 10 11) (24 6 12) simpleGrading (1 0.25 1));
boundary (
 inlet { type patch; faces ((0 4 7 3) (3 7 11 9)); }
 outlet { type patch; faces ((1 2 6 5) (2 8 10 6)); }
 walls { type wall; faces ((0 1 5 4) (9 11 10 8)); }
 front { type cyclic; neighbourPatch back; faces ((0 3 2 1) (3 9 8 2)); }
 back { type cyclic; neighbourPatch front; faces ((4 5 6 7) (7 6 10 11)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { banner; header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div(phi,T) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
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
    pFinal { $p; }
    "(U|T)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|T)Final" { $U; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOD
    } > "$c/system/fvSolution"
    { banner; header dictionary transportProperties; echo 'transportModel Newtonian; nu 2e-3;'; } > "$c/constant/transportProperties"
    { banner; header dictionary turbulenceProperties
      cat <<EOD
simulationType LES;
LES
{
    LESModel Smagorinsky; turbulence on; printCoeffs off;
    SmagorinskyCoeffs { Ce 1.048; Ck 0.0265; }
    delta cubeRootVol;
    cubeRootVolCoeffs { deltaCoeff 1; }
}
EOD
    } > "$c/constant/turbulenceProperties"
    python3 - "$c" "$variant" "${TYPE:-turbulentDigitalFilterInlet}" <<'PY'
import math, os, sys
c, variant, typ = sys.argv[1:4]
bd = c + "/constant/boundaryData/inlet"
for t in ("0", "0.02"):
    os.makedirs(bd + "/" + t)
def write(path, cls, vals):
    with open(path, "w") as f:
        f.write("FoamFile { version 2.0; format ascii; class %s; object values; }\n" % cls)
        f.write("%d\n(\n%s\n)\n" % (len(vals), "\n".join(vals)))
pts = [(0.0, 2.0 * j / 8, 2.0 * k / 6) for k in range(7) for j in range(9)]
write(bd + "/points", "vectorField", ["(%r %r %r)" % p for p in pts])
def U(y, z, t):
    s = 1 - (1 - y) ** 2
    return "(%r %r %r)" % (6.0 * s * (1 + 0.1 * t / 0.02) + 1.0, 0.2 * math.sin(2.1 * y + z), 0.1 * math.cos(1.3 * z))
def R(y, z):
    a = 0.8 + 0.4 * math.sin(1.7 * y + 0.3) ** 2
    b = 0.4 + 0.2 * math.cos(0.9 * z) ** 2
    c2 = 0.5 + 0.1 * y
    return "(%r %r %r %r %r %r)" % (a, -0.15 * a * math.sin(y), 0.05 * math.cos(z), b, 0.03 * math.sin(y + z), c2)
for t in ("0", "0.02"):
    tt = float(t)
    write(bd + "/" + t + "/U", "vectorField", [U(y, z, tt) for (_, y, z) in pts])
    write(bd + "/" + t + "/R", "symmTensorField", [R(y, z) for (_, y, z) in pts])
    write(bd + "/" + t + "/TMean", "scalarField", ["%r" % (1 + 0.5 * y * (2 - y) + 0.2 * tt / 0.02) for (_, y, z) in pts])
    write(bd + "/" + t + "/TR", "scalarField", ["%r" % (0.04 + 0.02 * math.sin(1.3 * z) ** 2) for (_, y, z) in pts])

def head(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
if variant == "dfm":
    uIn = """
        n               (7 9);
        L               (0.0123 0.0081 0.0094  0.31 0.27 0.36  0.29 0.33 0.25);
        mean { type mappedFile; mapMethod nearest; fieldTable U; }
        R { type mappedFile; mapMethod planarInterpolation; }"""
    tIn = """
        n               (5 4);
        kernelType      exponential;
        L               (0.0117 0.47 0.41);
        mean { type mappedFile; mapMethod nearest; fieldTable TMean; }
        R { type mappedFile; mapMethod nearest; fieldTable TR; }
        AMIMethod       nearestFaceAMI;"""
else:
    uIn = """
        fsm             true;
        kernelType      exponential;
        n               (9 7);
        L               (0.0123 0.0081 0.0094  0.31 0.27 0.36  0.29 0.33 0.25);
        mean { type mappedFile; mapMethod nearest; fieldTable U; }
        R { type mappedFile; mapMethod nearest; }"""
    tIn = """
        fsm             true;
        n               (6 5);
        L               (0.0117 0.47 0.41);
        mean { type mappedFile; mapMethod nearest; fieldTable TMean; }
        R { type mappedFile; mapMethod nearest; fieldTable TR; }"""
def bc(body, value):
    return "inlet\n    {\n        type            %s;%s\n        value           %s;\n    }" % (typ, body, value)
with open(c + "/0/U", "w") as f:
    f.write(head("volVectorField", "U", "[0 1 -1 0 0 0 0]") + "internalField uniform (5 0 0);\n"
            "boundaryField\n{\n    " + bc(uIn, "uniform (5 0 0)") + "\n    outlet { type zeroGradient; }\n"
            "    walls { type noSlip; }\n    front { type cyclic; }\n    back { type cyclic; }\n}\n")
with open(c + "/0/T", "w") as f:
    f.write(head("volScalarField", "T", "[0 0 0 1 0 0 0]") + "internalField uniform 1;\n"
            "boundaryField\n{\n    " + bc(tIn, "uniform 1") + "\n    outlet { type zeroGradient; }\n"
            "    walls { type zeroGradient; }\n    front { type cyclic; }\n    back { type cyclic; }\n}\n")
with open(c + "/0/p", "w") as f:
    f.write(head("volScalarField", "p", "[0 2 -2 0 0 0 0]") + "internalField uniform 0;\n"
            "boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }\n"
            "  walls { type zeroGradient; } front { type cyclic; } back { type cyclic; } }\n")
with open(c + "/0/nut", "w") as f:
    f.write(head("volScalarField", "nut", "[0 2 -1 0 0 0 0]") + "internalField uniform 0;\n"
            "boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }\n"
            "  walls { type zeroGradient; } front { type cyclic; } back { type cyclic; } }\n")
PY
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    fi
}

FIELDS_LIST="U p nut T"
TIMES="0.03"
CASES="dfm fsm"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pisoFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    [ -f "${DFM_LIB:-}" ] || { echo "DFM_LIB must name the fixed-seed dfmFixed library"; exit 1; }
    rm -rf "$REF"
    for v in $CASES; do
        TYPE=dfmFixed LIBS="libs (\"$DFM_LIB\");" makeCase "$WORK/ref_$v" "$v"
        (cd "$WORK/ref_$v" && pisoFoam > log.pisoFoam 2>&1) || { tail -30 "$WORK/ref_$v/log.pisoFoam"; exit 1; }
        for t in $TIMES; do
            mkdir -p "$REF/$v/$t"
            for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref_$v/$t/$f" > "$REF/$v/$t/$f.gz"; done
        done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name variant seed: Vela on that case.
run() {
    makeCase "$WORK/$1" "$2"
    (cd "$WORK/$1" && VELA_DIGITAL_FILTER_SEED=$3 "$BUILD/vela" -strict -case . > log.vela 2>&1) ||
        { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare name variant: every stored time and field within TOL.
compare() {
    local ok=0 t f c=$1 v=$2
    for t in $TIMES; do
        mkdir -p "$WORK/ref/$v/$t"
        for f in $FIELDS_LIST; do gunzip -c "$REF/$v/$t/$f.gz" > "$WORK/ref/$v/$t/$f"; done
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$WORK/$c/$t" "$WORK/ref/$v/$t" "$TOL" $FIELDS_LIST || ok=1
    done
    return $ok
}

for v in $CASES; do
    run "$v" "$v" 1234
    echo "== turbulentDigitalFilterInlet, v2412 form: $v (must PASS)"
    compare "$v" "$v" || { echo "FAIL: dfm2412 $v"; exit 1; }
done
run seed dfm 4321
echo "== another seed (must FAIL)"
if compare seed dfm; then
    echo "FAIL: the must-fail control (another seed) passed"
    exit 1
fi
echo "dfm2412 validation passed"

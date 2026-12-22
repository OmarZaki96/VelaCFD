#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's turbulentDFSEMInlet and vanDriest LES
# delta, the forms the planeChannel and surfaceMountedCube LES tutorials
# use. v2412 rewrote the inlet: U, R and L are PatchFunction1 entries
# (here mappedFile, nearest and planarInterpolation, U with two sample
# times), normalised by Uref and Lref, the fluctuations scaled by
# scale (10 v0)^m; it also changed the order in which a random point of a
# triangle is drawn and the eigenvalue solver of the eddies' Reynolds
# stresses. The vanDriest delta takes y* from each cell's nearest wall
# (wallDistAddressing) with no propagation cut-off. OpenFOAM v1912, which
# CI installs, has neither form, so the results are compared with what
# OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/dfsem2412 (17 digits).
#
# Case: a channel 4 x 2 x 2 (24 x 12 x 12 cells, graded towards both
# walls, cyclic sides), pisoFoam with Smagorinsky and the vanDriest delta,
# a turbulentDFSEMInlet with non-default Uref, Lref, scale, m, d and
# nCellPerEddy, 6 steps of 0.005 s (eddies leave the box and are
# re-seeded), every linear solver converged to 1e-14. U, p and nut must
# agree within 1e-8 of their largest reference value and the inlet values
# within 1e-10. Must-fail controls: the cubeRootVol delta in place of
# vanDriest, and the inlet without Uref, must each FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/dfsem2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "dfsem2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: dfsem2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/dfsem2412"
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

# makeCase dir delta uref: the case (uref empty = Uref not given).
makeCase() {
    local c=$1 delta=$2 uref=$3
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict
      cat <<'EOD'
application pisoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 0.005;
writeControl timeStep; writeInterval 2; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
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
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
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
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    UFinal { $U; }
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
    delta $delta;
    vanDriestCoeffs { delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } Aplus 26; Cdelta 0.158; }
    cubeRootVolCoeffs { deltaCoeff 1; }
}
EOD
    } > "$c/constant/turbulenceProperties"
    # The inlet samples at two times: U (changing) and R on a 9 x 7 grid
    # (nearest), L on a 5 x 4 grid (planarInterpolation).
    python3 - "$c" "$uref" <<'PY'
import math, sys
c, uref = sys.argv[1], sys.argv[2]
bd = c + "/constant/boundaryData/inlet"
import os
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
write(bd + "/0/U", "vectorField", [U(y, z, 0) for (_, y, z) in pts])
write(bd + "/0.02/U", "vectorField", [U(y, z, 0.02) for (_, y, z) in pts])
def R(y, z):
    a = 0.8 + 0.4 * math.sin(1.7 * y + 0.3) ** 2
    b = 0.4 + 0.2 * math.cos(0.9 * z) ** 2
    c2 = 0.5 + 0.1 * y
    return "(%r %r %r %r %r %r)" % (a, -0.15 * a * math.sin(y), 0.05 * math.cos(z), b, 0.03 * math.sin(y + z), c2)
for t in ("0", "0.02"):
    write(bd + "/" + t + "/R", "symmTensorField", [R(y, z) for (_, y, z) in pts])
lp = [(0.0, 2.0 * j / 4, 2.0 * k / 3) for k in range(4) for j in range(5)]
with open(bd + "/pointsL", "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class vectorField; object points; }\n")
    f.write("%d\n(\n%s\n)\n" % (len(lp), "\n".join("(%r %r %r)" % p for p in lp)))
for t in ("0", "0.02"):
    write(bd + "/" + t + "/L", "scalarField", ["%r" % (0.3 + 0.08 * math.sin(2.3 * y) * math.cos(1.1 * z)) for (_, y, z) in lp])

def head(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
inlet = """inlet
    {
        type            turbulentDFSEMInlet;
        delta           1;
        U { type mappedFile; mapMethod nearest; }
        R { type mappedFile; mapMethod nearest; }
        L { type mappedFile; points pointsL; mapMethod planarInterpolation; }
        d               1.2;
        nCellPerEddy    1;
        %s
        Lref            0.8;
        scale           0.9;
        m               0.55;
        value           uniform (5 0 0);
    }""" % ("Uref 1.5;" if uref else "")
with open(c + "/0/U", "w") as f:
    f.write(head("volVectorField", "U", "[0 1 -1 0 0 0 0]") + "internalField uniform (5 0 0);\n"
            "boundaryField\n{\n    " + inlet + "\n    outlet { type zeroGradient; }\n"
            "    walls { type noSlip; }\n    front { type cyclic; }\n    back { type cyclic; }\n}\n")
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

FIELDS_LIST="U p nut"
TIMES="0.01 0.03"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pisoFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" vanDriest 1
    (cd "$WORK/ref" && pisoFoam > log.pisoFoam 2>&1) || { tail -30 "$WORK/ref/log.pisoFoam"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name delta uref: Vela on that case.
run() {
    makeCase "$WORK/$1" "$2" "$3"
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# inletValues a b: the inlet face values of U in two time directories
# within 1e-10 of the largest reference value.
inletValues() {
    python3 - "$1/U" "$2/U" <<'PY'
import re, sys
def inlet(path):
    s = open(path).read()
    b = s[s.index("boundaryField"):]
    t = b[b.index("inlet"):]
    t = t[t.index("value"):]
    m = re.search(r"List<vector>\s*(\d+)\s*\(", t)
    n = int(m.group(1))
    return [float(x) for v in re.findall(r"\(([^()]*)\)", t[m.end():])[:n] for x in v.split()]
a, b = inlet(sys.argv[1]), inlet(sys.argv[2])
scale = max(abs(x) for x in b)
d = max(abs(x - y) for x, y in zip(a, b)) if len(a) == len(b) else float("inf")
print("  inlet U: max difference %.3g (relative %.3g)" % (d, d / scale))
sys.exit(0 if d <= 1e-10 * scale else 1)
PY
}

# compare name: every stored time and field within TOL, and the inlet.
compare() {
    local ok=0 t f c=$1
    for t in $TIMES; do
        mkdir -p "$WORK/ref/$t"
        for f in $FIELDS_LIST; do gunzip -c "$REF/$t/$f.gz" > "$WORK/ref/$t/$f"; done
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$WORK/$c/$t" "$WORK/ref/$t" "$TOL" $FIELDS_LIST || ok=1
        inletValues "$WORK/$c/$t" "$WORK/ref/$t" || ok=1
    done
    return $ok
}

run dfsem vanDriest 1
echo "== turbulentDFSEMInlet and vanDriest, v2412 forms (must PASS)"
grep -q "seeded" "$WORK/dfsem/log.vela" || { echo "FAIL: no eddies seeded"; exit 1; }
compare dfsem || { echo "FAIL: dfsem2412"; exit 1; }
run cube cubeRootVol 1
echo "== cubeRootVol delta (must FAIL)"
if compare cube; then
    echo "FAIL: the must-fail control (cubeRootVol delta) passed"
    exit 1
fi
run noUref vanDriest ""
echo "== inlet without Uref (must FAIL)"
if compare noUref; then
    echo "FAIL: the must-fail control (no Uref) passed"
    exit 1
fi
echo "dfsem2412 validation passed"

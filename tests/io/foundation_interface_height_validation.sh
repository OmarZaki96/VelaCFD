#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's interfaceHeight function object against
# stored OpenFOAM 13 output (OpenFOAM v1912, which CI installs, has no
# OpenFOAM 13 dialect). A 2-D incompressibleVoF tank (24x30 cells, graded
# towards the free surface) with a sloped water surface runs 4 steps; two
# function objects sample it:
#   - cellPoint (default) at eight locations, inside, below and above the
#     domain (the sampling line runs from the location along g and against
#     it, |bounds| each way, so where the location sits changes the
#     tracking);
#   - liquid false with interpolationScheme cell.
# height.dat and position.dat of every object are compared: the header
# lines byte for byte, the numbers to 1e-9 (relative to the tank height).
# OpenFOAM 13 tracks the line from the location's cell: when a tracked
# point ends up on a face, round-off decides the cell it is labelled with,
# and a mislabelled cell-chord midpoint is extrapolated from the wrong cell
# (a negative alpha). The locations here avoid such ties.
# Must-fail control: one location moved by 1 mm.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_interface_height_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_interface_height_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_interface_height_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationInterfaceHeight"
TOL=${VELA_INTERFACE_HEIGHT_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir [location shift]
    local c=$1 dx=${2:-0}
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOS'
vertices ((0 0 0) (0.4 0 0) (0.4 0.6 0) (0 0.6 0) (0 0 0.01) (0.4 0 0.01) (0.4 0.6 0.01) (0 0.6 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (24 30 1) simpleGrading (1 ((0.5 0.5 2) (0.5 0.5 0.5)) 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    atmosphere { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOS
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOS
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.004; deltaT 0.001;
writeControl timeStep; writeInterval 2; writeFormat ascii; writePrecision 15;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    heights
    {
        type interfaceHeight; libs ("libfieldFunctionObjects.so");
        alpha alpha.water;
        locations ((0.105 -0.1 0.005) ($(python3 -c "print(0.204 + $dx)") 0.3 0.005) (0.204 -0.05 0.005) (0.204 0.62 0.005) (0.0613 0.2 0.005) (0.0613 0.45 0.005) (0.3917 0.3 0.005) (0.25 0.7 0.005));
    }
    gas
    {
        type interfaceHeight; libs ("libfieldFunctionObjects.so");
        alpha alpha.water; liquid false; interpolationScheme cell;
        locations ((0.15 0.2 0.005) (0.35 0.01 0.005));
    }
}
EOS
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOS'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOS
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOS'
solvers
{
    "alpha.water.*" { nAlphaCorr 2; nAlphaSubCycles 1; MULESCorr yes; nLimiterIter 3;
                      solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 2000; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    p_rghFinal { $p_rgh; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOS
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } > "$c/constant/g"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } > "$c/constant/physicalProperties.air"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      cat <<'EOS'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    walls { type noSlip; }
    atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }
    frontAndBack { type empty; }
}
EOS
    } > "$c/0/U"
    { header volScalarField p_rgh
      cat <<'EOS'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    walls { type fixedFluxPressure; value uniform 0; }
    atmosphere { type prghTotalPressure; p0 uniform 0; value uniform 0; }
    frontAndBack { type empty; }
}
EOS
    } > "$c/0/p_rgh"
}

# alpha.water: a sloped surface y = 0.3 + 0.25 (x - 0.2), the cut fraction
# of each cell column's height (cell centres from the blockMesh grading).
writeAlpha() {  # dir
    python3 - "$1" <<'PY'
import sys
c = sys.argv[1]
# simpleGrading y: two halves of 15 cells, expansion 2 then 0.5.
def edges(n, r):
    g = r ** (1.0 / (n - 1)); w = [g ** i for i in range(n)]; s = sum(w)
    e = [0.0]
    for x in w: e.append(e[-1] + x / s)
    return e
lo = [0.3 * v for v in edges(15, 2.0)]
hi = [0.3 + 0.3 * v for v in edges(15, 0.5)][1:]
ys = lo + hi
vals = []
for j in range(30):
    for i in range(24):
        xc = (i + 0.5) * 0.4 / 24
        h = 0.3 + 0.25 * (xc - 0.2)
        y0, y1 = ys[j], ys[j + 1]
        vals.append(min(max((h - y0) / (y1 - y0), 0.0), 1.0))
with open(c + "/0/alpha.water", "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class volScalarField; object alpha.water; }\n")
    f.write("dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> %d\n(\n" % len(vals))
    for v in vals: f.write("%.15g\n" % v)
    f.write(");\nboundaryField\n{\n    walls { type zeroGradient; }\n"
            "    atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
            "    frontAndBack { type empty; }\n}\n")
PY
}

FILES="heights/0/height.dat heights/0/position.dat gas/0/height.dat gas/0/position.dat"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref"; writeAlpha "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $FILES; do
        mkdir -p "$REF/$(dirname "$f")"; cp "$WORK/ref/postProcessing/$f" "$REF/$f"
    done
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; exit 1; }
}

check() {  # dir
    python3 - "$1/postProcessing" "$REF" "$TOL" $FILES <<'PY'
import sys
a, b, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
worst = 0
for f in sys.argv[4:]:
    la = open(a + "/" + f).read().split("\n"); lb = open(b + "/" + f).read().split("\n")
    if len(la) != len(lb): sys.exit("%s: %d lines, OpenFOAM 13 %d" % (f, len(la), len(lb)))
    for x, y in zip(la, lb):
        if x.startswith("#") or not y.strip():
            if x != y: sys.exit("%s header differs:\n  %r\n  %r" % (f, x, y))
            continue
        if len(x) != len(y): sys.exit("%s row layout differs:\n  %r\n  %r" % (f, x, y))
        ta = x.replace("(", " ").replace(")", " ").split(); tb = y.replace("(", " ").replace(")", " ").split()
        if ta[0] != tb[0]: sys.exit("%s times differ: %s %s" % (f, ta[0], tb[0]))
        for p, q in zip(ta[1:], tb[1:]):
            worst = max(worst, abs(float(p) - float(q)) / 0.6)
print("interfaceHeight: worst difference %.3e (tolerance %g)" % (worst, tol))
sys.exit(0 if worst < tol else 1)
PY
}

fail=0
setUp "$WORK/case"; writeAlpha "$WORK/case"; runVela "$WORK/case"
if check "$WORK/case"; then echo "PASS interfaceHeight"; else echo "FAIL interfaceHeight"; fail=1; fi
setUp "$WORK/control" 0.001; writeAlpha "$WORK/control"; runVela "$WORK/control"
if check "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the locations"; fail=1
else
    echo "PASS must-fail control (location moved by 1 mm)"
fi
[ "$fail" = 0 ] && echo "== foundation interfaceHeight validation: PASS" || { echo "== foundation interfaceHeight validation: FAIL"; exit 1; }

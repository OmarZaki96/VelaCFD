#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's `solver functions` module (the
# pitzDailyScalarTransport tutorial's form) against stored OpenFOAM 13
# results (OpenFOAM v1912, which CI installs, has no solver modules):
#   - subSolver incompressibleFluid: U and phi are read and kept, no
#     equation of the flow is solved and none of its fields is written;
#   - `#includeFunc scalarTransport(T, diffusivity=constant, D = ...)`
#     (OpenFOAM 13's etc/caseDicts template) transports T;
#   - a coded function object reads max(T).value(), the volume-weighted
#     mean of T, and calls Time::writeAndEnd() once the mixing quality
#     passes 0.8: the run ends there and writes only uniform/time.
#   - volFieldValue of T: cellMinMag and cellMax (#includeFunc) and maxMag
#     and min with writeLocation (the location and the cell of the extreme
#     value, the first such cell), written every time step.
#   - timeStep (#includeFunc): the time step of every step, from the start.
# A 30x10 channel with a skewed uniform flow, tight solver tolerances; T at
# every write time, the time directories written, the logged mixing
# quality and the volFieldValue tables (headers, locations and cells
# exactly, values within TOL).
# Must-fail control: D 0.01 -> 0.0101.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_functions_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_functions_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_functions_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationFunctions"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FUNCTIONS_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir D
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices ((0 0 0) (3 0 0) (3 1 0) (0 1 0) (0 0 0.1) (3 0 0.1) (3 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (30 10 1) simpleGrading (1 2 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    walls { type wall; faces ((1 5 4 0) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
solver functions;
subSolver incompressibleFluid;
startFrom latestTime; startTime 0; subSolverTime 0;
stopAt endTime; endTime 1; deltaT 0.002;
writeControl timeStep; writeInterval 10; purgeWrite 0;
writeFormat ascii; writePrecision 15; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary functions
      cat <<EOF
#includeFunc scalarTransport(T, diffusivity=constant, D = $2)
#includeFunc cellMinMag(T)
#includeFunc cellMax(T)
#includeFunc timeStep
located
{
    type volFieldValue; libs ("libfieldFunctionObjects.so");
    cellZone all; operation maxMag; fields (T); writeLocation yes; writeFields false;
}
lowest
{
    type volFieldValue; libs ("libfieldFunctionObjects.so");
    cellZone all; operation min; fields (T); writeLocation yes; writeFields false;
}

mixingQualityCheck
{
    type coded;
    libs ("libutilityFunctionObjects.so");
    codeInclude
    #{
        #include "volFields.H"
    #};
    codeExecute
    #{
        const volScalarField& T(mesh().lookupObject<volScalarField>("T"));
        const scalar maxT = max(T).value();
        const scalar meanT = T.weightedAverage(mesh().V()).value();
        const scalar mixingQuality = meanT/maxT;
        Info<< "mixingQuality = " << mixingQuality << endl;
        if (mixingQuality > 0.8)
        {
            const_cast<Time&>(mesh().time()).writeAndEnd();
        }
    #};
}
EOF
    } > "$c/system/functions"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,T) Gauss linearUpwind grad(T); }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    T { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 1000; }
}
PIMPLE { nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-05;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0.1 0.01 0);
boundaryField
{
    inlet { type fixedValue; value uniform (0.1 0.01 0); }
    outlet { type zeroGradient; }
    walls { type slip; }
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
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
    { header volScalarField T
      cat <<'EOF'
dimensions [0 0 0 1 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type fixedValue; value uniform 1; }
    outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/T"
}

# The time directories (and what is in them) and the logged mixing quality.
summary() {  # dir log
    (cd "$1" && for t in $(ls -d [0-9]* | sort -g); do echo "$t: $(ls "$t" | tr '\n' ' ')"; done)
    grep '^mixingQuality' "$2"
}

VOLVALUES="cellMinMag(T) cellMax(T) located lowest"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.01
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    summary "$WORK/ref" "$WORK/ref/log.foamRun" > "$REF/summary.txt"
    for t in $(cd "$WORK/ref" && ls -d [0-9]*); do
        [ -f "$WORK/ref/$t/T" ] && [ "$t" != 0 ] && gzip -9 -c "$WORK/ref/$t/T" > "$REF/T.$t.gz"
    done
    for v in $VOLVALUES; do gzip -9 -c "$WORK/ref/postProcessing/$v/0/volFieldValue.dat" > "$REF/$v.dat.gz"; done
    gzip -9 -c "$WORK/ref/postProcessing/timeStep/0/timeStep.dat" > "$REF/timeStep.dat.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

# The volFieldValue tables: headers, locations and cells exactly, numbers
# within TOL.
compareTable() {  # vela-file reference.gz
    python3 - "$1" "$2" "$TOL" <<'PY'
import gzip, re, sys
a = open(sys.argv[1]).read().splitlines()
b = gzip.open(sys.argv[2], "rt").read().splitlines()
tol = float(sys.argv[3])
if len(a) != len(b):
    sys.exit("%s: %d lines, OpenFOAM 13 %d" % (sys.argv[1], len(a), len(b)))
d = 0.0
for x, y in zip(a, b):
    if x.startswith("#") or y.startswith("#"):
        if x != y: sys.exit("header differs:\n%s\n%s" % (x, y))
        continue
    tx, ty = re.findall(r"[^\s()]+", x), re.findall(r"[^\s()]+", y)
    if len(tx) != len(ty): sys.exit("row differs:\n%s\n%s" % (x, y))
    for p, q in zip(tx, ty):
        if re.fullmatch(r"-?\d+", q) and not re.fullmatch(r"-?\d+", p): sys.exit("row differs:\n%s\n%s" % (x, y))
        if re.fullmatch(r"-?\d+", q):
            if p != q: sys.exit("cell differs:\n%s\n%s" % (x, y))
        else:
            d = max(d, abs(float(p) - float(q)))
print("%s: %d rows, largest difference %.3g" % (sys.argv[1].split("/postProcessing/")[1], len(a), d))
sys.exit(0 if d < tol else 1)
PY
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; exit 1; }
}

# T at every stored time; the summary exactly, except the mixing quality
# within TOL.
check() {  # dir
    local f t ok=0
    for f in "$REF"/T.*.gz; do
        t=${f##*/T.}; t=${t%.gz}
        rm -rf "$WORK/reference/$t"; mkdir -p "$WORK/reference/$t"
        gunzip -c "$f" > "$WORK/reference/$t/T"
        python3 "$FIELDS" "$1/$t" "$WORK/reference/$t" "$TOL" T || ok=1
    done
    for v in $VOLVALUES; do
        compareTable "$1/postProcessing/$v/0/volFieldValue.dat" "$REF/$v.dat.gz" || ok=1
    done
    compareTable "$1/postProcessing/timeStep/0/timeStep.dat" "$REF/timeStep.dat.gz" || ok=1
    summary "$1" "$1/log.vela" > "$1/summary.txt"
    python3 - "$1/summary.txt" "$REF/summary.txt" "$TOL" <<'PY' || ok=1
import sys
a, b = open(sys.argv[1]).read().split("\n"), open(sys.argv[2]).read().split("\n")
tol = float(sys.argv[3])
da = [l for l in a if not l.startswith("mixingQuality")]
db = [l for l in b if not l.startswith("mixingQuality")]
if da != db:
    sys.exit("time directories differ:\n%s\n--\n%s" % ("\n".join(da), "\n".join(db)))
qa = [float(l.split("=")[1]) for l in a if l.startswith("mixingQuality")]
qb = [float(l.split("=")[1]) for l in b if l.startswith("mixingQuality")]
if len(qa) != len(qb):
    sys.exit("%d mixingQuality lines, OpenFOAM 13 %d" % (len(qa), len(qb)))
d = max(abs(x - y) for x, y in zip(qa, qb))
print("mixingQuality: %d values, largest difference %.3g" % (len(qa), d))
sys.exit(0 if d < tol else 1)
PY
    return $ok
}

fail=0
setUp "$WORK/case" 0.01
runVela "$WORK/case"
if check "$WORK/case"; then echo "PASS scalarTransport"; else echo "FAIL scalarTransport"; fail=1; fi

setUp "$WORK/control" 0.0101
runVela "$WORK/control"
if check "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the diffusivity"; fail=1
else
    echo "PASS must-fail control (D 0.01 -> 0.0101)"
fi

[ "$fail" = 0 ] && echo "== foundation functions validation: PASS" || { echo "== foundation functions validation: FAIL"; exit 1; }

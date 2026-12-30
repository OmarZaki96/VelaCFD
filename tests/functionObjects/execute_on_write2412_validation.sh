#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM's (ESI) timeControl rule that a function object whose write
# control fires on a step its execute control does not executes first
# ("written results reflect the current state"), as in the v2412
# vortexShed tutorial, whose Curle objects execute every 10 s of run time
# but write (writeControl timeStep, the default) every step: a row every
# step. pimpleFoam runs 4 steps (converged solvers) on one skewed, graded
# block; Curle (point output, executeControl timeStep, executeInterval 3)
# and fieldMinMax (executeControl runTime, executeInterval 0.025) write a
# row each step; both tables against OpenFOAM v2412's, stored in
# tests/functionObjects/data/executeOnWrite2412, to 1e-9 of each column's
# largest value.
# Must-fail control: writeInterval 2 (rows on every second step only) must
# FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/execute_on_write2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "execute_on_write2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: execute_on_write2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/executeOnWrite2412"
TOL=${VELA_EXEC_WRITE_TOL:-1e-9}
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <writeInterval of the objects>
    local c=$1 w=$2
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { hdr dictionary blockMeshDict; cat <<'X'
vertices ((0 0 0) (1 0 0) (1.1 1 0) (0 0.9 0) (0 0 0.1) (1 0.05 0.12) (1.1 1 0.1) (0 0.9 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (8 6 3) simpleGrading (1 1.5 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
    fb { type patch; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { hdr dictionary controlDict; cat <<X
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.04; deltaT 0.01;
writeControl timeStep; writeInterval 4; writeFormat ascii; writePrecision 17;
functions
{
    curle
    {
        type Curle; libs (fieldFunctionObjects); patches (walls); c0 343;
        input point; output point; observerPositions ((0.5 0.5 0.3) (2 1 0.05));
        executeControl timeStep; executeInterval 3; writeControl timeStep; writeInterval $w;
    }
    minMax
    {
        type fieldMinMax; libs (fieldFunctionObjects); fields (p U); mode magnitude; writePrecision 12;
        executeControl runTime; executeInterval 0.025; writeControl timeStep; writeInterval $w;
    }
}
X
    } > "$c/system/controlDict"
    { hdr dictionary fvSchemes; cat <<'X'
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; cat <<'X'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
X
    } > "$c/system/fvSolution"
    { hdr dictionary transportProperties; echo "transportModel Newtonian; nu 0.01;"; } > "$c/constant/transportProperties"
    { hdr dictionary turbulenceProperties; echo "simulationType laminar;"; } > "$c/constant/turbulenceProperties"
    { hdr volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField { walls { type fixedValue; value uniform (1 0.3 0.1); } fb { type zeroGradient; } }
X
    } > "$c/0/U"
    { hdr volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField { walls { type zeroGradient; } fb { type fixedValue; value uniform 0; } }
X
    } > "$c/0/p"
}

TABLES="curle/0/observer0.dat curle/0/observer1.dat minMax/0/fieldMinMax.dat"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 1
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.pimpleFoam 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for t in $TABLES; do cp "$of/postProcessing/$t" "$REF/$(echo "$t" | tr '/' '_')"; done
    echo "references written to $REF"
    exit 0
fi

# fieldMinMax rows: the time, then the numbers (names dropped).
numbers() {  # <file> <out>
    python3 - "$1" "$2" <<'PY'
import re, sys
rows = []
for l in open(sys.argv[1]):
    if l.startswith('#') or not l.strip():
        continue
    rows.append(' '.join(re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', l.replace('(', ' ').replace(')', ' '))))
open(sys.argv[2], 'w').write('\n'.join(rows) + '\n')
PY
}

# Rows of numbers of two files, within TOL of the largest reference
# magnitude of each column (at least 1e-3 of the file's).
compareTables() {  # <vela file> <reference file>
    python3 - "$1" "$2" "$TOL" <<'PY'
import os, sys
def rows(p):
    if not os.path.exists(p):
        return None
    return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.startswith('#')]
a, r, tol = rows(sys.argv[1]), rows(sys.argv[2]), float(sys.argv[3])
name = os.path.basename(sys.argv[2])
if a is None or len(a) != len(r) or any(len(x) != len(y) for x, y in zip(a, r)):
    print(f"  {name}: {'missing' if a is None else len(a)} rows, reference {len(r)}  FAILED")
    sys.exit(1)
worst = 0.0
top = max([1e-300] + [abs(v) for y in r for v in y])
for j in range(len(r[0]) if r else 0):
    scale = max(max(abs(y[j]) for y in r), 1e-3 * top)
    worst = max([worst] + [abs(x[j] - y[j]) / scale for x, y in zip(a, r)])
ok = worst <= tol
print(f"  {name}: {len(r)} rows, rel {worst:.2e}" + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}

runCase() {  # <dir>
    local c=$1
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.vela"; return 1; }
}

compareAll() {  # <dir>
    local c=$1 bad=0 t n
    for t in $TABLES; do
        n=$(echo "$t" | tr '/' '_')
        if [ ! -f "$c/postProcessing/$t" ]; then
            echo "  $t: missing  FAILED"
            bad=1
            continue
        fi
        numbers "$REF/$n" "$c/ref.$n"
        numbers "$c/postProcessing/$t" "$c/vela.$n"
        compareTables "$c/vela.$n" "$c/ref.$n" || bad=1
    done
    return $bad
}

fail=0
c=$WORK/case
makeCase "$c" 1
if runCase "$c"; then
    compareAll "$c" || fail=1
else
    fail=1
fi
ctl=$WORK/control
makeCase "$ctl" 2
if runCase "$ctl"; then
    if compareAll "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (writeInterval 2) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (writeInterval 2): FAIL as required"
    fi
else
    fail=1
fi
if [ $fail = 0 ]; then
    echo "execute before write (v2412) validation: PASS"
else
    echo "execute before write (v2412) validation: FAIL"
    exit 1
fi

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's topological cuttingPlane and
# isoSurface in a decomposed run whose processor face is concave, so that
# its tet base point is not its first vertex (v2412's
# polyMeshTetDecomposition::findFaceBasePts: the owner side picks it with
# both cells' centres, the other side takes the same vertex of its reversed
# face). The propeller tutorial's decomposed run has such faces.
#
# The case: two blocks of 2 x 1 x 1 cells meeting in a dart-shaped face
# (one reflex corner next to the face's first vertex), decomposed simple
# (2 1 1) through that face; scalar T and vector V set from the cell centres
# (with p and U, which the solver reads; stored, with OpenFOAM v2412's raw surfaces of
# `pimpleFoam -postProcess -parallel`, in
# tests/solvers/data/v2412TopoCutParallelConcave). Six cuttingPlanes across
# or next to the dart face (regularise diagcell, none and cell, cell or
# point values) and an isoSurface (topo) of T with point values (cellPoint
# across the processor boundary; v2412 merges the processors' boundary
# points); every number within 1e-12 of the largest reference magnitude of
# its column. Must-fail control: the planes and the iso value moved by 1e-6
# must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_topo_cut_parallel_concave_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_topo_cut_parallel_concave_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_topo_cut_parallel_concave_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412TopoCutParallelConcave"
TOL=${VELA_TOPO_TOL:-1e-12}
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <shift of the planes and the iso value>
    local c=$1 s=$2
    moved() { python3 -c "print($1 + $s)"; }
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { hdr dictionary blockMeshDict; cat <<'X'
vertices ((0 0 0) (1 0 0) (1 0.3 0.6) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1) (2 0 0) (2 1 0) (2 0 1) (2 1 1));
blocks
(
    hex (0 1 2 3 4 5 6 7) (2 1 1) simpleGrading (1 1 1)
    hex (1 8 9 2 5 10 11 6) (2 1 1) simpleGrading (1 1 1)
);
boundary
(
    walls
    {
        type wall;
        faces ((0 3 7 4) (8 9 11 10) (0 1 5 4) (1 8 10 5) (3 7 6 2) (2 6 11 9) (0 3 2 1) (1 2 9 8) (4 5 6 7)
               (5 10 11 6));
    }
);
X
    } > "$c/system/blockMeshDict"
    { hdr dictionary decomposeParDict; echo "numberOfSubdomains 2; method simple; coeffs { n (2 1 1); }"; } \
        > "$c/system/decomposeParDict"
    { hdr dictionary controlDict; cat <<X
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
functions
{
    readTV { type readFields; libs (fieldFunctionObjects); fields (T V); }
    cuts
    {
        type surfaces; libs (sampling); writeControl writeTime;
        surfaceFormat raw; fields (T V); interpolationScheme cellPoint;
        surfaces
        {
            a { type cuttingPlane; point ($(moved 1.02) 0.5 0.5); normal (1 0.2 0.1); interpolate true; }
            b { type cuttingPlane; point (1 0.5 $(moved 0.47)); normal (0.1 0.2 1); interpolate true; }
            c { type cuttingPlane; point (1 $(moved 0.41) 0.5); normal (0.2 1 0.3); }
            d { type cuttingPlane; point (1 0.5 $(moved 0.47)); normal (0.1 0.2 1); regularise none; interpolate true; }
            e { type cuttingPlane; point (1.01 $(moved 0.41) 0.5); normal (0.2 1 0.3); regularise cell; interpolate true; }
            f { type cuttingPlane; point ($(moved 1.02) 0.5 0.5); normal (1 0.2 0.1); regularise none; interpolate true; }
            iso { type isoSurface; isoMethod topo; isoField T; isoValue $(moved 6.3); interpolate true; }
        }
    }
}
X
    } > "$c/system/controlDict"
    { hdr dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; echo "solvers {} PIMPLE { nCorrectors 1; pRefCell 0; pRefValue 0; }"; } \
        > "$c/system/fvSolution"
    { hdr dictionary transportProperties; echo "transportModel Newtonian; nu 0.01;"; } > "$c/constant/transportProperties"
    { hdr dictionary turbulenceProperties; echo "simulationType laminar;"; } > "$c/constant/turbulenceProperties"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 0
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && postProcess -func writeCellCentres > log.cc 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    python3 - "$of/0" <<'PY'
import re, sys
d = sys.argv[1]
s = open(d + '/C').read()
m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\(', s)
n = int(m.group(1))
cs = [tuple(map(float, v.split())) for v in re.findall(r'\(([^()]+)\)', s[m.end():])[:n]]
bf = 'boundaryField\n{\n    walls { type zeroGradient; }\n}\n'
def write(name, cls, dims, kind, vals):
    with open(d + '/' + name, 'w') as f:
        f.write('/*---*\\\n| Version:  v2412 |\n\\*---*/\n')
        f.write('FoamFile { version 2.0; format ascii; class %s; object %s; }\n' % (cls, name))
        f.write('dimensions %s;\ninternalField nonuniform List<%s> %d\n(\n%s\n);\n%s' % (dims, kind, n, '\n'.join(vals), bf))
write('T', 'volScalarField', '[0 0 0 1 0 0 0]', 'scalar',
      ['%.17g' % (x * x + 3 * y + 7 * y * y * x + 11 * z * y) for x, y, z in cs])
write('V', 'volVectorField', '[0 1 -1 0 0 0 0]', 'vector',
      ['(%.17g %.17g %.17g)' % (y * x, 2 * z - x * x, x + y * z) for x, y, z in cs])
# (pimpleFoam -postProcess reads p and U.)
write('p', 'volScalarField', '[0 2 -2 0 0 0 0]', 'scalar', ['0'] * n)
write('U', 'volVectorField', '[0 1 -1 0 0 0 0]', 'vector', ['(0 0 0)'] * n)
PY
    rm -f "$of/0/C" "$of/0/Cx" "$of/0/Cy" "$of/0/Cz"
    (cd "$of" && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 pimpleFoam -postProcess -parallel -time 0 > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/fields" "$REF/cuts"
    cp "$of/0/T" "$of/0/V" "$of/0/p" "$of/0/U" "$REF/fields/"
    cp "$of/postProcessing/cuts/0/"*.raw "$REF/cuts/"
    echo "references written to $REF"
    exit 0
fi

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
    cp "$REF/fields/"* "$c/0/"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 "$BUILD/vela" -postProcess -parallel -time 0 > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

compareAll() {  # <dir>
    local c=$1 bad=0 f
    for f in "$REF/cuts/"*.raw; do
        compareTables "$c/postProcessing/cuts/0/$(basename "$f")" "$f" || bad=1
    done
    return $bad
}

fail=0
c=$WORK/case
makeCase "$c" 0
if runCase "$c"; then
    compareAll "$c" || fail=1
else
    fail=1
fi
ctl=$WORK/control
makeCase "$ctl" 1e-6
if runCase "$ctl"; then
    if compareAll "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (planes and iso value moved by 1e-6) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (planes and iso value moved by 1e-6): FAIL as required"
    fi
else
    fail=1
fi
if [ $fail = 0 ]; then
    echo "v2412 topo cuts across a concave processor face validation: PASS"
else
    echo "v2412 topo cuts across a concave processor face validation: FAIL"
    exit 1
fi

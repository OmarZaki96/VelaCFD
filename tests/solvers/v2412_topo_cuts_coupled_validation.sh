#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's topological cuttingPlane and
# isoSurface (isoMethod topo) on meshes with coupled patches. The cut
# treats coupled faces like other boundary faces; the cut's point values
# come from volPointInterpolation, which in v2412 (not v1912) divides every
# boundary point's value by the interpolation of one when the mesh has
# separated coupled patches (cyclic, cyclicAMI, ...), so points on a
# non-conformal cyclicAMI get their AMI share normalised.
#
# The case: two blocks (4 x 5 x 2 and 3 x 7 x 3 graded cells) joined by a
# non-conformal cyclicAMI pair, scalar T and vector V fields set from the
# cell centres (stored, with OpenFOAM v2412's raw surfaces, in
# tests/solvers/data/v2412TopoCutsCoupled). vela postProcess reads them and
# writes two cuttingPlanes (cellPoint point values) and two isoSurfaces of
# T (one with interpolate); every number within 1e-12 of the largest
# reference magnitude of its column.
# Must-fail control: the same case with the AMI pair as plain walls must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_topo_cuts_coupled_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_topo_cuts_coupled_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_topo_cuts_coupled_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412TopoCutsCoupled"
TOL=${VELA_TOPO_TOL:-1e-12}
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <type of the AMI patches: cyclicAMI or wall>
    local c=$1 t=$2 n1="" n2=""
    if [ "$t" = cyclicAMI ]; then
        n1="neighbourPatch AMI2; transform noOrdering;"
        n2="neighbourPatch AMI1; transform noOrdering;"
    fi
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { hdr dictionary blockMeshDict; cat <<X
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.3) (1 0 0.3) (1 1 0.3) (0 1 0.3)
          (1 0 0) (2 0 0) (2 1 0) (1 1 0) (1 0 0.3) (2 0 0.3) (2 1 0.3) (1 1 0.3));
blocks
(
    hex (0 1 2 3 4 5 6 7) (4 5 2) simpleGrading (1 1.3 1)
    hex (8 9 10 11 12 13 14 15) (3 7 3) simpleGrading (1 0.7 1)
);
boundary
(
    AMI1 { type $t; $n1 faces ((1 2 6 5)); }
    AMI2 { type $t; $n2 faces ((8 12 15 11)); }
    walls
    {
        type wall;
        faces ((0 4 7 3) (9 10 14 13) (0 1 5 4) (8 9 13 12) (3 7 6 2) (11 15 14 10)
               (0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15));
    }
);
X
    } > "$c/system/blockMeshDict"
    { hdr dictionary controlDict; cat <<'X'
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
            a { type cuttingPlane; point (0.9 0.5 0.1); normal (1 0.3 0.2); interpolate true; }
            b { type cuttingPlane; point (1.2 0.4 0.15); normal (0.2 1 0.1); interpolate true; regularise none; }
            i1 { type isoSurface; isoMethod topo; isoField T; isoValue 2.5; interpolate true; }
            i2 { type isoSurfaceTopo; isoField T; isoValue 5; interpolate false; regularise cell; }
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
    { hdr dictionary fvSolution; echo "solvers {}"; } > "$c/system/fvSolution"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" cyclicAMI
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && postProcess -func writeCellCentres > log.cc 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    python3 - "$of/0" <<'PY'
import re, sys
d = sys.argv[1]
s = open(d + '/C').read()
m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\(', s)
n = int(m.group(1))
cs = [tuple(map(float, v.split())) for v in re.findall(r'\(([^()]+)\)', s[m.end():])[:n]]
bf = 'boundaryField\n{\n    AMI1 { type cyclicAMI; }\n    AMI2 { type cyclicAMI; }\n    walls { type zeroGradient; }\n}\n'
def write(name, cls, dims, kind, vals):
    with open(d + '/' + name, 'w') as f:
        f.write('/*---*\\\n| Version:  v2412 |\n\\*---*/\n')
        f.write('FoamFile { version 2.0; format ascii; class %s; object %s; }\n' % (cls, name))
        f.write('dimensions %s;\ninternalField nonuniform List<%s> %d\n(\n%s\n);\n%s' % (dims, kind, n, '\n'.join(vals), bf))
write('T', 'volScalarField', '[0 0 0 1 0 0 0]', 'scalar',
      ['%.17g' % (x * x + 3 * y + 7 * y * y * x + 11 * z * y) for x, y, z in cs])
write('V', 'volVectorField', '[0 1 -1 0 0 0 0]', 'vector',
      ['(%.17g %.17g %.17g)' % (y * x, 2 * z - x * x, x + y * z) for x, y, z in cs])
PY
    rm -f "$of/0/C" "$of/0/Cx" "$of/0/Cy" "$of/0/Cz"
    (cd "$of" && postProcess -time 0 > log.run 2>&1) || { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/fields" "$REF/cuts"
    cp "$of/0/T" "$of/0/V" "$REF/fields/"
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
    if grep -q "AMI1 { type wall" "$c/system/blockMeshDict"; then
        sed -i 's/type cyclicAMI;/type zeroGradient;/' "$c/0/T" "$c/0/V"
    fi
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" postProcess -time 0 > log.run 2>&1) ||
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
makeCase "$c" cyclicAMI
if runCase "$c"; then
    compareAll "$c" || fail=1
else
    fail=1
fi
ctl=$WORK/control
makeCase "$ctl" wall
if runCase "$ctl"; then
    if compareAll "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (AMI pair as walls) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (AMI pair as walls): FAIL as required"
    fi
else
    fail=1
fi
if [ $fail = 0 ]; then
    echo "v2412 topo cuts on coupled patches validation: PASS"
else
    echo "v2412 topo cuts on coupled patches validation: FAIL"
    exit 1
fi

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's topological cuttingPlane in a
# decomposed run (the vortexShed tutorial's zNormal plane): each processor
# cuts its own cells, and the processors' faces, written in processor order,
# are v2412's merged surface face for face. Also the tutorial's forces with
# writeFields: each processor writes its force and moment fields (v2412
# names them without the "<object>:" prefix unless useNamePrefix is set).
#
# The case: one skewed, graded block (8 x 6 x 3 cells) decomposed simple
# (2 2 1), scalar T and vector V fields set from the cell centres (stored,
# with OpenFOAM v2412's raw surfaces of `pimpleFoam -postProcess -parallel`, in
# tests/solvers/data/v2412TopoCutParallel). vela -postProcess -parallel
# writes three cuttingPlanes (cell values; regularise diagcell, none and
# cell) and two with interpolate true (cellPoint point values across the
# processor boundaries; v2412 merges the processors' boundary points), raw
# and one as ascii vtk; every number within 1e-12 of the largest reference
# magnitude of its column, the vtk file identical apart from its first two
# lines. p and U are set from the cell centres too, for forces on the
# walls (writeFields yes): each processor's force and moment files to 1e-12.
# Two patch surfaces with interpolate true in ensight (v2412's default
# interpolationScheme cellPoint): one on a patch the master processor does
# not have, one on two patches; every file identical (binary).
# Must-fail control: the planes and the forces' CofR moved by 1e-6, and the
# first patch surface on the other patch, must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_topo_cut_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_topo_cut_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_topo_cut_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412TopoCutParallel"
TOL=${VELA_TOPO_TOL:-1e-12}
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <shift of the planes>
    local c=$1 s=$2
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { hdr dictionary blockMeshDict; cat <<'X'
vertices ((0 0 0) (1 0 0) (1.1 1 0) (0 0.9 0) (0 0 0.1) (1 0.05 0.12) (1.1 1 0.1) (0 0.9 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (8 6 3) simpleGrading (1 1.5 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (0 1 5 4) (3 7 6 2)); }
    east { type wall; faces ((1 2 6 5)); }
    fb { type patch; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { hdr dictionary decomposeParDict; echo "numberOfSubdomains 4; method simple; coeffs { n (2 2 1); }"; } \
        > "$c/system/decomposeParDict"
    { hdr dictionary controlDict; cat <<X
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
functions
{
    readTV { type readFields; libs (fieldFunctionObjects); fields (T V p U); }
    forces
    {
        type forces; libs (forces); writeControl writeTime;
        patches (walls); CofR ($(python3 -c "print(0.5 + $s)") 0.5 0.05); writeFields yes; rho rhoInf; rhoInf 1;
    }
    cuts
    {
        type surfaces; libs (sampling); writeControl writeTime;
        surfaceFormat raw; fields (T V); interpolationScheme cellPoint;
        surfaces
        {
            a { type cuttingPlane; point (0.5 0.5 $(python3 -c "print(0.047 + $s)")); normal (0.1 0.05 1); }
            b { type cuttingPlane; point ($(python3 -c "print(0.52 + $s)") 0.4 0.05); normal (1 0.3 0.2); regularise none; }
            c { type cuttingPlane; point (0.3 $(python3 -c "print(0.61 + $s)") 0.05); normal (0.2 1 0.4); regularise cell; }
            d { type cuttingPlane; point (0.5 0.5 $(python3 -c "print(0.047 + $s)")); normal (0.1 0.05 1); interpolate true; }
            e { type cuttingPlane; point ($(python3 -c "print(0.52 + $s)") 0.4 0.05); normal (1 0.3 0.2); interpolate true; }
        }
    }
    vcuts
    {
        type surfaces; libs (sampling); writeControl writeTime;
        surfaceFormat vtk; formatOptions { vtk { format ascii; } } fields (T V); interpolationScheme cellPoint;
        surfaces { d { type cuttingPlane; point (0.5 0.5 $(python3 -c "print(0.047 + $s)")); normal (0.1 0.05 1); interpolate true; } }
    }
    pcuts
    {
        type surfaces; libs (sampling); writeControl writeTime;
        surfaceFormat ensight; fields (T V);
        surfaces
        {
            e { type patch; patches ($([ "$s" = 0 ] && echo east || echo walls)); interpolate true; }
            w { type patch; patches (walls east); interpolate true; }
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
bf = 'boundaryField\n{\n    walls { type zeroGradient; }\n    east { type zeroGradient; }\n    fb { type zeroGradient; }\n}\n'
def write(name, cls, dims, kind, vals):
    with open(d + '/' + name, 'w') as f:
        f.write('/*---*\\\n| Version:  v2412 |\n\\*---*/\n')
        f.write('FoamFile { version 2.0; format ascii; class %s; object %s; }\n' % (cls, name))
        f.write('dimensions %s;\ninternalField nonuniform List<%s> %d\n(\n%s\n);\n%s' % (dims, kind, n, '\n'.join(vals), bf))
write('T', 'volScalarField', '[0 0 0 1 0 0 0]', 'scalar',
      ['%.17g' % (x * x + 3 * y + 7 * y * y * x + 11 * z * y) for x, y, z in cs])
write('V', 'volVectorField', '[0 1 -1 0 0 0 0]', 'vector',
      ['(%.17g %.17g %.17g)' % (y * x, 2 * z - x * x, x + y * z) for x, y, z in cs])
write('p', 'volScalarField', '[0 2 -2 0 0 0 0]', 'scalar',
      ['%.17g' % (0.3 * x * y + z * z - 0.1 * x) for x, y, z in cs])
write('U', 'volVectorField', '[0 1 -1 0 0 0 0]', 'vector',
      ['(%.17g %.17g %.17g)' % (x * x - y, z + x * y, 0.5 * y * y) for x, y, z in cs])
PY
    rm -f "$of/0/C" "$of/0/Cx" "$of/0/Cy" "$of/0/Cz"
    (cd "$of" && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 pimpleFoam -postProcess -parallel -time 0 > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/fields" "$REF/cuts" "$REF/forces"
    cp "$of/0/T" "$of/0/V" "$of/0/p" "$of/0/U" "$REF/fields/"
    cp "$of/postProcessing/cuts/0/"*.raw "$REF/cuts/"
    cp -r "$of/postProcessing/pcuts" "$REF/pcuts"
    sed 1,2d "$of/postProcessing/vcuts/0/d.vtp" > "$REF/cuts/d.vtp"
    for p in 0 1 2 3; do
        for f in force moment; do cp "$of/processor$p/0/$f" "$REF/forces/$f.$p"; done
    done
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
    # (vela postProcess runs serially: the solver's -postProcess here.)
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 "$BUILD/vela" -postProcess -parallel -time 0 > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

# The numbers of a field file (internal and boundary values, in order).
fieldNumbers() {  # <file> <out>
    python3 - "$1" "$2" <<'PY'
import re, sys
s = open(sys.argv[1]).read()
s = s[s.index('internalField'):]
nums = re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', re.sub(r'List<vector>|procBoundary\d+to\d+', ' ', s))
open(sys.argv[2], 'w').write('\n'.join(nums) + '\n')
PY
}

compareAll() {  # <dir>
    local c=$1 bad=0 f p
    for f in "$REF/cuts/"*.raw; do
        compareTables "$c/postProcessing/cuts/0/$(basename "$f")" "$f" || bad=1
    done
    # The ensight patch surfaces (binary): every file identical, the
    # geometry's writer line (its third 80-byte string) apart.
    python3 - "$REF/pcuts" "$c/postProcessing/pcuts" <<'PY' || bad=1
import os, sys
ref, out = sys.argv[1], sys.argv[2]
ok = True
for root, _, files in os.walk(ref):
    for f in sorted(files):
        r = os.path.join(root, f)
        o = os.path.join(out, os.path.relpath(r, ref))
        a = open(r, 'rb').read()
        b = open(o, 'rb').read() if os.path.exists(o) else None
        if f == 'geometry' and b is not None and len(a) == len(b):
            a, b = a[:160] + a[240:], b[:160] + b[240:]
        same = a == b
        print('  pcuts/%s: %s' % (os.path.relpath(r, ref), 'identical' if same else 'differs  FAILED'))
        ok = ok and same
sys.exit(0 if ok else 1)
PY
    if cmp -s "$REF/cuts/d.vtp" <(sed 1,2d "$c/postProcessing/vcuts/0/d.vtp" 2> /dev/null); then
        echo "  d.vtp: identical"
    else
        echo "  d.vtp: differs  FAILED"
        bad=1
    fi
    for p in 0 1 2 3; do
        for f in force moment; do
            if [ ! -f "$c/processor$p/0/$f" ]; then
                echo "  processor$p/0/$f: missing  FAILED"
                bad=1
                continue
            fi
            fieldNumbers "$REF/forces/$f.$p" "$c/ref.$f.$p"
            fieldNumbers "$c/processor$p/0/$f" "$c/vela.$f.$p"
            compareTables "$c/vela.$f.$p" "$c/ref.$f.$p" || bad=1
        done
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
        echo "must-fail control (planes and CofR moved by 1e-6) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (planes and CofR moved by 1e-6): FAIL as required"
    fi
else
    fail=1
fi
if [ $fail = 0 ]; then
    echo "v2412 topo cuttingPlane in a decomposed run validation: PASS"
else
    echo "v2412 topo cuttingPlane in a decomposed run validation: FAIL"
    exit 1
fi

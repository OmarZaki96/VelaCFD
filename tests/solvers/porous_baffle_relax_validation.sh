#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the face values of a jump cyclic (porousBafflePressure)
# after simpleFoam's pressure relaxation, and of the jump written with p.
# A user's own case: 2-D duct, kEpsilon, a porous filter baffle (cyclic pair
# with porousBafflePressure) and a thin wall plate, both made by topoSet +
# createBaffles, surfaceFieldValue on the filter patch
# (data/porousBaffleRelax/case.tar.gz, 30 SIMPLE iterations, p relaxed 0.2).
#
# OpenFOAM's p.relax() blends the boundary values as well and does not
# evaluate the coupled patches again before they are written or sampled:
#  - v1912 (and the Foundation releases) keep the blend of the jump cyclic
#    values;
#  - v2412 re-evaluates the blended field's coupled patches as plain cyclics,
#    so the values are the cyclic interpolation without the jump.
# VelaCFD used to re-evaluate them with the jump: the filter's areaAverage(p)
# was 11.6 instead of v2412's 5.55, with no warning. Also OpenFOAM writes the
# owner's current jump (VelaCFD wrote the file's `jump uniform 0`).
# Compared with OpenFOAM v2412 and v1912 (reference/<version>/{p,U}.gz and
# pf.dat): cell fields, both filter patches' values and the written jump to
# 1e-7 relative (the codes agree to about 1e-9 after 30 iterations), and
# every row of the surfaceFieldValue file.
# Must-fail control: D 700 -> 710 must FAIL the comparison.
#
# Usage: tests/solvers/porous_baffle_relax_validation.sh <build-dir> [work-dir]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: $0 <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/porousBaffleRelax"
TOL=1e-7
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact
FAILED=""

# run <dir> <version>: unpack, mesh, baffles, solve.
run() {
    rm -rf "${1:?}"; mkdir -p "$1"; tar -xzf "$DATA/case.tar.gz" -C "$1"
    if [ "$2" = v1912 ]; then
        sed -i 's/Version:  v2412/Version:  v1912/' "$1"/0/* "$1"/constant/* "$1"/system/*
    fi
    (cd "$1" && "$BUILD/vela" blockMesh > log.bm 2>&1 && "$BUILD/vela" topoSet > log.ts 2>&1 &&
        "$BUILD/vela" createBaffles -overwrite > log.cb 2>&1 && "$BUILD/vela" > log.run 2>&1)
}

# compare <case> <version>: 0 if every check passes.
compare() {
    python3 - "$1" "$DATA/$2" "$TOL" <<'EOF'
import gzip, re, sys
case, ref, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
ok = True

def lists(text):
    out = {}
    m = re.search(r'internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(', text)
    def nums(s):
        return [float(x) for x in re.findall(r'[-+0-9.eE]+', s)]
    i = text.index('internalField'); j = text.index('boundaryField')
    out['internal'] = nums(text[i:j].split('(', 1)[1].rsplit(')', 1)[0])
    for pt in ('filter_master', 'filter_slave'):
        k = text.index('\n    ' + pt + '\n'); blk = text[k:text.index('\n    }', k)]
        for key in ('value', 'jump'):
            mm = re.search(key + r'\s+(nonuniform\s+List<\w+>\s*\n?\d+\s*\n?\((.*?)\)\s*;|uniform\s+([^;]+);)', blk, re.S)
            if mm:
                out[pt + '.' + key] = nums(mm.group(2) if mm.group(2) is not None else mm.group(3))
    return out

def close(a, b):
    if len(a) != len(b):
        return False, float('inf')
    scale = max([abs(x) for x in b] + [1e-30])
    d = max([abs(x - y) for x, y in zip(a, b)] + [0.0])
    return d <= tol * scale, d / scale

for f in ('p', 'U'):
    A = lists(open(f'{case}/30/{f}').read())
    B = lists(gzip.open(f'{ref}/{f}.gz', 'rt').read())
    for k in sorted(set(A) | set(B)):
        if k not in A or k not in B:
            print(f'   {f} {k}: written by {"VelaCFD" if k in A else "OpenFOAM"} only'); ok = False; continue
        good, rel = close(A[k], B[k])
        print(f'   {f} {k}: rel {rel:.2e}' + ('' if good else '  DIFFERS'))
        ok = ok and good

def rows(p):
    return [[float(x) for x in re.findall(r'[-+0-9.eE]+', l)] for l in open(p) if not l.startswith('#')]
A, B = rows(f'{case}/postProcessing/pf/0/surfaceFieldValue.dat'), rows(f'{ref}/pf.dat')
worst = 0.0
good = len(A) == len(B)
for a, b in zip(A, B):
    g, rel = close(a, b); good = good and g; worst = max(worst, rel)
print(f'   surfaceFieldValue {len(A)} rows: rel {worst:.2e}' + ('' if good else '  DIFFERS'))
ok = ok and good
sys.exit(0 if ok else 1)
EOF
}

for v in v2412 v1912; do
    echo "== $v"
    if run "$WORK/$v" "$v"; then
        compare "$WORK/$v" "$v" || FAILED="$FAILED $v"
    else
        tail -n 5 "$WORK/$v"/log.*; FAILED="$FAILED $v-run"
    fi
done

echo "== must-fail control: D 700 -> 710 (v2412)"
rm -rf "$WORK/control"; mkdir -p "$WORK/control"; tar -xzf "$DATA/case.tar.gz" -C "$WORK/control"
sed -i 's/ D 700;/ D 710;/' "$WORK/control/system/createBafflesDict"
grep -q " D 710;" "$WORK/control/system/createBafflesDict" || FAILED="$FAILED control-setup"
if (cd "$WORK/control" && "$BUILD/vela" blockMesh > log.bm 2>&1 && "$BUILD/vela" topoSet > log.ts 2>&1 &&
    "$BUILD/vela" createBaffles -overwrite > log.cb 2>&1 && "$BUILD/vela" > log.run 2>&1) &&
    compare "$WORK/control" v2412 > /dev/null; then
    echo "   control passed: the comparison cannot see the change"; FAILED="$FAILED control"
else
    echo "   must-fail control: detected (as required)"
fi

if [ -n "$FAILED" ]; then echo "FAIL:$FAILED"; exit 1; fi
echo "PASS"

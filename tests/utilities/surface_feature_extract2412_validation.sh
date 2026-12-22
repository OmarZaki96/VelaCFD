#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's surfaceFeatureExtract with `curvature yes` (the point
# curvature file <name>.curvature and, with writeVTK, the <name>.vtp
# surface) against the files and logs v2412 wrote for the same synthetic
# cases (stored gzipped in tests/utilities/data/surfaceFeatureExtract2412;
# CI has no v2412):
#   ascii    a noisy icosphere (OBJ, writeVTK yes, geometricTestOnly) and a
#            cube (STL, curvature only), ascii, writePrecision 17
#   binary   a noisy, stretched icosphere as binary STL, binary writeFormat
# Every file under constant/ (from its FoamFile line on) and the log from
# "Create time" on (times and case path masked) must be identical. Must-fail
# control: the cases with one sphere vertex moved by 0.01 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/surface_feature_extract2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "surface_feature_extract2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: surface_feature_extract2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/surfaceFeatureExtract2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

SFE=("$BUILD/vela" surfaceFeatureExtract)
[ "${MAKE_REFERENCE:-}" = 1 ] && SFE=(surfaceFeatureExtract)

CASES="ascii binary"

generate() {  # out dir, shift of sphere vertex 0
    python3 - "$1" "$2" << 'EOF'
import math, os, random, struct, sys
root, shift = sys.argv[1], float(sys.argv[2])
banner = ('/*--------------------------------*- C++ -*----------------------------------*\\\n'
          '| =========                 |                                                 |\n'
          '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
          '|  \\\\    /   O peration     | Version:  v2412                                 |\n'
          '|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n'
          '|    \\\\/     M anipulation  |                                                 |\n'
          '\\*---------------------------------------------------------------------------*/\n')


def icosphere(level, rng, noise, stretch):
    t = (1 + 5 ** 0.5) / 2
    pts = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
           (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    tris = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2),
            (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11),
            (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    for _ in range(level):
        mid, new = {}, []

        def m(a, b):
            k = (min(a, b), max(a, b))
            if k not in mid:
                pa, pb = pts[a], pts[b]
                pts.append(tuple((pa[i] + pb[i]) / 2 for i in range(3)))
                mid[k] = len(pts) - 1
            return mid[k]
        for a, b, c in tris:
            ab, bc, ca = m(a, b), m(b, c), m(c, a)
            new += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        tris = new
    out = []
    for p in pts:
        r = math.sqrt(sum(x * x for x in p)) / (1 + noise * (rng.random() - 0.5))
        out.append((stretch[0] * p[0] / r, stretch[1] * p[1] / r, stretch[2] * p[2] / r))
    out[0] = (out[0][0] + shift, out[0][1], out[0][2])
    return out, tris


def case(name, entries, fmt, prec):
    d = os.path.join(root, name)
    os.makedirs(os.path.join(d, 'system'), exist_ok=True)
    os.makedirs(os.path.join(d, 'constant', 'triSurface'), exist_ok=True)
    with open(os.path.join(d, 'system', 'controlDict'), 'w') as f:
        f.write(banner + 'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n'
                'application none; startFrom startTime; startTime 0; stopAt endTime; endTime 1;\n'
                'deltaT 1; writeControl timeStep; writeInterval 1; writeFormat %s;\n'
                'writePrecision %d; writeCompression off; timeFormat general; timePrecision 6;\n' % (fmt, prec))
    body = ''.join('%s\n{\n    extractionMethod extractFromSurface;\n%s}\n\n' % (k, ''.join('    %s\n' % x for x in v))
                   for k, v in entries)
    with open(os.path.join(d, 'system', 'surfaceFeatureExtractDict'), 'w') as f:
        f.write(banner + 'FoamFile { version 2.0; format ascii; class dictionary; object surfaceFeatureExtractDict; }\n\n'
                + body)
    return os.path.join(d, 'constant', 'triSurface')


ts = case('ascii', [
    ('ball.obj', ['includedAngle 150;', 'geometricTestOnly yes;', 'curvature yes;', 'writeVTK yes;', 'writeObj no;']),
    ('box.stl', ['includedAngle 150;', 'curvature yes;', 'writeObj no;']),
], 'ascii', 17)
p, t = icosphere(2, random.Random(7), 0.05, (1, 1, 1))
with open(os.path.join(ts, 'ball.obj'), 'w') as f:
    f.write(''.join('v %.17g %.17g %.17g\n' % q for q in p))
    f.write(''.join('f %d %d %d\n' % (a + 1, b + 1, c + 1) for a, b, c in t))
cp = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
ct = [(0, 3, 2), (0, 2, 1), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4), (2, 3, 7), (2, 7, 6), (1, 2, 6), (1, 6, 5),
      (0, 4, 7), (0, 7, 3)]
with open(os.path.join(ts, 'box.stl'), 'w') as f:
    f.write('solid box\n')
    for a, b, c in ct:
        f.write(' facet normal 0 0 0\n  outer loop\n' + ''.join('   vertex %g %g %g\n' % cp[v] for v in (a, b, c))
                + '  endloop\n endfacet\n')
    f.write('endsolid box\n')

ts = case('binary', [('egg.stl', ['includedAngle 120;', 'curvature yes;', 'writeVTK yes;', 'writeObj no;'])],
          'binary', 12)
p, t = icosphere(3, random.Random(11), 0.02, (2, 1, 0.7))
with open(os.path.join(ts, 'egg.stl'), 'wb') as f:
    f.write(b'egg'.ljust(80, b' ') + struct.pack('<I', len(t)))
    for a, b, c in t:
        f.write(struct.pack('<3f', 0, 0, 0) + b''.join(struct.pack('<3f', *p[v]) for v in (a, b, c)) + b'\0\0')
EOF
}

logBody() {  # log, case -> the log from "Create time" on, times and case path masked
    sed -n '/^Create time/,$p' "$1" | grep -v '^ExecutionTime' | sed "s|$2|CASE|g"
}

run() {  # generated cases dir, out dir
    local g=$1 o=$2 c
    mkdir -p "$o"
    for c in $CASES; do
        (cd "$g/$c" && "${SFE[@]}" > log.surfaceFeatureExtract 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$g/$c" "$o/$c" constant
        logBody "$g/$c/log.surfaceFeatureExtract" "$g/$c" > "$o/$c.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control" "$WORK/out" "$WORK/out-control"
generate "$WORK/cases" 0
generate "$WORK/control" 0.01

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v surfaceFeatureExtract > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out"
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for c in $CASES; do
        gzip -9n -c "$WORK/out/$c" > "$REF/$c.gz"
        gzip -9n -c "$WORK/out/$c.log" > "$REF/$c.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every case matches
    local r=0 c x
    for c in $CASES; do
        for x in "$c" "$c.log"; do
            if [ -f "$1/$x" ] && cmp -s <(gunzip -c "$REF/$x.gz") "$1/$x"; then
                echo "  $x identical"
            else
                echo "  $x differs from v2412's"; r=1
            fi
        done
    done
    return $r
}

fail=0
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/cases/*/log.surfaceFeatureExtract; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one sphere vertex moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then
    echo "== surfaceFeatureExtract2412 validation: PASS"
else
    echo "== surfaceFeatureExtract2412 validation: FAIL"; exit 1
fi

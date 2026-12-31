#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's areaWrite ensight output against a
# reference that OpenFOAM v2412's surfactantFoam wrote for the same case
# (OpenFOAM v1912, which CI installs, writes another layout), stored in
# tests/finiteArea/data/v2412AreaWrite.
#
# Case: the v1912 planeTransport tutorial with a v2412 banner and v2412's
# finite-area layout (system/finite-area, 0/finite-area), converged solves, 3 steps,
# areaWrite of all area fields at every step. v2412 differs from v1912 in:
# the area mesh is "region0" (areaWrite/region0/region0.case), ensight files
# are binary unless formatOptions say otherwise, the geometry is "Written by
# OpenFOAM 2412", fieldsDict is the writer's state file (times first, quoted
# types) and there are no centres or faceAreaNormals fields.
# Compared: every file under postProcessing/areaWrite: the same names, text
# files equal up to numbers within 1e-9, binary float32 words within 1e-6 of
# the file's largest value.
#
# Must-fail control: the inlet Cs is 1.001 instead of 1.
#
# v2306 leg: the same case with a v2306 banner against OpenFOAM v2306's
# output (data/v2306AreaWrite): the area mesh is "faMesh" (named after its
# region from v2406), ascii by default (binary from v2312), and the state
# file's types are unquoted (quoted from v2406).
#
# v2212 leg: the v2212 case against OpenFOAM v2212's output
# (data/v2212AreaWrite): v2212 also writes the registered internal area
# fields, the face areas S among them (unregistered from v2306).
# MAKE_REFERENCE=1 (or 2306, 2212) with OpenFOAM v2412 (v2306) sourced rewrites the stored reference
# (the meshes are made by the given VelaCFD build in both runs).
#
# Usage: tests/finiteArea/v2412_area_write_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_area_write_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_area_write_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412AreaWrite"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${PLANE_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials "${FOAM_TUTORIALS:-}"; do
    if [ -n "$d" ] && [ -d "$d/finiteArea/surfactantFoam/planeTransport" ]; then
        TUT=$d/finiteArea/surfactantFoam/planeTransport
        break
    fi
done
[ -n "$TUT" ] || { echo "the planeTransport tutorial was not found (set PLANE_TUTORIALS)"; exit 1; }

makeCase() {  # dir inlet-Cs [release]
    rm -rf "${1:?}"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1/constant/polyMesh"
    # v2412 layout: the area mesh dictionaries in system/finite-area (v2306
    # reads only v1912's).
    local fa=""
    if [ "${3:-2412}" -ge 2406 ]; then
        fa=finite-area/
        mkdir -p "$1/system/finite-area"
        mv "$1/constant/faMesh/faMeshDefinition" "$1/system/faSchemes" "$1/system/faSolution" "$1/system/finite-area/"
        rm -rf "$1/constant/faMesh"
        mkdir -p "$1/0/finite-area"
        mv "$1/0/Cs" "$1/0/Us" "$1/0/finite-area/"
    fi
    python3 - "$1" "$2" "${3:-2412}" "$fa" <<'PY'
import re, sys
case, cs, rel, fa = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
p = case + '/system/controlDict'
s = open(p).read()
s = s.replace('Version:  v1912', 'Version:  v' + rel)
for k, v in (('endTime', '0.3'), ('writeControl', 'timeStep'), ('writeInterval', '1')):
    s, n = re.subn(r'\n%s\s+[^;]*;' % k, '\n%s %s;' % (k, v), s)
    if n != 1:
        sys.exit('controlDict: no ' + k)
s += '\nwritePrecision 15;\n'
open(p, 'w').write(s)
p = case + '/system/' + fa + 'faSolution'
t = open(p).read()
t = re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-15;', t)
t = re.sub(r'relTol\s+[^;]*;', 'relTol 0;', t)
open(p, 'w').write(t)
p = case + '/0/' + fa + 'Cs'
s = open(p).read()
s, n = re.subn(r'(type fixedValue;\s*value uniform )1;', r'\g<1>%s;' % cs, s)
if n != 1:
    sys.exit(p + ': no fixedValue inlet')
open(p, 'w').write(s)
PY
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1) ||
        { echo "mesh failed in $1"; exit 1; }
}

compare() {  # ref-dir got-dir
    python3 - "$1" "$2" <<'PY'
import math, os, re, struct, sys
ref, got = sys.argv[1], sys.argv[2]
num = r'-?\d+\.?\d*(?:[eE][-+]?\d+)?'
def files(d):
    return sorted(os.path.relpath(os.path.join(r, f), d) for r, _, fs in os.walk(d) for f in fs)
fr, fg = files(ref), files(got)
ok = fr == fg
if not ok:
    print('  file names differ:', sorted(set(fr) ^ set(fg)))
for f in sorted(set(fr) & set(fg)):
    a, b = open(os.path.join(ref, f), 'rb').read(), open(os.path.join(got, f), 'rb').read()
    if b'\0' in a or b'\0' in b:
        if len(a) != len(b):
            print(f'  {f}: binary sizes {len(a)} and {len(b)} FAIL'); ok = False; continue
        n = len(a) // 4
        x, y = struct.unpack('<%df' % n, a[:4 * n]), struct.unpack('<%df' % n, b[:4 * n])
        # The largest value, leaving out the words of the 80-character text
        # records (printable characters or padding).
        text = lambda w: all(c == 0 or 32 <= c < 127 for c in w)
        big = max((abs(x[i]) for i in range(n) if not text(a[4 * i:4 * i + 4]) and math.isfinite(x[i])), default=0)
        d = 0.0
        for i in range(n):
            if a[4 * i:4 * i + 4] != b[4 * i:4 * i + 4]:
                d = max(d, abs(x[i] - y[i]) / max(1e-300, big) if math.isfinite(x[i] - y[i]) else math.inf)
        good = d <= 1e-6
    else:
        a, b = a.decode(), b.decode()
        if re.sub(num, 'N', a).split() != re.sub(num, 'N', b).split():
            print(f'  {f}: layout DIFFERS'); ok = False; continue
        na, nb = [float(v) for v in re.findall(num, a)], [float(v) for v in re.findall(num, b)]
        d = max((abs(p - q) / max(abs(p), 1e-300) for p, q in zip(na, nb) if p != q), default=0.0)
        good = d <= 1e-9
    ok &= good
    if not good or f.endswith(('.case', 'fieldsDict', '00000002/Cs')):
        print(f'  {f}: max relative difference = {d:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

REF2306="$HERE/data/v2306AreaWrite"
REF2212="$HERE/data/v2212AreaWrite"
if [ "${MAKE_REFERENCE:-0}" = 1 ] || [ "${MAKE_REFERENCE:-0}" = 2306 ] || [ "${MAKE_REFERENCE:-0}" = 2212 ]; then
    command -v surfactantFoam >/dev/null || { echo "OpenFOAM is not sourced"; exit 1; }
    c="$WORK/of"
    if [ "$MAKE_REFERENCE" = 2306 ]; then REF=$REF2306; makeCase "$c" 1 2306
    elif [ "$MAKE_REFERENCE" = 2212 ]; then REF=$REF2212; makeCase "$c" 1 2212
    else makeCase "$c" 1; fi
    (cd "$c" && surfactantFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; tail -20 "$c/log.run"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    (cd "$c/postProcessing/areaWrite" && tar -cf - .) | gzip -9 -n > "$REF/areaWrite.tar.gz"
    echo "== reference written: $REF"
    exit 0
fi

run() {  # dir
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" > log.run 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.run"; exit 1; }
}

r="$WORK/reference"
rm -rf "${r:?}"
mkdir -p "$r"
gunzip -c "$REF/areaWrite.tar.gz" | (cd "$r" && tar -xf -)

fail=0
echo "== v2412 areaWrite ensight output (planeTransport, surfactantFoam)"
c="$WORK/case"
makeCase "$c" 1
run "$c"
compare "$r" "$c/postProcessing/areaWrite" || fail=1

echo "== must-fail control: inlet Cs 1.001"
c="$WORK/control"
makeCase "$c" 1.001
run "$c"
if compare "$r" "$c/postProcessing/areaWrite"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== v2306 areaWrite ensight output"
r6="$WORK/reference2306"
rm -rf "${r6:?}"
mkdir -p "$r6"
gunzip -c "$REF2306/areaWrite.tar.gz" | (cd "$r6" && tar -xf -)
c="$WORK/case2306"
makeCase "$c" 1 2306
run "$c"
compare "$r6" "$c/postProcessing/areaWrite" || fail=1
echo "== must-fail control: the v2412 case against v2306's output"
if compare "$r6" "$WORK/case/postProcessing/areaWrite"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== v2212 areaWrite ensight output (adds the registered face areas S)"
r2="$WORK/reference2212"
rm -rf "${r2:?}"
mkdir -p "$r2"
gunzip -c "$REF2212/areaWrite.tar.gz" | (cd "$r2" && tar -xf -)
c="$WORK/case2212"
makeCase "$c" 1 2212
run "$c"
compare "$r2" "$c/postProcessing/areaWrite" || fail=1
echo "== must-fail control: the v2306 case against v2212's output"
if compare "$r2" "$WORK/case2306/postProcessing/areaWrite"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "v2412_area_write_validation: PASS" || { echo "v2412_area_write_validation: FAIL"; exit 1; }

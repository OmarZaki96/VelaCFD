#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's multiFieldValue function object (and
# writeToFile no in its functions). OpenFOAM v1912, which CI installs, has
# no multiFieldValue, so the results are compared with a reference that
# OpenFOAM v2412's simpleFoam computed for the same case, stored in
# tests/functionObjects/data/multiFieldValueV2412.
#
# Case: the v1912 pitzDaily tutorial (simpleFoam), 6 iterations, tight
# solver tolerances. Function objects, written every iteration:
#   pDiff:    subtract of inlet and outlet areaAverage(p U) (a scalar and a
#             vector group; the entries grouped by type as v2412 lists a
#             function's results);
#   pRatio:   divide (by |value| + SMALL) of inlet and outlet areaAverage(p);
#   cmpt:     cmptDivide of the inlet and lowerWall areaAverage(U);
#   extremes: min, max and average of three regions (resultFields picks one
#             entry of a two-field function) - three objects;
#   vols:     sum of a volFieldValue volAverage and a surfaceFieldValue sum.
# Compared: every multiFieldValue.dat (header, layout and numbers within
# 1e-8 relative; absolute below 1e-12). The functions write no files of
# their own (writeToFile no): their postProcessing directories must not
# exist.
#
# Must-fail control: pDiff's outlet region on lowerWall must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (the mesh is made by the given VelaCFD build in both runs).
#
# Usage: tests/functionObjects/multi_field_value_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "multi_field_value_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: multi_field_value_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/multiFieldValueV2412"
TOL=${VELA_MFV_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

TUT=""
for d in "${PITZ_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials "${FOAM_TUTORIALS:-}"; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then
        TUT=$d/incompressible/simpleFoam/pitzDaily
        break
    fi
done
[ -n "$TUT" ] || { echo "the pitzDaily tutorial was not found (set PITZ_TUTORIALS)"; exit 1; }

makeCase() {  # dir outletPatch
    rm -rf "${1:?}"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1/constant/polyMesh"
    python3 - "$1" "$2" <<'PY'
import re, sys
case, outlet = sys.argv[1], sys.argv[2]
p = case + '/system/controlDict'
s = open(p).read()
s = re.sub(r'\nfunctions\s*\{.*\}\s*\n', '\n', s, flags=re.S)
for k, v in (('endTime', '6'), ('writeInterval', '6'), ('writePrecision', '12')):
    s, n = re.subn(r'\n%s\s+[^;]*;' % k, '\n%s %s;' % (k, v), s)
    if n != 1:
        sys.exit('controlDict: no ' + k)
def sfv(region, fields, op='areaAverage', extra=''):
    return ('{ type surfaceFieldValue; libs (fieldFunctionObjects); operation %s; regionType patch; '
            'name %s; fields (%s); writeFields no; writeToFile no; log no; %s}' % (op, region, fields, extra))
s += '''
functions
{
    pDiff
    {
        type multiFieldValue; libs (fieldFunctionObjects); operation subtract;
        functions { inlet %s outlet %s }
    }
    pRatio
    {
        type multiFieldValue; libs (fieldFunctionObjects); operation divide;
        functions { inlet %s outlet %s }
    }
    cmpt
    {
        type multiFieldValue; libs (fieldFunctionObjects); operation cmptDivide;
        functions { inlet %s wall %s }
    }
''' % (sfv('inlet', 'p U'), sfv(outlet, 'p U'), sfv('inlet', 'p'), sfv('outlet', 'p'),
       sfv('inlet', 'U'), sfv('lowerWall', 'U'))
for op in ('min', 'max', 'average'):
    s += '''    %s3
    {
        type multiFieldValue; libs (fieldFunctionObjects); operation %s;
        functions { a %s b %s c %s }
    }
''' % (op, op, sfv('inlet', 'p'), sfv('outlet', 'p'),
       sfv('upperWall', 'U p', extra='resultFields (areaAverage(upperWall,p)); '))
s += '''    vols
    {
        type multiFieldValue; libs (fieldFunctionObjects); operation sum;
        functions
        {
            v { type volFieldValue; libs (fieldFunctionObjects); operation volAverage; regionType all; fields (U); writeFields no; writeToFile no; log no; }
            s %s
        }
    }
}
''' % sfv('outlet', 'U', op='sum')
open(p, 'w').write(s)
p = case + '/system/fvSolution'
s = open(p).read()
s = re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-12;', s)
s = re.sub(r'relTol\s+[^;]*;', 'relTol 0;', s)
open(p, 'w').write(s)
PY
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $1"; exit 1; }
}

FOS="pDiff pRatio cmpt min3 max3 average3 vols"

extract() {  # case out
    rm -rf "${2:?}"
    mkdir -p "$2"
    local f
    for f in $FOS; do
        cp "$1/postProcessing/$f/0/multiFieldValue.dat" "$2/$f.dat"
    done
    # writeToFile no: the functions write nothing of their own.
    for f in "$1"/postProcessing/*:*; do
        [ -e "$f" ] && echo "unexpected output $f" > "$2/unexpected"
    done
    return 0
}

compare() {  # ref dir
    python3 - "$1" "$2" "$TOL" <<'PY'
import os, re, sys
ref, got, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
num = r'-?\d+\.?\d*(?:[eE][-+]?\d+)?'
ok = True
for f in sorted(set(os.listdir(ref)) | set(os.listdir(got))):
    if not (os.path.exists(os.path.join(ref, f)) and os.path.exists(os.path.join(got, f))):
        print(f'  {f}: only in {"the reference" if os.path.exists(os.path.join(ref, f)) else "the run"}')
        ok = False
        continue
    a, b = open(os.path.join(ref, f)).read(), open(os.path.join(got, f)).read()
    if re.sub(num, 'N', a) != re.sub(num, 'N', b):
        print(f'  {f}: layout DIFFERS')
        ok = False
        continue
    na, nb = [float(x) for x in re.findall(num, a)], [float(x) for x in re.findall(num, b)]
    d = max((abs(x - y) / max(abs(x), 1e-12) for x, y in zip(na, nb)), default=0)
    good = d <= tol
    ok &= good
    print(f'  {f}: max relative difference = {d:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v simpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    c="$WORK/of"
    makeCase "$c" outlet
    (cd "$c" && simpleFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
    extract "$c" "$REF"
    echo "== reference written: $REF"
    exit 0
fi

run() {  # dir
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" -strict > log.run 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.run"; exit 1; }
}

fail=0
echo "== multiFieldValue (pitzDaily, simpleFoam)"
c="$WORK/case"
makeCase "$c" outlet
run "$c"
extract "$c" "$c.out"
compare "$REF" "$c.out" || fail=1

echo "== must-fail control: pDiff's outlet region on lowerWall"
c="$WORK/control"
makeCase "$c" lowerWall
run "$c"
extract "$c" "$c.out"
if compare "$REF" "$c.out"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "multi_field_value_v2412_validation: PASS" || { echo "multi_field_value_v2412_validation: FAIL"; exit 1; }

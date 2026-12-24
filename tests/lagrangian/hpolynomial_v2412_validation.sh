#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412 hPolynomial enthalpy reference, through liquid evaporation.
#
# v1912 offsets the hPolynomial enthalpy so that it equals Hf at Tstd; v2412
# offsets it to Href (default 0) at Tref (default Tstd), less the equation of
# state's H(Pstd, Tref). The absolute enthalpy of a v2412 carrier specie so
# leaves out its heat of formation, and liquidEvaporation's
# enthalpyDifference (carrier Ha less the liquid's h) changes by -Hf: for
# water vapour 1.34e7 J/kg, which cools v2412's droplets several times
# faster than v1912's.
#
# The case is the parcelInBox tutorial (copied at run time: a single water
# droplet evaporating in hot air, hPolynomial carrier, enthalpyDifference),
# its controlDict banner set to v2412, every linear solver converged to
# 1e-14 (absolute, relTol 0), written with 17 digits. At 0.1 ... 0.5 s the
# droplet's T must match the stored v2412 reference within 1e-8 and its d
# within 1e-7 (relative; the droplet is nearly at rest, so its Reynolds
# number is round-off and sqrt(Re) in the Sherwood number amplifies it), and
# at 0.5 s the carrier T and H2O within 1e-9 of their maxima.
#
# Must-fail control: the same case with the v1912 banner (v1912 enthalpy)
# must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/hpolynomial_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "hpolynomial_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: hpolynomial_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/hPolynomialV2412/reference.txt"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

TUT=""
for d in "${REACTING_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials "${FOAM_TUTORIALS:-}"; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/reactingParcelFoam/parcelInBox" ]; then
        TUT=$d/lagrangian/reactingParcelFoam/parcelInBox
        break
    fi
done
[ -n "$TUT" ] || { echo "the parcelInBox tutorial was not found (set REACTING_TUTORIALS)"; exit 1; }

makeCase() {  # dir version
    rm -rf "${1:?}"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1/constant/polyMesh"
    python3 - "$1" "$2" <<'PY'
import re, sys
case, version = sys.argv[1], sys.argv[2]
def edit(path, f):
    p = case + '/' + path
    s = open(p).read()
    s2 = f(s)
    if s2 == s and version != 'v1912':
        sys.exit('edit had no effect on ' + p)
    open(p, 'w').write(s2)
edit('system/controlDict', lambda s: re.sub(r'Version:\s+v\d+', 'Version:  ' + version, s, count=1))
edit('system/controlDict', lambda s: re.sub(r'\nwritePrecision\s+[^;]+;', '\nwritePrecision  17;', s))
def tight(s):
    s = re.sub(r'tolerance\s+[^;]+;', 'tolerance       1e-14;', s)
    return re.sub(r'relTol\s+[^;]+;', 'relTol          0;', s)
edit('system/fvSolution', tight)
PY
}

# name value lines: the droplet's T and d at each write, the carrier T and
# H2O at the last.
extract() {  # case-dir out-file
    python3 - "$1" "$2" <<'PY'
import os, re, sys
case, out = sys.argv[1], sys.argv[2]
def numbers(text):
    return [float(x) for x in re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', text)]
def cloudField(t, name):
    s = open('%s/%s/lagrangian/reactingCloud1/%s' % (case, t, name)).read()
    body = s[s.index('}', s.index('FoamFile')) + 1:]
    m = re.search(r'(\d+)\s*\(', body)
    return numbers(body[m.end():body.rindex(')')])
def cellField(t, name):
    s = open('%s/%s/%s' % (case, t, name)).read()
    s = s[s.index('internalField'):]
    m = re.search(r'nonuniform\s+List<scalar>\s*(\d+)\s*\(', s)
    if m:
        return numbers(s[m.end():s.index('\n)')])
    return [float(re.search(r'uniform\s+(\S+);', s).group(1))]
lines = []
for t in ['0.1', '0.2', '0.3', '0.4', '0.5']:
    for f in ['T', 'd']:
        for i, v in enumerate(cloudField(t, f)):
            lines.append('parcel_%s_%s_%d %.17g' % (f, t, i, v))
for f in ['T', 'H2O']:
    for i, v in enumerate(cellField('0.5', f)):
        lines.append('carrier_%s_%d %.17g' % (f, i, v))
open(out, 'w').write('\n'.join(lines) + '\n')
PY
}

compare() {  # out-file label
    python3 - "$REF" "$1" "$2" <<'PY'
import sys
ref, out, label = sys.argv[1:4]
def load(p):
    return dict((l.split()[0], float(l.split()[1])) for l in open(p) if l.strip())
a, b = load(ref), load(out)
if set(a) != set(b):
    print('%s: entries differ: %s' % (label, sorted(set(a) ^ set(b))[:5])); sys.exit(1)
worst, bad = {}, []
scale = {}
for k, v in a.items():
    if k.startswith('carrier_'):
        g = k.rsplit('_', 1)[0]
        scale[g] = max(scale.get(g, 0.0), abs(v))
for k, v in a.items():
    if k.startswith('parcel_T'):
        e, tol = abs(b[k] - v) / abs(v), 1e-8
    elif k.startswith('parcel_d'):
        e, tol = abs(b[k] - v) / abs(v), 1e-7
    else:
        e, tol = abs(b[k] - v) / scale[k.rsplit('_', 1)[0]], 1e-9
    g = k.split('_')[0] + '_' + k.split('_')[1]
    worst[g] = max(worst.get(g, 0.0), e)
    if e > tol:
        bad.append(k)
print('%s: worst %s' % (label, ', '.join('%s %.2e' % kv for kv in sorted(worst.items()))))
if bad:
    print('%s: %d entries outside tolerance, e.g. %s' % (label, len(bad), bad[:3])); sys.exit(1)
PY
}

runVela() {  # case-dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) \
        || { echo "vela failed in $1"; tail -20 "$1/log.vela" 2>/dev/null; exit 1; }
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v reactingParcelFoam > /dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    makeCase "$WORK/ref" v2412
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && reactingParcelFoam > log.reactingParcelFoam 2>&1)
    mkdir -p "$(dirname "$REF")"
    extract "$WORK/ref" "$REF"
    echo "wrote $REF"
    exit 0
fi

[ -f "$REF" ] || { echo "missing $REF"; exit 1; }
makeCase "$WORK/v2412" v2412
runVela "$WORK/v2412"
extract "$WORK/v2412" "$WORK/v2412.txt"
compare "$WORK/v2412.txt" v2412 || { echo "FAIL: hPolynomial v2412 does not match"; exit 1; }

makeCase "$WORK/control" v1912
runVela "$WORK/control"
extract "$WORK/control" "$WORK/control.txt"
if compare "$WORK/control.txt" "control (v1912 enthalpy)"; then
    echo "FAIL: the must-fail control passed"
    exit 1
fi
echo "control failed as it must"
echo "PASS: hPolynomial v2412 enthalpy reference matches v2412"

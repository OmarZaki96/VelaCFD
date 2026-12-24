#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412 liquidEvapFuchsKnudsen phase change, volumeUpdateMethod
# updateRhoAndVol and the composition density of reactingMultiphase parcels
# without rho0 (the v2412 rectangularChannel tutorial's cloud).
#
# The case is the parcelInBox tutorial (copied at run time) made into a
# salt particle in humid air: the parcel is solid NaCl (YSolidTot0 1, solid
# properties with W, no rho0: the density comes from the composition) at
# 310 K in air at 300 K with H2O 0.01 (massTotal 2e-9: 1.8 particles), falling under gravity; water
# condenses on it (Hoff activity, Kelvin effect, Fuchs-Knudsen correction)
# and its density and volume follow the masses (updateRhoAndVol). Each
# carrier specie gets Href = Hf, so v1912's and v2412's hPolynomial
# enthalpies agree. Every linear solver is converged to 1e-14 (absolute,
# relTol 0), written with 17 digits. At 0.1 ... 0.5 s the parcel's T, d,
# rho and liquid fraction must match the stored v2412 reference within
# 1e-8 (relative), and at 0.5 s the carrier T and H2O within 1e-9 of their
# maxima.
#
# v2412 facts: the phase change also runs on a parcel without liquid (v1912
# skips it); dMass < 0 is condensation and is not limited; the carrier
# density is thermo.rho() of the cell; updatedDeltaVolume adds the solid
# MASS change (not its volume).
#
# Must-fail control: the Hoff coefficient ic 1% higher must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/fuchs_knudsen_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "fuchs_knudsen_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: fuchs_knudsen_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/fuchsKnudsenV2412/reference.txt"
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

makeCase() {  # dir ic
    rm -rf "${1:?}"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1/constant/polyMesh"
    python3 - "$1" "$2" <<'PY'
import re, sys
case, ic = sys.argv[1], sys.argv[2]
def edit(path, f):
    p = case + '/' + path
    s = open(p).read()
    s2 = f(s)
    if s2 == s:
        sys.exit('edit had no effect on ' + p)
    open(p, 'w').write(s2)
def sub(path, pat, rep, flags=0, count=0):
    edit(path, lambda s: re.sub(pat, rep, s, count=count, flags=flags))
sub('system/controlDict', r'Version:\s+v\d+', 'Version:  v2412', count=1)
sub('system/controlDict', r'\nwritePrecision\s+[^;]+;', '\nwritePrecision  17;')
def tight(s):
    s = re.sub(r'tolerance\s+[^;]+;', 'tolerance       1e-14;', s)
    return re.sub(r'relTol\s+[^;]+;', 'relTol          0;', s)
edit('system/fvSolution', tight)
# Air at 300 K.
sub('0/T', r'internalField\s+uniform\s+[^;]+;', 'internalField   uniform 300;')
# Href = Hf: v1912's and v2412's hPolynomial enthalpies agree.
sub('constant/thermo.incompressiblePoly', r'(\n(\s*)Hf\s+([^;]+);)', r'\1\n\2Href            \3;')
sub('constant/thermophysicalProperties', r'\nsolids\s*\{\s*\}',
    '\nsolids\n{\n    NaCl\n    {\n        defaultCoeffs   no;\n        rho             2165;\n'
    '        Cp              850;\n        kappa           0.04;\n        Hf              0;\n'
    '        emissivity      1.0;\n        W               58;\n    }\n}')
cp = 'constant/reactingCloud1Properties'
sub(cp, r'\n\s*rho0\s+[^;]+;', '')
# One parcel of ~1.8 particles (v2412 drops parcels below
# minParticlesPerParcel 1).
sub(cp, r'massTotal\s+[^;]+;', 'massTotal       2e-09;')
sub(cp, r'\n(\s*)T0\s+[^;]+;', r'\n\1T0              310;')
sub(cp, r'\n(\s*)Cp0\s+[^;]+;', r'\n\1Cp0             850;')
sub(cp, r'\n(\s*)constantVolume\s+[^;]+;', r'\n\1volumeUpdateMethod updateRhoAndVol;')
sub(cp, r'(solid\s*\{)\s*\}', r'\1\n                NaCl 1;\n            }')
sub(cp, r'YLiquidTot0\s+1;', 'YLiquidTot0     0;')
sub(cp, r'YSolidTot0\s+0;', 'YSolidTot0      1;')
sub(cp, r'phaseChangeModel\s+liquidEvaporation;', 'phaseChangeModel liquidEvapFuchsKnudsen;')
sub(cp, r'liquidEvaporationCoeffs\s*\{[^}]*\}',
    'liquidEvapFuchsKnudsenCoeffs\n    {\n        gamma               6.8e-8;\n'
    '        alpham              1;\n        solution            (H2O NaCl);\n'
    '        activityCoefficient Hoff;\n        ic                  ' + ic + ';\n'
    '        enthalpyTransfer    enthalpyDifference;\n    }')
PY
}

# name value lines: the parcel's T, d, rho and liquid fraction at each
# write, the carrier T and H2O at the last.
extract() {  # case-dir out-file
    python3 - "$1" "$2" <<'PY'
import re, sys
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
    for f in ['T', 'd', 'rho', 'Yliquid']:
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
scale = {}
for k, v in a.items():
    if k.startswith('carrier_'):
        g = k.rsplit('_', 1)[0]
        scale[g] = max(scale.get(g, 0.0), abs(v))
worst, bad = {}, []
for k, v in a.items():
    if k.startswith('parcel_'):
        e, tol = abs(b[k] - v) / abs(v), 1e-8
    else:
        e, tol = abs(b[k] - v) / scale[k.rsplit('_', 1)[0]], 1e-9
    g = '_'.join(k.split('_')[:2])
    worst[g] = max(worst.get(g, 0.0), e)
    if e > tol:
        bad.append(k)
print('%s: worst %s' % (label, ', '.join('%s %.2e' % kv for kv in sorted(worst.items()))))
if bad:
    print('%s: %d entries outside tolerance, e.g. %s' % (label, len(bad), bad[:3])); sys.exit(1)
PY
}

runVela() {  # case-dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) \
        || { echo "vela failed in $1"; tail -20 "$1/log.vela" 2>/dev/null; exit 1; }
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v reactingParcelFoam > /dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    makeCase "$WORK/ref" 1.85
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && reactingParcelFoam > log.reactingParcelFoam 2>&1)
    mkdir -p "$(dirname "$REF")"
    extract "$WORK/ref" "$REF"
    echo "wrote $REF"
    exit 0
fi

[ -f "$REF" ] || { echo "missing $REF"; exit 1; }
makeCase "$WORK/fk" 1.85
runVela "$WORK/fk"
extract "$WORK/fk" "$WORK/fk.txt"
compare "$WORK/fk.txt" liquidEvapFuchsKnudsen || { echo "FAIL: liquidEvapFuchsKnudsen does not match v2412"; exit 1; }

makeCase "$WORK/control" 1.8685
runVela "$WORK/control"
extract "$WORK/control" "$WORK/control.txt"
if compare "$WORK/control.txt" "control (ic 1% higher)"; then
    echo "FAIL: the must-fail control passed"
    exit 1
fi
echo "control failed as it must"
echo "PASS: liquidEvapFuchsKnudsen, updateRhoAndVol and the composition density match v2412"

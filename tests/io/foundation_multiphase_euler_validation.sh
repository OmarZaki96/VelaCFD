#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM Foundation (OpenFOAM 13) multiphaseEuler
# case layout. OpenFOAM v1912's laminar reactingMultiphaseEulerFoam
# bubbleColumn tutorial is rewritten in the Foundation layout:
#   - controlDict `solver multiphaseEuler;`,
#   - phaseProperties without a phase system type, named blending methods
#     (default and dragBlending), surfaceTension { air_water { } },
#   - constant/momentumTransfer (drag with `blending dragBlending;`,
#     air_dispersedIn_water / water_dispersedIn_air / air_segregatedWith_water
#     interfaces, the aspect ratio inside the drag models, virtualMass, empty
#     lift, wallLubrication and turbulentDispersion),
#   - constant/heatTransfer (RanzMarshall on both dispersed interfaces),
#   - physicalProperties.<phase>, momentumTransport.<phase> (both layouts
#     with Tref 0: Foundation energies default to Tref 298.15 K),
#   - the pressure limit as a limitPressure fvConstraint (min),
#   - alpha controls nCorrectors / nSubCycles,
#   - group-free scheme names (div(alphaRhoPhi,U) and OpenFOAM 13's
#     div((((alpha*rho)*nuEff)*dev2(T(grad(U))))) for the phases' terms).
# Both cases are Foundation cases (`solver multiphaseEuler;`), the reference
# in v1912's reactingMultiphaseEulerFoam layout (phase system type, pair
# tables): VelaCFD must give the same bits on both after ten steps.
# Must-fail control: the Foundation copy with the virtual mass Cvm 0.5 ->
# 0.55 must differ.
#
# Usage: tests/io/foundation_multiphase_euler_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_multiphase_euler_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_multiphase_euler_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
FIELDS="$HERE/../solvers/compare_fields.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_V1912_FORMS=1

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/reactingMultiphaseEulerFoam/laminar/bubbleColumn" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

v=$WORK/v1912
rm -rf "$v"
cp -r "$TUT/multiphase/reactingMultiphaseEulerFoam/laminar/bubbleColumn" "$v"
chmod -R u+w "$v"
cp "$v/0/alpha.air.orig" "$v/0/alpha.air"
cp "$v/0/alpha.water.orig" "$v/0/alpha.water"
(cd "$v" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
    { echo "v1912 case generation failed"; exit 1; }
python3 - "$v" <<'EOF'
import re, sys
c = sys.argv[1]
p = c + '/system/controlDict'
s = open(p).read()
s = re.sub(r'\nfunctions\s*\{.*\}\s*(//[^\n]*\s*)*$', '\n', s, flags=re.S)
# Both cases run as Foundation cases (the dialect's own geometry and thermo
# round-off), so the comparison isolates the layout translation.
s = re.sub(r'\napplication\s+[^;]*;', '\nsolver multiphaseEuler;', s)
for k, val in [('endTime', '0.05'), ('writeInterval', '0.05'), ('writePrecision', '17'), ('timePrecision', '8')]:
    s = re.sub(r'\n%s\s+[^;]*;' % k, '\n%s %s;' % (k, val), s)
open(p, 'w').write(s)
# Tight solvers: the two layouts must agree to the last bit anyway; tight
# tolerances keep the run meaningful.
p = c + '/system/fvSolution'
s = open(p).read()
s = re.sub(r'tolerance\s+[0-9.e-]+;', 'tolerance 1e-12;', s)
open(p, 'w').write(s)
# OpenFOAM 13 names the phase density rho.<phase> in the stress term.
p = c + '/system/fvSchemes'
s = open(p).read().replace('thermo:rho', 'rho')
open(p, 'w').write(s)
# Foundation hConst/eConst default to Tref = 298.15 K: both layouts take an
# explicit Tref 0 (v1912's c T energy, through the same code).
for ph in ('air', 'water'):
    p = c + '/constant/thermophysicalProperties.' + ph
    s = re.sub(r'(\n(\s*)Hf\s+[^;]*;)', r'\1\n\2Tref 0;', open(p).read(), count=1)
    open(p, 'w').write(s)
EOF

f=$WORK/foundation
rm -rf "$f"
cp -r "$v" "$f"
python3 - "$f" <<'EOF'
import os, re, sys
c = sys.argv[1]
def rd(p): return open(os.path.join(c, p)).read()
def wr(p, s): open(os.path.join(c, p), 'w').write(s)
hdr = lambda obj, loc: ('FoamFile\n{\n    format ascii;\n    class dictionary;\n    location "%s";\n'
                        '    object %s;\n}\n' % (loc, obj))
for ph in ('air', 'water'):
    os.rename(os.path.join(c, 'constant/thermophysicalProperties.' + ph), os.path.join(c, 'constant/physicalProperties.' + ph))
    os.rename(os.path.join(c, 'constant/turbulenceProperties.' + ph), os.path.join(c, 'constant/momentumTransport.' + ph))
pp = rd('constant/phaseProperties')
def block(name):
    m = re.search(r'\n%s\s*\n\{' % re.escape(name), pp)
    i = m.end(); depth = 1
    while depth:
        depth += {'{': 1, '}': -1}.get(pp[i], 0); i += 1
    return pp[m.start() + 1:i]
blend = block('blending')
blend = blend.replace('    drag\n', '    dragBlending\n')
phases = block('air') + '\n' + block('water')
wr('constant/phaseProperties', hdr('phaseProperties', 'constant') + '''
phases (air water);
%s
%s
surfaceTension
{
    air_water
    {
        type constant;
        sigma 0.07;
    }
}
''' % (phases, blend))
aspect = 'aspectRatio { type constant; E0 1.0; }'
wr('constant/momentumTransfer', hdr('momentumTransfer', 'constant') + '''
drag
{
    blending dragBlending;
    air_dispersedIn_water
    {
        type SchillerNaumann;
        residualRe 1e-3;
        swarmCorrection { type none; }
        %s
    }
    water_dispersedIn_air
    {
        type SchillerNaumann;
        residualRe 1e-3;
        swarmCorrection { type none; }
        %s
    }
    air_segregatedWith_water
    {
        type segregated;
        m 0.5;
        n 8;
        swarmCorrection { type none; }
    }
}
virtualMass
{
    air_dispersedIn_water { type constantCoefficient; Cvm 0.5; }
    water_dispersedIn_air { type constantCoefficient; Cvm 0.5; }
}
lift {}
wallLubrication {}
turbulentDispersion {}
''' % (aspect, aspect))
wr('constant/heatTransfer', hdr('heatTransfer', 'constant') + '''
air_dispersedIn_water { type RanzMarshall; residualAlpha 1e-4; }
water_dispersedIn_air { type RanzMarshall; residualAlpha 1e-4; }
''')
wr('system/fvConstraints', hdr('fvConstraints', 'system') + '''
limitp
{
    type limitPressure;
    min 10000;
}
''')
s = rd('system/fvSolution')
s = s.replace('nAlphaCorr', 'nCorrectors').replace('nAlphaSubCycles', 'nSubCycles')
wr('system/fvSolution', s)
s = rd('system/fvSchemes')
s = s.replace('"div\\(alphaRhoPhi.*,U.*\\)"', 'div(alphaRhoPhi,U)')
s = re.sub(r'"div\\\(\\\(\\\(\\\(alpha[^"]*"', 'div((((alpha*rho)*nuEff)*dev2(T(grad(U)))))', s)
open(os.path.join(c, 'system/fvSchemes'), 'w').write(s)
EOF
for k in "div(alphaRhoPhi,U)" "div((((alpha\*rho)\*nuEff)"; do
    grep -q "$k" "$f/system/fvSchemes" || { echo "fvSchemes: $k was not written"; exit 1; }
done

fc=$WORK/foundation_control
rm -rf "$fc"
cp -r "$f" "$fc"
sed -i '0,/Cvm 0.5;/s//Cvm 0.55;/' "$fc/constant/momentumTransfer"

fail=0
for k in "$v" "$f" "$fc"; do
    "$BUILD/vela" -strict -case "$k" > "$k/log.vela" 2>&1 || { echo "vela failed on $k"; tail -5 "$k/log.vela"; fail=1; }
done
[ "$fail" = 0 ] || exit 1
grep -q "running as reactingMultiphaseEulerFoam" "$f/log.vela" || { echo "Foundation case not mapped to reactingMultiphaseEulerFoam"; exit 1; }
names="alpha.air alpha.water U.air U.water T.air T.water p p_rgh phi.air phi.water"
echo "== Foundation layout vs v1912 layout (same bits)"
python3 "$FIELDS" "$f/0.05" "$v/0.05" 0 $names || fail=1
if python3 "$FIELDS" "$fc/0.05" "$v/0.05" 1e-12 $names > "$fc/compare.log" 2>&1; then
    echo "must-fail control (Cvm 0.55): PASSED the comparison, so the gate cannot see it"
    fail=1
else
    echo "must-fail control (Cvm 0.55): detected (as required)"
fi
[ "$fail" = 0 ] && echo "== foundation multiphaseEuler validation: PASS" || { echo "== foundation multiphaseEuler validation: FAILED"; exit 1; }

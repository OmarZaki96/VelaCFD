#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412 spray cloud functions (the v2412 sprayFoam aachenBomb
# tutorial's): ReynoldsNumber (ThermoReynoldsNumber), WeberNumber
# (ReactingWeberNumber), NusseltNumber and HeatTransferCoeff, and v2412's
# RosinRammler size distribution (`lambda`, truncated by its cumulative
# values), and particleDose (here with GName T: the dose D of a parcel adds
# T[cell] deltaT each step, after the evolve).
#
# The aachenBomb tutorial (copied at run time) made the v2412 one: sizes
# with `lambda`, the four cloud functions; coarsened to 11x11x25 cells,
# chemistry off and combustionModel none, CHEMKIN files converted with
# `vela chemkinToFoam`, every linear solver converged to 1e-14 (absolute),
# relTol 0, run 5e-5 s (20 steps, ~300 parcels), written every 2.5e-5 s.
# The parcels' Re, We, Nu, htc, D, d, T and U must match the stored v2412
# reference within 1e-9 (relative; absolute below 1e-14).
#
# v2412 facts: Re, Nu and htc use the parcel's surface values
# (ThermoParcel::calcSurfaceValues) from the carrier temperature, density
# and heat capacity the evolve's trackingData holds at the end (the last
# parcel moved, after cellValueSourceCorrection) and the viscosity and
# conductivity in the parcel's cell; Re uses the trackingData's velocity.
# We uses the carrier velocity and density at the parcel and the liquids'
# surface tension at the parcel's temperature and composition.
#
# Must-fail control: the injection temperature T0 0.1% higher must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (the mesh and chemistry files are made by the given VelaCFD build in both
# runs).
#
# Usage: tests/lagrangian/spray_numbers_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "spray_numbers_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: spray_numbers_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/sprayNumbersV2412"
TOL=${VELA_SPRAY_NUMBERS_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

TUT=""
for d in "${SPRAY_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials "${FOAM_TUTORIALS:-}"; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/sprayFoam/aachenBomb" ]; then
        TUT=$d/lagrangian/sprayFoam/aachenBomb
        break
    fi
done
[ -n "$TUT" ] || { echo "the aachenBomb tutorial was not found (set SPRAY_TUTORIALS)"; exit 1; }

makeCase() {  # dir T0
    rm -rf "${1:?}"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1/constant/polyMesh"
    if [ -d "$1/0.orig" ]; then
        rm -rf "$1/0"
        mv "$1/0.orig" "$1/0"
    fi
    python3 - "$1" "$2" <<'PY'
import re, sys
case, T0 = sys.argv[1], sys.argv[2]
def edit(path, f):
    p = case + '/' + path
    s = open(p).read()
    s2 = f(s)
    if s2 == s:
        sys.exit('edit had no effect on ' + p)
    open(p, 'w').write(s2)
def sub(path, pat, rep, flags=0):
    edit(path, lambda s: re.sub(pat, rep, s, flags=flags))
sub('system/blockMeshDict', r'\(41 41 100\)', '(11 11 25)')
cd = open(case + '/system/controlDict').read()
cd = re.sub(r'\nfunctions\s*\{.*\}\s*\n', '\n', cd, flags=re.S)
for k, v in (('writeFormat', 'ascii'), ('writePrecision', '17'), ('endTime', '5e-5'), ('writeInterval', '2.5e-5')):
    cd = re.sub(r'\n' + k + r'\s+[^;]*;', '\n' + k + ' ' + v + ';', cd)
# A v2412 case is told by its controlDict banner.
open(case + '/system/controlDict', 'w').write('/*---*\\\n| Version:  v2412 |\n\\*---*/\n' + cd)
sub('constant/chemistryProperties', r'\nchemistry\s+on;', '\nchemistry off;')
sub('constant/combustionProperties', r'\ncombustionModel\s+\w+;', '\ncombustionModel none;')
sub('constant/thermophysicalProperties', r'\nCHEMKIN\w*\s+[^;]*;', '')
sub('constant/thermophysicalProperties', r'\n(inertSpecie\s)',
    '\nchemistryReader foamChemistryReader;\nfoamChemistryFile "<constant>/reactions";\n'
    'foamChemistryThermoFile "<constant>/thermo.compressibleGas";\n\n\\1')
sub('system/fvSolution', r'solver\s+GAMG;', 'solver PCG; preconditioner DIC;')
sub('system/fvSolution', r'solver\s+smoothSolver;', 'solver PBiCGStab; preconditioner DILU;')
sub('system/fvSolution', r'smoother\s+\w+;', '')
sub('system/fvSolution', r'tolerance\s+[^;]+;', 'tolerance 1e-14;')
sub('system/fvSolution', r'relTol\s+[^;]+;', 'relTol 0;')
p = 'constant/sprayCloudProperties'
s = open(case + '/' + p).read()
s = re.sub(r'(RosinRammlerDistribution\s*\{[^}]*?)\n(\s*)d(\s+[^;]+;)', r'\1\n\2lambda\3', s)
s = re.sub(r'\ncloudFunctions\s*\{(\}|.*?\n\})', '\ncloudFunctions\n{\n    WeberNumber1 { type WeberNumber; }\n'
           '    ReynoldsNumber1 { type ReynoldsNumber; }\n    NusseltNumber1 { type NusseltNumber; }\n'
           '    HeatTransferCoeff1 { type HeatTransferCoeff; }\n'
           '    particleDose1 { type particleDose; GName T; }\n}', s, flags=re.S)
if T0 != '320':
    s = re.sub(r'(\n\s*T0\s+)320;', r'\g<1>' + T0 + ';', s)
open(case + '/' + p, 'w').write(s)
PY
    grep -q "lambda" "$1/constant/sprayCloudProperties" || { echo "RosinRammler lambda edit failed"; exit 1; }
    grep -q "HeatTransferCoeff1" "$1/constant/sprayCloudProperties" || { echo "cloudFunctions edit failed"; exit 1; }
    (cd "$1" && "$BUILD/vela" chemkinToFoam chemkin/chem.inp chemkin/therm.dat chemkin/transportProperties \
        constant/reactions constant/thermo.compressibleGas > log.chemkinToFoam 2>&1) ||
        { echo "chemkinToFoam failed in $1"; exit 1; }
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $1"; exit 1; }
}

extract() {  # case out
    local c=$1 o=$2 t f
    rm -rf "${o:?}"
    mkdir -p "$o"
    for t in 2.5e-05 5e-05; do
        for f in Re We Nu htc D d T U; do cp "$c/$t/lagrangian/sprayCloud/$f" "$o/${f}_$t"; done
    done
}

compare() {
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
    a, b = a.split('* //', 1)[-1], b.split('* //', 1)[-1]
    a, b = a[a.index('('):], b[b.index('('):]
    if re.sub(num, 'N', a).split() != re.sub(num, 'N', b).split():
        print(f'  {f}: layout DIFFERS')
        ok = False
        continue
    na, nb = [float(x) for x in re.findall(num, a)], [float(x) for x in re.findall(num, b)]
    d = max((abs(x - y) / max(abs(x), 1e-14) for x, y in zip(na, nb)), default=0)
    good = d <= tol
    ok &= good
    print(f'  {f}: max relative difference = {d:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v sprayFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    c="$WORK/of"
    makeCase "$c" 320
    (cd "$c" && sprayFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
    extract "$c" "$REF"
    echo "== reference written: $REF"
    exit 0
fi

run() {  # dir
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" > log.run 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.run"; exit 1; }
}

fail=0
echo "== spray cloud functions (aachenBomb, $TUT)"
c="$WORK/case"
makeCase "$c" 320
run "$c"
extract "$c" "$c.out"
compare "$REF" "$c.out" || fail=1

echo "== must-fail control: injection T0 0.1% higher"
c="$WORK/control"
makeCase "$c" 320.32
run "$c"
extract "$c" "$c.out"
if compare "$REF" "$c.out"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "spray_numbers_v2412_validation: PASS" || { echo "spray_numbers_v2412_validation: FAIL"; exit 1; }

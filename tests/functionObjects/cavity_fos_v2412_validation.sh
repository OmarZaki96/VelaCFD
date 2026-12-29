#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 field function objects and schemes
# that v2412's pisoFoam/RAS/cavity tutorial uses: the CoBlended div scheme,
# blendingFactor, norm (L1, L2, Lp, max, composite, divisorField), pow,
# log, multiply (scalar*scalar with an old-time field, vector*vector,
# scalar*vector, scalar*tensor), LambVector, Lambda2 (v2412 symmTensor
# eigenvalues, positive sign), div of a vol field, proudmanAcousticPower
# (unprefixed fields), momentum (writeMomentum) with valueAverage
# (windowType exact, regionFunctionObject.dat), histogram (equalBinWidth,
# unequalBinWidth), limitFields (writes its fields), volFieldValue
# (operation none rows, CoV with a zero mean), yPlus (v2412 nutkWallFunction
# viscous-sublayer form), sets with interpolationScheme cellPointFace and
# solverInfo (initial residuals and residual fields).
#
# OpenFOAM v1912, which CI installs, has none of these forms, so the results
# are compared with a reference that OpenFOAM v2412's pisoFoam computed for
# the same case, stored in tests/functionObjects/data/cavityFOsV2412.
#
# Case: the v1912 pisoFoam/RAS/cavity tutorial with a v2412 controlDict
# banner, 10 steps, tight solver tolerances, the function objects below
# (written for this gate) executing every step. Compared: every field of
# the last time directory (numbers within 1e-8 of the field's largest
# magnitude) and every postProcessing file (compare_postprocessing.py;
# solverInfo: initial residuals only).
#
# Must-fail control: the same case with the probe set sampled with
# interpolationScheme cell instead of cellPointFace must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (the mesh is made by the given VelaCFD build in both runs).
#
# Usage: tests/functionObjects/cavity_fos_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "cavity_fos_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: cavity_fos_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/cavityFOsV2412"
TOL=${VELA_CAVITY_FO_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

TUT=""
for d in "${CAVITY_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials "${FOAM_TUTORIALS:-}"; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pisoFoam/RAS/cavity" ]; then
        TUT=$d/incompressible/pisoFoam/RAS/cavity
        break
    fi
done
[ -n "$TUT" ] || { echo "the pisoFoam/RAS/cavity tutorial was not found (set CAVITY_TUTORIALS)"; exit 1; }

makeCase() {  # dir banner-version
    rm -rf "${1:?}"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1/constant/polyMesh"
    python3 - "$1" "$2" <<'PY'
import re, sys
case, version = sys.argv[1], sys.argv[2]
p = case + '/system/controlDict'
s = open(p).read()
s = s[s.index('FoamFile'):]
s = '/* Version:  %s */\n' % version + s
s = re.sub(r'\nfunctions\s*\{.*\}\s*\n', '\n', s, flags=re.S)
for k, v in (('endTime', '0.05'), ('deltaT', '0.005'), ('writeControl', 'timeStep'), ('writeInterval', '10'),
             ('writePrecision', '12')):
    s, n = re.subn(r'\n%s\s+[^;]*;' % k, '\n%s %s;' % (k, v), s)
    if n != 1:
        sys.exit('controlDict: no ' + k)
every = 'executeControl timeStep; executeInterval 1; writeControl writeTime;'
s += '''
functions
{
    blend { type blendingFactor; libs (fieldFunctionObjects); field U; result blendU; %(e)s }
    nL1 { type norm; libs (fieldFunctionObjects); field U; norm L1; result nL1; %(e)s }
    nL2 { type norm; libs (fieldFunctionObjects); field U; norm L2; result nL2; %(e)s }
    nLp { type norm; libs (fieldFunctionObjects); field U; norm Lp; p 3; result nLp; %(e)s }
    nMax { type norm; libs (fieldFunctionObjects); field k; norm max; result nMax; %(e)s }
    nComp { type norm; libs (fieldFunctionObjects); field U; norm composite; divisor constant 4; result nComp; %(e)s }
    nField { type norm; libs (fieldFunctionObjects); field p; norm divisorField; divisorField k; result nField; %(e)s }
    powK { type pow; libs (fieldFunctionObjects); field k; n 0.5; checkDimensions false; scale 2; offset 1; result powK; %(e)s }
    logK { type log; libs (fieldFunctionObjects); field k; clip 1e-4; checkDimensions false; scale 0.5; offset 3; result logK; %(e)s }
    mSS { type multiply; libs (fieldFunctionObjects); fields (k k_0); result kk0; %(e)s }
    mVV { type multiply; libs (fieldFunctionObjects); fields (U U_0); result UU0; %(e)s }
    mSV { type multiply; libs (fieldFunctionObjects); fields (k U); result kU; %(e)s }
    mST { type multiply; libs (fieldFunctionObjects); fields (epsilon UU0); result eUU0; %(e)s }
    lamb { type LambVector; libs (fieldFunctionObjects); field U; result lamb; %(e)s }
    l2 { type Lambda2; libs (fieldFunctionObjects); field U; result l2; %(e)s }
    divU { type div; libs (fieldFunctionObjects); field U; result divU; %(e)s }
    proudman { type proudmanAcousticPower; libs (fieldFunctionObjects); alphaEps 0.1; aRef 340; rhoInf 1; %(e)s }
    mom { type momentum; libs (fieldFunctionObjects); writeMomentum yes; rhoRef 1; writePrecision 10; useNamePrefix true; %(e)s }
    avg { type valueAverage; libs (fieldFunctionObjects); functionObject mom; fields (momentum_x momentum_y); window 0.02; windowType exact; writePrecision 10; %(e)s }
    hEqual { type histogram; libs (fieldFunctionObjects); field p; model equalBinWidth; nBins 7; writePrecision 8; %(e)s }
    hRange { type histogram; libs (fieldFunctionObjects); field k; model unequalBinWidth; ranges ((0 1e-5) (1e-5 1e-4) (1e-4 1e-3) (1e-3 1)); writePrecision 8; %(e)s }
    vNone { type volFieldValue; libs (fieldFunctionObjects); operation none; regionType all; fields (p U); writeFields no; %(e)s }
    vCoV { type volFieldValue; libs (fieldFunctionObjects); operation CoV; regionType all; fields (p U); writeFields no; %(e)s }
    yPlus { type yPlus; libs (fieldFunctionObjects); writePrecision 10; %(e)s }
    probe { type sets; libs (sampling); interpolationScheme cellPointFace; setFormat raw; fields (k U);
            sets ( pts { type cloud; axis xyz; points ((0.0025 0.05 0.005) (0.0371 0.0632 0.005) (0.06 0.0999 0.005)); } );
            %(e)s }
    info { type solverInfo; libs (utilityFunctionObjects); fields (U p k epsilon); writeResidualFields yes; %(e)s }
    limit { type limitFields; libs (fieldFunctionObjects); fields (k); limit max; max 1e-3; executeControl timeStep; executeInterval 1; writeControl timeStep; writeInterval 5; }
}
''' % {'e': every}
open(p, 'w').write(s)
p = case + '/system/fvSchemes'
s = open(p).read()
s, n = re.subn(r'div\(phi,U\)[^;]*;', 'div(phi,U) Gauss CoBlended 0.2 limitedLinearV 1 0.6 linearUpwind grad(U);', s)
if n != 1:
    sys.exit('fvSchemes: no div(phi,U)')
s = s.replace('divSchemes\n{', 'divSchemes\n{\n    div(U) Gauss linear;', 1)
open(p, 'w').write(s)
p = case + '/system/fvSolution'
s = open(p).read()
s = re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-13;', s)
s = re.sub(r'relTol\s+[^;]*;', 'relTol 0;', s)
open(p, 'w').write(s)
PY
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $1"; exit 1; }
}

FIELDS="U p k epsilon nut blendU nL1 nL2 nLp nMax nComp nField powK logK kk0 UU0 kU eUU0 lamb l2 divU P_A L_P mom:momentum yPlus"

extract() {  # case out
    rm -rf "${2:?}"
    mkdir -p "$2/fields"
    local f
    for f in $FIELDS; do
        # (":" is not a valid file name character on Windows checkouts.)
        [ -f "$1/0.05/$f" ] && cp "$1/0.05/$f" "$2/fields/${f//:/_}"
    done
    # (stored as pp/: .gitignore drops every postProcessing/ directory)
    cp -r "$1/postProcessing" "$2/pp"
    return 0
}

compare() {  # ref dir
    local ok=0
    python3 - "$1/fields" "$2/fields" "$TOL" <<'PY' || ok=1
import os, re, sys
ref, got, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
num = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')
ok = True
for f in sorted(set(os.listdir(ref)) | set(os.listdir(got))):
    pa, pb = os.path.join(ref, f), os.path.join(got, f)
    if not (os.path.exists(pa) and os.path.exists(pb)):
        print(f'  {f}: only in {"the reference" if os.path.exists(pa) else "the run"}')
        ok = False
        continue
    def body(p):
        t = open(p).read()
        t = t[t.index('dimensions'):]
        return [float(x) for x in num.findall(t)]
    a, b = body(pa), body(pb)
    if len(a) != len(b):
        print(f'  {f}: {len(b)} numbers, the reference has {len(a)}')
        ok = False
        continue
    scale = max((abs(x) for x in a), default=0) or 1
    d = max((abs(x - y) for x, y in zip(a, b)), default=0) / scale
    # Lambda2's middle eigenvalue loses up to sqrt(eps) of the largest one
    # where two roots nearly coincide (the cubic's closed form).
    good = d <= (max(tol, 1e-7) if f == 'l2' else tol)
    ok &= good
    print(f'  {f}: max difference / largest magnitude = {d:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
    # compare_postprocessing.py reads <case>/postProcessing.
    local r g
    r=$(mktemp -d)
    g=$(mktemp -d)
    cp -r "$1/pp" "$r/postProcessing"
    cp -r "$2/pp" "$g/postProcessing"
    python3 "$HERE/compare_postprocessing.py" "$g" "$r" "$TOL" || ok=1
    rm -rf "${r:?}" "${g:?}"
    return $ok
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v pisoFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    c="$WORK/of"
    makeCase "$c" v2412
    (cd "$c" && pisoFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
    extract "$c" "$REF"
    echo "== reference written: $REF"
    exit 0
fi

run() {  # dir [vela options]
    local d=$1
    shift
    (cd "$d" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" "$@" > log.run 2>&1) ||
        { echo "vela failed in $d"; tail -20 "$d/log.run"; exit 1; }
}

fail=0
echo "== v2412 cavity function objects (pisoFoam/RAS/cavity)"
c="$WORK/case"
makeCase "$c" v2412
run "$c" -strict
extract "$c" "$c.out"
compare "$REF" "$c.out" || fail=1

echo "== must-fail control: the probe set with interpolationScheme cell"
c="$WORK/control"
makeCase "$c" v2412
sed -i 's/interpolationScheme cellPointFace;/interpolationScheme cell;/' "$c/system/controlDict"
grep -q 'interpolationScheme cell;' "$c/system/controlDict" || { echo "control: no probe set to change"; exit 1; }
run "$c" -strict
extract "$c" "$c.out"
if compare "$REF" "$c.out"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "cavity_fos_v2412_validation: PASS" || { echo "cavity_fos_v2412_validation: FAIL"; exit 1; }

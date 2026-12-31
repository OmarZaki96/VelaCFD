#!/bin/bash
# OpenFOAM v2412 patchInjection velocityType (kinematicParcelFoam
# spinningDisk): fixedValue (U0, the default), patchValue (the carrier's
# boundary value on the face each parcel is injected from) and zeroGradient
# (the value in that face's cell).
#
# A channel, icoUncoupledKinematicParcelFoam, an inlet with a different
# velocity on every face, one injector of each kind on the inlet. The
# parcels' U and d and the outlet/walls particlePostProcessing records must
# match the stored v2412 reference within 1e-10 (relative; absolute below
# 1e-14).
#
# v2412 fact: patchInjection's random point on a face triangle draws its
# barycentric s before t (v1912 drew t first).
#
# Case narrow: the same injectors in a channel that narrows from the inlet on,
# so that some points moved off the inlet along its normal lie outside the
# mesh. OpenFOAM then takes a random point in the inlet face's own cell. The
# reference is in data/patchInjectionNarrowV2412.
#
# Must-fail control: the patchValue injector as fixedValue with U0 near the
# inlet's mean velocity must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (the mesh is made by the given VelaCFD build in both runs).
#
# Usage: tests/lagrangian/patch_injection_velocity_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "patch_injection_velocity_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: patch_injection_velocity_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/patchInjectionVelocityV2412"
NARROW="$HERE/data/patchInjectionNarrowV2412"
TOL=${VELA_CF_TOL:-1e-10}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

makeCase() {  # dir [control] [narrow]
    python3 - "$1" "${2:-0}" "${3:-0}" <<'PY'
import os, sys
case, control, narrow = sys.argv[1], sys.argv[2] == '1', sys.argv[3] == '1'
lo, hi = (0.015, 0.025) if narrow else (0, 0.04)
def put(path, cls, obj, body, loc=None):
    p = os.path.join(case, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    l = f'    location    "{loc}";\n' if loc else ''
    # A v2412 case is told by its controlDict banner.
    b = '/*---*\\\n| Version:  v2412 |\n\\*---*/\n' if path == 'system/controlDict' else ''
    open(p, 'w').write(b + 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n'
                       f'    class       {cls};\n{l}    object      {obj};\n}}\n\n' + body)
put('system/blockMeshDict', 'dictionary', 'blockMeshDict',
    'convertToMeters 1;\nvertices\n(\n (0 0 0) (0.2 %g 0) (0.2 %g 0) (0 0.04 0)\n'
    ' (0 0 0.02) (0.2 %g 0.02) (0.2 %g 0.02) (0 0.04 0.02)\n);\n' % (lo, hi, lo, hi) +
    'blocks ( hex (0 1 2 3 4 5 6 7) (20 6 3) simpleGrading (1 1 1) );\n'
    'boundary\n(\n inlet { type patch; faces ((0 4 7 3)); }\n outlet { type patch; faces ((1 2 6 5)); }\n'
    ' walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }\n);\n')
put('system/controlDict', 'dictionary', 'controlDict',
    'application icoUncoupledKinematicParcelFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n'
    'endTime 0.3;\ndeltaT 0.002;\nwriteControl timeStep;\nwriteInterval 50;\npurgeWrite 0;\nwriteFormat ascii;\n'
    'writePrecision 12;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\nrunTimeModifiable no;\n'
    '')
put('system/fvSchemes', 'dictionary', 'fvSchemes',
    'ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\n'
    'laplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\n'
    'snGradSchemes { default corrected; }\n')
put('system/fvSolution', 'dictionary', 'fvSolution', 'solvers {}\nPIMPLE {}\n')
put('constant/transportProperties', 'dictionary', 'transportProperties',
    'transportModel Newtonian;\nrhoInf 1.2;\nnu 1.5e-05;\n')
put('constant/turbulenceProperties', 'dictionary', 'turbulenceProperties', 'simulationType laminar;\n')
put('constant/g', 'uniformDimensionedVectorField', 'g', 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n',
    'constant')
inletU = ' '.join(f'({1.0 + 0.1 * (i % 6):.2f} {0.05 * (i // 6) - 0.05:.2f} {0.02 * (i % 4):.2f})' for i in range(18))
put('0/U', 'volVectorField', 'U', 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (1.5 0.1 0);\n'
    'boundaryField\n{\n    inlet { type fixedValue; value nonuniform List<vector> 18 (' + inletU + '); }\n'
    '    outlet { type zeroGradient; }\n    walls { type noSlip; }\n}\n', '0')
put('constant/kinematicCloudProperties', 'dictionary', 'kinematicCloudProperties', '''solution
{
    active true;
    coupled false;
    transient yes;
    cellValueSourceCorrection off;
    maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 964; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        model1
        {
            type patchInjection;
            massTotal 0;
            parcelBasisType fixed;
            nParticle 1;
            SOI 0;
            duration 0.1;
            patch inlet;
            ''' + ('U0 (1.25 0 0.03);' if control else 'velocityType patchValue;') + '''
            parcelsPerSecond 400;
            flowRateProfile constant 1;
            sizeDistribution { type fixedValue; fixedValueDistribution { value 0.0005; } }
        }
        model2
        {
            type patchInjection;
            massTotal 0;
            parcelBasisType fixed;
            nParticle 1;
            SOI 0.01;
            duration 0.1;
            patch inlet;
            velocityType zeroGradient;
            parcelsPerSecond 300;
            flowRateProfile constant 1;
            sizeDistribution { type fixedValue; fixedValueDistribution { value 0.0004; } }
        }
        model3
        {
            type patchInjection;
            massTotal 0;
            parcelBasisType fixed;
            nParticle 1;
            SOI 0;
            duration 0.1;
            patch inlet;
            velocityType fixedValue;
            U0 (0.8 0.3 0);
            parcelsPerSecond 200;
            flowRateProfile constant 1;
            sizeDistribution { type fixedValue; fixedValueDistribution { value 0.0003; } }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; e 0.9; mu 0.1; }
    surfaceFilmModel none;
    stochasticCollisionModel none;
    collisionModel none;
}
cloudFunctions
{
    particlePostProcessing1 { type particlePostProcessing; maxStoredParcels 20; patches (outlet walls); }
}
''')
PY
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $1"; exit 1; }
}

# extract <case> <out>: the compared files.
extract() {
    local c=$1 o=$2 t f
    rm -rf "${o:?}"
    mkdir -p "$o"
    for f in "$c"/postProcessing/lagrangian/kinematicCloud/particlePostProcessing1/*/*.dat; do
        t=$(basename "$(dirname "$f")")
        cp "$f" "$o/post_${t}_$(basename "$f")"
    done
    for t in 0.1 0.2; do
        for f in U d; do cp "$c/$t/lagrangian/kinematicCloud/$f" "$o/${f}_$t"; done
    done
}

# compare <reference dir> <dir>: the same files, words and number layout;
# numbers within TOL relative to each file's largest magnitude.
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
    if f[0] in 'Ud':  # parcel fields: the list's values (headers differ)
        a, b = a.split('* //', 1)[-1], b.split('* //', 1)[-1]
        a, b = a[a.index('('):], b[b.index('('):]
    if re.sub(num, 'N', a).split() != re.sub(num, 'N', b).split():
        print(f'  {f}: layout DIFFERS')
        ok = False
        continue
    na, nb = [float(x) for x in re.findall(num, a)], [float(x) for x in re.findall(num, b)]
    # Each number relative to itself (absolute below 1e-14).
    d = max((abs(x - y) / max(abs(x), 1e-14) for x, y in zip(na, nb)), default=0)
    good = d <= tol
    ok &= good
    print(f'  {f}: max relative difference = {d:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v icoUncoupledKinematicParcelFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    for narrow in 0 1; do
        c="$WORK/of$narrow"
        rm -rf "${c:?}"
        makeCase "$c" 0 $narrow
        (cd "$c" && icoUncoupledKinematicParcelFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
        if [ $narrow = 1 ]; then ref=$NARROW; else ref=$REF; fi
        extract "$c" "$ref"
        echo "== reference written: $ref"
    done
    exit 0
fi

run() {  # dir
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" -strict > log.run 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.run"; exit 1; }
}

fail=0
echo "== patchInjection velocity types"
c="$WORK/case"
rm -rf "${c:?}"
makeCase "$c"
run "$c"
extract "$c" "$c.out"
compare "$REF" "$c.out" || fail=1

echo "== the same in a narrowing channel (points outside the mesh)"
c="$WORK/narrow"
rm -rf "${c:?}"
makeCase "$c" 0 1
run "$c"
extract "$c" "$c.out"
compare "$NARROW" "$c.out" || fail=1

echo "== must-fail control: patchValue injector as fixedValue (inlet mean)"
c="$WORK/control"
rm -rf "${c:?}"
makeCase "$c" 1
run "$c"
extract "$c" "$c.out"
if compare "$REF" "$c.out"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "patch_injection_velocity_v2412_validation: PASS" || { echo "patch_injection_velocity_v2412_validation: FAIL"; exit 1; }

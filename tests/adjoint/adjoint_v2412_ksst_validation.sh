#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 adjoint k-omega SST model
# (adjointRASModel adjointkOmegaSST): VelaCFD against what OpenFOAM v2412
# computed for the same cases (results stored in
# tests/adjoint/data/v2412KOmegaSST). OpenFOAM v1912, which CI installs, has
# no adjoint k-omega SST; the cases use the meshes, the velocity and pressure
# fields and the morphing boxes of v1912's turbulent sbend and NACA0012
# tutorials, with k-omega SST fields and dictionaries written here:
#   sbend  duct, total-pressure losses, wall functions on the walls, a fixed
#          inlet (adjointZeroInlet for ka and wa) and adjointOutletKa/Wa
#   naca   aerofoil, lift (force objective, so dJ/dnut enters the ka wall
#          function), far-field conditions (adjointFarFieldTMVar1/2)
# The naca case runs at the Reynolds number of v2412's k-omega SST lift
# tutorial (freestream velocity times 10, nu 1e-5; v1912's tutorial is
# laminar). One primal and one adjoint solution (singleRun) of 15 iterations
# each,
# volumetric B-spline FI sensitivities; serial, linear solvers tightened to
# tolerance 1e-15, relTol 0 (maxIter 5000).
# Compared, relative to each file's largest value: the objective files
# within 1e-7 (the primal, 15 iterations from a uniform start, is not
# converged), the control-point derivatives and the adjoint solver's
# sensitivities within 1e-8; number layout must match.
# Must-fail control: naca with the coeffsDiff terms interpolated linearly
# (interpolationSchemes coeffsDiff linear; v2412 otherwise uses
# reverseLinear) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/adjoint/adjoint_v2412_ksst_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "adjoint_v2412_ksst_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adjoint_v2412_ksst_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412KOmegaSST"
NITERS=15
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/adjointOptimisationFoam/shapeOptimisation/sbend/turbulent/primalAdjoint/0" ]; then
        TUT=$d/incompressible/adjointOptimisationFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 adjoint tutorials not found (set VELA_V1912_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

# prepare <case> <dir>: mesh, U/p/Ua/pa and morphing box from v1912, the rest
# written for k-omega SST and v2412
prepare() {
    local n=$1 c=$2 src mesh
    case $n in
        sbend) src=$TUT/shapeOptimisation/sbend/turbulent/primalAdjoint mesh=sbend ;;
        naca) src=$TUT/shapeOptimisation/naca0012/lift/opt/constraintProjection mesh=naca0012 ;;
    esac
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    for f in U p Ua pa; do cp "$src/0/$f" "$c/0/"; done
    cp "$src/constant/dynamicMeshDict" "$src/constant/transportProperties" "$c/constant/"
    cp "$src/system/controlDict" "$c/system/"
    cp -r "$TUT/resources/meshes/$mesh/polyMesh" "$c/constant/"
    chmod -R u+w "$c"
    python3 - "$c" "$n" "$NITERS" <<'PY'
import re, sys
case, name, nIters = sys.argv[1], sys.argv[2], sys.argv[3]

def header(cls, obj, loc=None):
    l = f'    location    "{loc}";\n' if loc else ''
    return ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n'
            f'    class       {cls};\n{l}    object      {obj};\n}}\n\n')

def write(path, cls, obj, body, loc=None):
    open(f'{case}/{path}', 'w').write(header(cls, obj, loc) + body)

def field(obj, dims, internal, patches):
    bf = ''.join(f'    {p}\n    {{\n' + ''.join(f'        {k} {v};\n' for k, v in d) + '    }\n'
                 for p, d in patches)
    write('0/' + obj, 'volScalarField', obj,
          f'dimensions      {dims};\n\ninternalField   uniform {internal};\n\nboundaryField\n{{\n{bf}}}\n', '0')

if name == 'sbend':
    walls, k0, w0, nut0 = ('sideWall', 'upper', 'lower'), 0.0585, 390, 3.15e-06
    inlet = [('Inlet', [('type', 'fixedValue'), ('value', '$internalField')])]
    outlet = [('Outlet', [('type', 'zeroGradient')])]
    def tm(obj, dims, v):
        return field(obj, dims, v, [('frontBack', [('type', 'empty')])]
                     + [(w, [('type', {'k': 'kqRWallFunction', 'omega': 'omegaWallFunction'}[obj]),
                             ('value', '$internalField')]) for w in walls] + inlet + outlet)
    tm('k', '[0 2 -2 0 0 0 0]', k0)
    tm('omega', '[0 0 -1 0 0 0 0]', w0)
    field('nut', '[0 2 -1 0 0 0 0]', nut0, [('frontBack', [('type', 'empty')])]
          + [(w, [('type', 'nutkWallFunction'), ('value', 'uniform 0')]) for w in walls]
          + [('Inlet', [('type', 'calculated'), ('value', '$internalField')]),
             ('Outlet', [('type', 'calculated'), ('value', '$internalField')])])
    for obj, wt, out in (('ka', 'kaqRWallFunction', 'adjointOutletKa'), ('wa', 'waWallFunction', 'adjointOutletWa')):
        field(obj, '[0 0 0 0 0 0 0]' if obj == 'ka' else '[0 2 -1 0 0 0 0]', 0,
              [('frontBack', [('type', 'empty')])]
              + [(w, [('type', wt), ('value', 'uniform 0')]) for w in walls]
              + [('Inlet', [('type', 'adjointZeroInlet'), ('value', 'uniform 0')]),
                 ('Outlet', [('type', out), ('value', 'uniform 0')])])
    patches, objective = '(lower upper)', ('losses\n{\n    weight 1;\n    type PtLosses;\n'
                                           '    patches (Inlet Outlet);\n}')
    convA, lap = 'bounded Gauss', 'Gauss linear limited 0.333'
else:
    walls, k0, w0, nut0 = ('pressure', 'suction'), 2.2, 70, 2.5e-4
    for f, a, b in (('0/U', '5.996344962 0.20939698', '59.96344962 2.0939698'),
                    ('constant/transportProperties', '6.e-03', '1.e-05')):
        t = open(f'{case}/{f}').read()
        assert a in t, (f, a)
        open(f'{case}/{f}', 'w').write(t.replace(a, b))
    def tm(obj, dims, v):
        return field(obj, dims, v, [('frontBack', [('type', 'empty')])]
                     + [(w, [('type', {'k': 'kqRWallFunction', 'omega': 'omegaWallFunction'}[obj]),
                             ('value', 'uniform 0')]) for w in walls]
                     + [('inlet', [('type', 'inletOutlet'), ('inletValue', '$internalField'),
                                   ('value', '$internalField')])])
    tm('k', '[0 2 -2 0 0 0 0]', k0)
    tm('omega', '[0 0 -1 0 0 0 0]', w0)
    field('nut', '[0 2 -1 0 0 0 0]', nut0, [('frontBack', [('type', 'empty')])]
          + [(w, [('type', 'nutkWallFunction'), ('value', 'uniform 0')]) for w in walls]
          + [('inlet', [('type', 'calculated'), ('value', '$internalField')])])
    for obj, wt, ff in (('ka', 'kaqRWallFunction', 'adjointFarFieldTMVar1'),
                        ('wa', 'waWallFunction', 'adjointFarFieldTMVar2')):
        field(obj, '[0 0 0 0 0 0 0]' if obj == 'ka' else '[0 2 -1 0 0 0 0]', 0,
              [('frontBack', [('type', 'empty')])]
              + [(w, [('type', wt), ('value', 'uniform 0')]) for w in walls]
              + [('inlet', [('type', ff), ('value', '$internalField')])])
    patches = '(pressure suction)'
    objective = ('lift\n{\n    weight 1;\n    type force;\n    patches (pressure suction);\n'
                 '    direction (0.034899496703 -0.9993908270189999 0);\n'
                 '    Aref 2;\n    rhoInf 1.225;\n    UInf 1;\n}')
    convA, lap = 'Gauss', 'Gauss linear corrected'

write('constant/turbulenceProperties', 'dictionary', 'turbulenceProperties',
      'simulationType RAS;\n\nRAS\n{\n    RASModel kOmegaSST;\n    turbulence on;\n    printCoeffs on;\n}\n')
write('constant/adjointRASProperties', 'dictionary', 'adjointTurbulenceProperties',
      'adjointRASModel adjointkOmegaSST;\n\nadjointTurbulence on;\n')
write('system/fvSchemes', 'dictionary', 'fvSchemes',
      'ddtSchemes\n{\n    default steadyState;\n}\n\n'
      'gradSchemes\n{\n    default Gauss linear;\n}\n\n'
      'divSchemes\n{\n    default Gauss linear;\n'
      '    div(phi,U) bounded Gauss linearUpwind gradUConv;\n'
      '    div(phi,k) bounded Gauss linearUpwind gradKConv;\n'
      '    div(phi,omega) bounded Gauss linearUpwind gradOmegaConv;\n'
      f'    div(-phi,Ua) {convA} linearUpwind gradUaConv;\n'
      f'    div(-phi,ka) {convA} linearUpwind gradKaConv;\n'
      f'    div(-phi,wa) {convA} linearUpwind gradWaConv;\n'
      '    div((nuEff*dev(T(grad(U))))) Gauss linear;\n'
      '    div((nuEff*dev(grad(Ua).T()))) Gauss linear;\n}\n\n'
      f'laplacianSchemes\n{{\n    default {lap};\n}}\n\n'
      'interpolationSchemes\n{\n    default linear;\n}\n\n'
      f'snGradSchemes\n{{\n    default {lap.split("linear ", 1)[1]};\n}}\n\n'
      'wallDist\n{\n    method meshWave;\n}\n')
solver = ('{\n        solver %s;\n        preconditioner %s;\n        tolerance 1e-15;\n'
          '        relTol 0;\n        maxIter 5000;\n    }\n')
write('system/fvSolution', 'dictionary', 'fvSolution',
      'solvers\n{\n    "p|pa"\n    ' + solver % ('PCG', 'DIC')
      + '    "U|Ua|k|ka|omega|wa"\n    ' + solver % ('PBiCGStab', 'DILU') + '}\n\n'
      'SIMPLE\n{\n    nNonOrthogonalCorrectors 0;\n}\n\n'
      'relaxationFactors\n{\n    fields\n    {\n        "p.*" 0.3;\n        "pa.*" 0.3;\n    }\n'
      '    equations\n    {\n        "U.*" 0.7;\n        "Ua.*" 0.7;\n        "k.*" 0.7;\n'
      '        "ka.*" 0.7;\n        "omega.*" 0.7;\n        "wa.*" 0.7;\n    }\n}\n')
ind = lambda s, n: ''.join(' ' * n + l + '\n' for l in s.split('\n'))
write('system/optimisationDict', 'dictionary', 'optimisationDict',
      'optimisationManager singleRun;\n\n'
      'primalSolvers\n{\n    p1\n    {\n        active true;\n        type incompressible;\n'
      f'        solver simple;\n        solutionControls\n        {{\n            nIters {nIters};\n'
      '        }\n    }\n}\n\n'
      'adjointManagers\n{\n    am1\n    {\n        primalSolver p1;\n        adjointSolvers\n        {\n'
      '            as1\n            {\n                active true;\n                type incompressible;\n'
      '                solver adjointSimple;\n                objectives\n                {\n'
      '                    type incompressible;\n                    objectiveNames\n                    {\n'
      + ind(objective, 24) +
      '                    }\n                }\n'
      '                ATCModel\n                {\n                    ATCModel standard;\n                }\n'
      f'                solutionControls\n                {{\n                    nIters {nIters};\n'
      '                }\n            }\n        }\n    }\n}\n\n'
      'optimisation\n{\n    designVariables\n    {\n        type shape;\n'
      '        shapeType volumetricBSplines;\n        sensitivityType shapeFI;\n'
      f'        patches {patches};\n    }}\n}}\n')

p = case + '/constant/dynamicMeshDict'
s = open(p).read()
for a, b in (('confineX1movement', 'confineUMovement'), ('confineX2movement', 'confineVMovement'),
             ('confineX3movement', 'confineWMovement')):
    s = s.replace(a, b)
s = re.sub(r'\bbound([UVW])(Min|Max)CPs', r'confine\1\2CPs', s)
open(p, 'w').write(s)
p = case + '/system/controlDict'
s = open(p).read()
s = re.sub(r'(endTime\s+)[0-9.]+;', r'\g<1>1;', s)
s = re.sub(r'(writeInterval\s+)[0-9.]+;', r'\g<1>1;', s)
s = re.sub(r'(writePrecision\s+)\d+;', r'\g<1>17;', s)
s = re.sub(r'(startFrom\s+)\w+;', r'\1startTime;', s)
open(p, 'w').write(s)
PY
}

# extract <case dir> <out dir>: the compared outputs as text
extract() {
    python3 - "$1" "$2" <<'PY'
import gzip, os, re, shutil, sys
case, out = sys.argv[1], sys.argv[2]
def read(p):
    for q in (p, p + '.gz'):
        if os.path.exists(q):
            return (gzip.open(q, 'rt') if q.endswith('.gz') else open(q)).read()
    return None
shutil.rmtree(out, ignore_errors=True)
os.makedirs(out)
times = sorted((d for d in os.listdir(case) if re.fullmatch(r'[0-9.]+', d)), key=float)
last = times[-1]
od = os.path.join(case, 'optimisation', 'objective', '0')
for f in sorted(os.listdir(od)):
    shutil.copy(os.path.join(od, f), os.path.join(out, 'objective_' + f))
d = os.path.join(case, 'optimisation', 'derivatives')
for f in sorted(os.listdir(d)):
    shutil.copy(os.path.join(d, f), os.path.join(out, 'derivatives_' + f))
sd = os.path.join(case, last, 'uniform', 'solvers')
for f in sorted(os.listdir(sd)):
    m = re.search(r'sensitivities\s+[^;]*;', (read(os.path.join(sd, f)) or '').split('// * * *', 1)[-1])
    if m:
        open(os.path.join(out, 'solver_' + f.removesuffix('.gz')), 'w').write(m.group(0) + '\n')
PY
}

# compare <reference dir> <extracted dir>: objective files within 1e-7,
# the rest within 1e-8
compare() {
    python3 - "$@" <<'PY'
import os, re, sys
ref, got = sys.argv[1], sys.argv[2]
num = r'-?\d+\.?\d*(?:[eE][-+]?\d+)?'
ok = True
for f in sorted(set(os.listdir(ref)) | set(os.listdir(got))):
    if not os.path.exists(os.path.join(got, f)) or not os.path.exists(os.path.join(ref, f)):
        print(f'  {f}: {"missing" if os.path.exists(os.path.join(ref, f)) else "not in the reference"}')
        ok = False
        continue
    a, b = open(os.path.join(ref, f)).read(), open(os.path.join(got, f)).read()
    la, lb = re.sub(num, 'N', a).split(), re.sub(num, 'N', b).split()
    na, nb = [float(x) for x in re.findall(num, a)], [float(x) for x in re.findall(num, b)]
    if la != lb or len(na) != len(nb):
        print(f'  {f}: layout DIFFERS')
        ok = False
        continue
    scale = max((abs(x) for x in na), default=0) or 1
    d = max((abs(x - y) for x, y in zip(na, nb)), default=0)
    good = d <= (1e-7 if f.startswith('objective_') else 1e-8) * scale
    ok &= good
    print(f'  {f}: max |diff| / max |ref| = {d / scale:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

CASES=${VELA_KSST_CASES:-"sbend naca"}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v adjointOptimisationFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    for n in $CASES; do
        prepare "$n" "$WORK/of_$n"
        (cd "$WORK/of_$n" && adjointOptimisationFoam > log.run 2>&1) || { echo "OpenFOAM failed in $n"; exit 1; }
        extract "$WORK/of_$n" "$DATA/$n"
        echo "== reference written: $DATA/$n"
    done
    exit 0
fi

vela() { OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" -strict -case .; }

fail=0
for n in $CASES; do
    echo "== $n"
    prepare "$n" "$WORK/$n"
    (cd "$WORK/$n" && vela > log.run 2>&1) || { echo "vela failed in $n"; tail -20 "$WORK/$n/log.run"; exit 1; }
    extract "$WORK/$n" "$WORK/$n.out"
    compare "$DATA/$n" "$WORK/$n.out" || fail=1
done

echo "== must-fail control: naca with coeffsDiff interpolated linearly"
c="$WORK/control_interp"
prepare naca "$c"
sed -i 's/^    default linear;$/    default linear;\n    coeffsDiff linear;/' "$c/system/fvSchemes"
grep -q "coeffsDiff linear;" "$c/system/fvSchemes"
(cd "$c" && vela > log.run 2>&1) || { echo "vela failed in $c"; exit 1; }
extract "$c" "$c.out"
if compare "$DATA/naca" "$c.out"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "adjoint_v2412_ksst_validation: PASS" || { echo "adjoint_v2412_ksst_validation: FAIL"; exit 1; }

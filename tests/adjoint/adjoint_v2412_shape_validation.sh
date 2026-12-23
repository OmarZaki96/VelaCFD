#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of adjointOptimisationFoam shape optimisation written for
# OpenFOAM v2412 (optimisation/designVariables of type shape): VelaCFD
# against what OpenFOAM v2412 computed for the same cases (results stored in
# tests/adjoint/data/v2412Shape). OpenFOAM v1912, which CI installs, cannot
# run v2412 cases; the cases are made from v1912's copies of the laminar
# sbend tutorials (same mesh, fields and schemes) written the way v2412
# writes them: optimisationType, sensitivities and meshMovement become one
# designVariables dictionary (maxAllowedDisplacement -> maxInitChange), the
# morphing box keys get their v2412 names and the volume constraint of SQP
# becomes a v2412 null adjoint solver.
#   bfgs        BFGS, volumetric B-splines, FI sensitivities, 3 cycles
#   bfgsRestart the same run stopped after 2 cycles and continued to 3
#               (the update method's state, the box control points, the
#               mesh points and the sensitivities are read back)
#   sqp         SQP with a partial-volume constraint (null adjoint solver)
#   isqp        the sqp case run with ISQP, an Armijo line search (quadratic
#               step update), the volume as a double-sided constraint
#               (target 0.002, targetLeft -0.002), control-point bounds from
#               nonOverlappingCPs (updated each cycle) and a convergence
#               criterion on the objective, 4 cycles
#   cg          conjugate gradient with normalised uniformityPatch and
#               flowRate objectives (v2412 only)
#   bezier      Bezier parameterisation, E-SI, SI and FI derivatives of one
#               sensitivity run (sensitivityType multiple)
#   bezierSA    the same on the turbulent (Spalart-Allmaras) primalAdjoint
#               tutorial: E-SI adds the wall distance's term to its own
#               gradDxDbMult, which the following SI must not see
# Further: serial, linear solvers tightened to tolerance 1e-15, relTol 0
# (maxIter 5000), 15 iterations per solver.
# Compared within 1e-8 of each file's largest value: the objective files, the
# last cycle's control-point derivatives (optimisation/derivatives and
# morphingBoxConstraintDerivatives), control points and control-point bounds,
# the merit function and line-search state, the update method's
# eta, counter and correction (isqp: within 1e-6, as ISQP's interior point
# multiplies round-off about 1e6 times), and every adjoint solver's sensitivities;
# number layout must match.
# Must-fail controls: bfgs with maxInitChange 1e-6 relative larger, cg
# without the normalisation of uniformityPatch, and isqp with targetLeft
# -0.002002, must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/adjoint/adjoint_v2412_shape_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "adjoint_v2412_shape_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adjoint_v2412_shape_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412Shape"
NITERS=15
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    # v1912's copies (a 0 directory, not 0.orig)
    if [ -n "$d" ] && [ -d "$d/incompressible/adjointOptimisationFoam/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS/0" ]; then
        TUT=$d/incompressible/adjointOptimisationFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 adjoint tutorials not found (set VELA_V1912_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

# to2412 <case dir> <case name>: the v1912 dictionaries written the v2412 way
to2412() {
    python3 - "$1" "$2" "$NITERS" <<'PY'
import re, sys
case, name, nIters = sys.argv[1], sys.argv[2], sys.argv[3]

def block(s, key, start=0):
    """(begin, end) of 'key { ... }' (brace-matched) at or after start."""
    m = re.compile(r'\b' + key + r'\s*\{').search(s, start)
    if not m:
        sys.exit(f'{case}: no {key} block')
    depth, i = 0, m.end() - 1
    while True:
        depth += {'{': 1, '}': -1}.get(s[i], 0)
        i += 1
        if depth == 0:
            return m.start(), i

def replace_block(s, key, text, start=0):
    b, e = block(s, key, start)
    return s[:b] + text + s[e:]

def drop_block(s, key, start=0):
    return replace_block(s, key, '', start)

p = case + '/system/optimisationDict'
s = open(p).read()
s = re.sub(r'nIters\s+\d+;', f'nIters {nIters};', s)
if name in ('bezier', 'bezierSA'):
    dv = ('designVariables\n    {\n        type shape;\n        shapeType Bezier;\n'
          '        sensitivityType multiple;\n        sensitivityTypes (FI ESI SI);\n'
          '        patches (lower upper);\n'
          '        FI { sensitivityType shapeFI; patches (lower upper); }\n'
          '        ESI { sensitivityType shapeESI; patches (lower upper); }\n'
          '        SI { sensitivityType shapeESI; patches (lower upper); includeMeshMovement false; }\n    }')
    s = replace_block(s, 'sensitivities', dv)
else:
    b, e = block(s, 'meshMovement')
    step = re.search(r'maxAllowedDisplacement\s+([^;]+);', s[b:e]).group(1)
    s = s[:b] + s[e:]
    s = drop_block(s, 'optimisationType')
    b, e = block(s, 'sensitivities')
    sens = s[b:e]
    sens = re.sub(r'^sensitivities', 'designVariables', sens)
    sens = re.sub(r'\btype\s+volumetricBSplinesFI;',
                  'type shape;\n        shapeType volumetricBSplines;\n        sensitivityType shapeFI;\n'
                  f'        maxInitChange {step};', sens)
    s = s[:b] + sens + s[e:]
if name in ('sqp', 'isqp'):
    s = re.sub(r'\n[ \t]*useSolverNameForFields\s+true;', '', s)
    b, e = block(s, 'vol', s.index('adjointSolvers'))
    vol = s[b:e]
    vol = re.sub(r'type\s+incompressible;\s*solver\s+adjointSimple;', 'type null;', vol, count=1)
    vol = re.sub(r'(objectives\s*\{\s*type\s+)incompressible;', r'\1geometric;', vol)
    vol = drop_block(vol, 'ATCModel')
    vol = drop_block(vol, 'solutionControls')
    s = s[:b] + vol + s[e:]
if name == 'isqp':
    s = s.replace('isConstraint           true;', 'isDoubleSidedConstraint true;')
    s = re.sub(r'(type\s+partialVolume;)', r'\1\n                            target 0.002;\n'
               r'                            targetLeft -0.002;', s)
    s = re.sub(r'(maxInitChange\s+[^;]+;)', r'\1\n        nonOverlappingCPs true;', s)
    upd = ('updateMethod\n    {\n        method ISQP;\n        delta 1;\n'
           '        lineSearch { type ArmijoConditions; stepUpdateType quadratic; minRatio 0.05; }\n    }\n'
           '    convergence\n    {\n        objective 1.e-04;\n    }')
    s = replace_block(s, 'updateMethod', upd)
if name == 'cg':
    s = re.sub(r'method\s+steepestDescent;', 'method conjugateGradient;', s)
    objs = ('objectiveNames\n                    {\n'
            '                        uniformity { weight 1; type uniformityPatch; patches (Outlet); normalise true; }\n'
            '                        flowRate { weight 1e-3; type flowRate; patches (Outlet); normalise true; }\n'
            '                    }')
    s = replace_block(s, 'objectiveNames', objs)
open(p, 'w').write(s)

p = case + '/constant/dynamicMeshDict'
s = open(p).read()
for a, b in (('confineX1movement', 'confineUMovement'), ('confineX2movement', 'confineVMovement'),
             ('confineX3movement', 'confineWMovement')):
    s = s.replace(a, b)
s = re.sub(r'\bbound([UVW])(Min|Max)CPs', r'confine\1\2CPs', s)
open(p, 'w').write(s)

p = case + '/system/fvSolution'
s = open(p).read()
s = re.sub(r'(tolerance\s+)[0-9.eE+-]+;', r'\g<1>1e-15;', s)
s = re.sub(r'(relTol\s+)[0-9.eE+-]+;', r'\g<1>0; maxIter 5000;', s)
open(p, 'w').write(s)
PY
}

# prepare <case> <dir> <cycles>: the v1912 tutorial written the v2412 way
prepare() {
    local n=$1 c=$2 t flow=laminar
    case $n in
        bfgs | bfgsRestart) t=opt/unconstrained/BFGS ;;
        sqp | isqp) t=opt/constrained/SQP ;;
        cg) t=opt/unconstrained/SD ;;
        bezier) t=primalAdjoint ;;
        bezierSA) t=primalAdjoint flow=turbulent ;;
    esac
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/shapeOptimisation/sbend/$flow/$t/0" "$TUT/shapeOptimisation/sbend/$flow/$t/constant" \
        "$TUT/shapeOptimisation/sbend/$flow/$t/system" "$c/"
    rm -f "$c/system/decomposeParDict"
    cp -r "$TUT/resources/meshes/sbend/polyMesh" "$c/constant/"
    case $n in bezier*) cp -f "$TUT/resources/param/sbend/"* "$c/0/" ;; esac
    chmod -R u+w "$c"
    to2412 "$c" "$n"
    local end=${3:-3}
    [ "$n" = isqp ] && end=4
    case $n in bezier*) ;; *)
        sed -i -E "s/^endTime +[0-9.]+;/endTime $end;/; s/^(writeInterval +)[0-9.]+;/\11;/" "$c/system/controlDict" ;;
    esac
}

# extract <case dir> <out dir> <start time>: the compared outputs as text
extract() {
    python3 - "$1" "$2" "$3" <<'PY'
import gzip, os, re, shutil, sys
case, out, start = sys.argv[1], sys.argv[2], sys.argv[3]
def read(p):
    for q in (p, p + '.gz'):
        if os.path.exists(q):
            return (gzip.open(q, 'rt') if q.endswith('.gz') else open(q)).read()
    return None
shutil.rmtree(out, ignore_errors=True)
os.makedirs(out)
times = sorted((d for d in os.listdir(case) if re.fullmatch(r'[0-9.]+', d)), key=float)
last = times[-1]
od = os.path.join(case, 'optimisation', 'objective', start)
for f in sorted(os.listdir(od)):
    shutil.copy(os.path.join(od, f), os.path.join(out, 'objective_' + f))
for sub in ('derivatives', 'morphingBoxConstraintDerivatives'):
    d = os.path.join(case, 'optimisation', sub)
    if os.path.isdir(d):
        for f in sorted(os.listdir(d)):
            if f.endswith(last):
                shutil.copy(os.path.join(d, f), os.path.join(out, sub + '_' + f))
cd = os.path.join(case, 'optimisation', 'controlPoints')
if os.path.isdir(cd):
    for f in sorted(os.listdir(cd)):
        if re.search(r'(cpsBsplines|lowerBounds|upperBounds)' + re.escape(last) + r'\.csv$', f):
            shutil.copy(os.path.join(cd, f), os.path.join(out, 'controlPoints_' + f))
def body(t):
    return t.split('// * * *', 1)[-1] if t else ''
um = body(read(os.path.join(case, last, 'uniform', 'updateMethodDict')))
if um:
    keep = [m.group(0) for m in re.finditer(r'\b(eta|counter|correction)\s+[^;]*;', um)]
    open(os.path.join(out, 'updateMethod'), 'w').write('\n'.join(keep) + '\n')
ls = body(read(os.path.join(case, last, 'uniform', 'lineSearch')))
if ls:
    keep = [m.group(0) for m in re.finditer(r'\b(prevMeritDeriv|iter)\s+[^;]*;', ls)]
    open(os.path.join(out, 'lineSearch'), 'w').write('\n'.join(keep) + '\n')
dv = body(read(os.path.join(case, last, 'uniform', 'volumetricBSplinesDesignVariables')))
m = re.search(r'lowerBounds\s+[^;]*;\s*upperBounds\s+[^;]*;', dv or '')
if m:
    open(os.path.join(out, 'bounds'), 'w').write(m.group(0) + '\n')
sd = os.path.join(case, last, 'uniform', 'solvers')
for f in sorted(os.listdir(sd)):
    m = re.search(r'sensitivities\s+[^;]*;', body(read(os.path.join(sd, f))))
    if m:
        open(os.path.join(out, 'solver_' + f.removesuffix('.gz')), 'w').write(m.group(0) + '\n')
PY
}

# compare <reference dir> <extracted dir> <tolerance> [<file>=<tolerance> ...]
compare() {
    python3 - "$@" <<'PY'
import os, re, sys
ref, got, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
own = {k: float(v) for k, v in (a.split('=') for a in sys.argv[4:])}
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
    good = d <= own.get(f, tol) * scale
    ok &= good
    print(f'  {f}: max |diff| / max |ref| = {d / scale:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

CASES=${VELA_SHAPE_CASES:-"bfgs bfgsRestart sqp isqp cg bezier bezierSA"}

# run <case> <dir> <command...>: the case run as the gate runs it
run() {
    local n=$1 c=$2
    shift 2
    if [ "$n" = bfgsRestart ]; then
        prepare "$n" "$c" 2
        (cd "$c" && "$@" > log.run1 2>&1) || { echo "run failed in $c"; tail -20 "$c/log.run1"; exit 1; }
        sed -i -E "s/^endTime +[0-9.]+;/endTime 3;/" "$c/system/controlDict"
    else
        prepare "$n" "$c"
    fi
    (cd "$c" && "$@" > log.run 2>&1) || { echo "run failed in $c"; tail -20 "$c/log.run"; exit 1; }
}

startTime() { [ "$1" = bfgsRestart ] && echo 2 || echo 0; }

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v adjointOptimisationFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    for n in $CASES; do
        run "$n" "$WORK/of_$n" adjointOptimisationFoam
        extract "$WORK/of_$n" "$DATA/$n" "$(startTime "$n")"
        echo "== reference written: $DATA/$n"
    done
    exit 0
fi

vela() { OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" -strict -case .; }

fail=0
for n in $CASES; do
    echo "== $n"
    run "$n" "$WORK/$n" vela
    extract "$WORK/$n" "$WORK/$n.out" "$(startTime "$n")"
    # ISQP's interior point multiplies round-off of its inputs by about 1e6:
    # eta, from the first correction, is compared within 1e-6.
    compare "$DATA/$n" "$WORK/$n.out" 1e-8 $([ "$n" = isqp ] && echo updateMethod=1e-6) || fail=1
done

echo "== must-fail control: bfgs with maxInitChange 1e-6 relative larger"
c="$WORK/control_step"
prepare bfgs "$c"
python3 - "$c/system/optimisationDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s2 = re.sub(r'(maxInitChange\s+)([^;]+);', lambda m: m.group(1) + repr(float(m.group(2)) * (1 + 1e-6)) + ';', s)
assert s2 != s
open(p, 'w').write(s2)
PY
(cd "$c" && vela > log.run 2>&1) || { echo "vela failed in $c"; exit 1; }
extract "$c" "$c.out" 0
if compare "$DATA/bfgs" "$c.out" 1e-8; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== must-fail control: cg without the normalisation of uniformityPatch"
c="$WORK/control_norm"
prepare cg "$c"
sed -i '/uniformityPatch/ s/ normalise true;//' "$c/system/optimisationDict"
grep -q "uniformityPatch; patches (Outlet); }" "$c/system/optimisationDict"
(cd "$c" && vela > log.run 2>&1) || { echo "vela failed in $c"; exit 1; }
extract "$c" "$c.out" 0
if compare "$DATA/cg" "$c.out" 1e-8; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== must-fail control: isqp with targetLeft -0.002002"
c="$WORK/control_left"
prepare isqp "$c"
sed -i 's/targetLeft -0.002;/targetLeft -0.002002;/' "$c/system/optimisationDict"
grep -q "targetLeft -0.002002;" "$c/system/optimisationDict"
(cd "$c" && vela > log.run 2>&1) || { echo "vela failed in $c"; exit 1; }
extract "$c" "$c.out" 0
if compare "$DATA/isqp" "$c.out" 1e-8 updateMethod=1e-6; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "adjoint_v2412_shape_validation: PASS" || { echo "adjoint_v2412_shape_validation: FAIL"; exit 1; }

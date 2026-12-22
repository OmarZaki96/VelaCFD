#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of adjointOptimisationFoam cases written for OpenFOAM
# v2412 (optimisation/designVariables layout, v2412 sensitivity forms):
# VelaCFD against what OpenFOAM v2412 computed for four of its
# sensitivityMaps tutorials (results stored in tests/adjoint/data/
# v2412Adjoint). OpenFOAM v1912, which CI installs, cannot run v2412 cases;
# the cases are made from v1912's copies of the same tutorials (same mesh,
# fields and schemes) changed the way v2412 writes them: the
# optimisation/sensitivities dictionary becomes optimisation/designVariables
# with sensitivityType, useSolverNameForFields goes (v2412 sets it), and the
# multi-point eikonal fields are named daas1/daas2.
#   sbendLaminar       laminar sbend, PtLosses, surfacePoints (E-SI form)
#   sbendMultiPoint    two operating points (solver-named fields), adjoint
#                      Spalart-Allmaras with the adjoint eikonal equation per
#                      solver
#   nacaLift           laminar NACA0012, force objective (dSdb and direct
#                      geometric terms)
#   nacaLiftTurbulent  Spalart-Allmaras NACA0012, frozen turbulence adjoint
# Further: serial, linear solvers tightened to
# tolerance 1e-15, relTol 0 (maxIter 5000), 20 iterations per solver.
# Compared: the surface-point sensitivities each adjoint solver writes to
# <time>/uniform/solvers/<solver> (they depend on the primal, adjoint,
# eikonal and mesh-movement adjoint solutions) within 1e-8 of their largest
# value, and the objective files (layout and values within 1e-8 relative).
# Must-fail controls: sbendLaminar with nu 1e-6 relative higher, and
# sbendMultiPoint with the eikonal convection scheme left at the default
# (Gauss linear) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/adjoint/adjoint_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "adjoint_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adjoint_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412Adjoint"
TOL=${VELA_ADJ2412_TOL:-1e-8}
NITERS=20
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    # v1912's copies (a 0 directory, not 0.orig)
    if [ -n "$d" ] && [ -d "$d/incompressible/adjointOptimisationFoam/sensitivityMaps/sbend/laminar/0" ]; then
        TUT=$d/incompressible/adjointOptimisationFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 adjoint tutorials not found (set VELA_V1912_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

edit() {  # <file> <python expression on s>
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

# prepare <case> <dir>: the v1912 tutorial written the v2412 way
prepare() {
    local n=$1 c=$2 t mesh=sbend
    case $n in
        sbendLaminar) t=sbend/laminar ;;
        sbendMultiPoint) t=sbend/turbulent/lowRe/multiPoint ;;
        nacaLift) t=naca0012/laminar/lift; mesh=naca0012 ;;
        nacaLiftTurbulent) t=naca0012/turbulent/liftMinimumSetup; mesh=naca0012 ;;
    esac
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/sensitivityMaps/$t/0" "$TUT/sensitivityMaps/$t/constant" "$TUT/sensitivityMaps/$t/system" "$c/"
    rm -f "$c/system/decomposeParDict"
    cp -r "$TUT/resources/meshes/$mesh/polyMesh" "$c/constant/"
    [ "$n" = sbendLaminar ] && cp -f "$TUT/resources/param/sbend/"* "$c/0/"
    chmod -R u+w "$c"
    edit "$c/system/optimisationDict" "re.sub(r'\bsensitivities(\s*\{[^}]*?)\btype(\s)', r'designVariables\1sensitivityType\2', s, count=1)"
    if [ "$n" = sbendMultiPoint ]; then
        edit "$c/system/optimisationDict" "re.sub(r'\n[ \t]*useSolverNameForFields\s+true;', '', s)"
        edit "$c/system/fvSchemes" "re.sub(r'div\(-yPhi,da\)(\s+)([^;]*;)', r'div(-yPhi,daas1)\1\2\n    div(-yPhi,daas2)\1\2', s)"
        edit "$c/system/fvSolution" "re.sub(r'\|da\"', '|da.*\"', re.sub(r'\n(\s*)da(\s+[0-9.]+;)', r'\n\1\"da.*\"\2', s))"
    fi
    edit "$c/system/optimisationDict" "re.sub(r'nIters\s+\d+;', 'nIters $NITERS;', s)"
    edit "$c/system/fvSolution" "re.sub(r'(relTol\s+)[0-9.eE+-]+;', r'\g<1>0; maxIter 5000;', re.sub(r'(tolerance\s+)[0-9.eE+-]+;', r'\g<1>1e-15;', s))"
}

# compare <reference dir> <case dir>: sensitivities and objective files
compare() {
    python3 - "$1" "$2" "$TOL" <<'PY'
import glob, gzip, os, re, sys
ref, case, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
num = r'-?\d+\.?\d*(?:[eE][-+]?\d+)?'
def read(p):
    for q in (p, p + '.gz'):
        if os.path.exists(q):
            return (gzip.open(q, 'rt') if q.endswith('.gz') else open(q)).read()
    return None
def sens(text):
    m = re.search(r'sensitivities\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)', text)
    return [float(x) for x in m.group(2).split()] if m else None
ok = True
for r in sorted(glob.glob(os.path.join(ref, 'sens_*'))):
    solver = os.path.basename(r)[5:]
    a = [float(x) for x in open(r).read().split()]
    times = sorted((d for d in os.listdir(case) if re.fullmatch(r'[0-9.]+', d)), key=float)
    t = read(os.path.join(case, times[-1], 'uniform', 'solvers', solver))
    b = sens(t) if t else None
    if b is None or len(b) != len(a):
        print(f'  {solver}: sensitivities missing or of another size'); ok = False; continue
    scale = max(abs(x) for x in a)
    d = max(abs(x - y) for x, y in zip(a, b))
    good = d <= tol * scale
    ok &= good
    print(f'  {solver} sensitivities: max |diff| = {d:.3e} (max |ref| = {scale:.3e}, rel {d / scale:.2e}) {"ok" if good else "FAIL"}')
for r in sorted(glob.glob(os.path.join(ref, 'objective', '*'))):
    name = os.path.basename(r)
    a = open(r).read()
    b = read(os.path.join(case, 'optimisation', 'objective', '0', name))
    if b is None:
        print(f'  objective file {name}: missing'); ok = False; continue
    la = re.sub(num, 'N', a).split(); lb = re.sub(num, 'N', b).split()
    na = [float(x) for x in re.findall(num, a)]; nb = [float(x) for x in re.findall(num, b)]
    good = la == lb and len(na) == len(nb) and all(abs(x - y) <= tol * max(abs(x), 1e-300) for x, y in zip(na, nb))
    ok &= good
    worst = max((abs(x - y) / max(abs(x), 1e-300) for x, y in zip(na, nb)), default=0)
    print(f'  objective file {name}: layout {"same" if la == lb else "DIFFERS"}, worst rel {worst:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

CASES="sbendLaminar sbendMultiPoint nacaLift nacaLiftTurbulent"

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v adjointOptimisationFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    for n in $CASES; do
        c="$WORK/of_$n"
        prepare "$n" "$c"
        (cd "$c" && adjointOptimisationFoam > log.adjointOptimisationFoam 2>&1) ||
            { echo "adjointOptimisationFoam failed in $c"; tail -20 "$c/log.adjointOptimisationFoam"; exit 1; }
        python3 - "$c" "$DATA/$n/ref" <<'PY'
import gzip, os, re, shutil, sys
case, out = sys.argv[1], sys.argv[2]
shutil.rmtree(out, ignore_errors=True); os.makedirs(os.path.join(out, 'objective'))
times = sorted((d for d in os.listdir(case) if re.fullmatch(r'[0-9.]+', d)), key=float)
sd = os.path.join(case, times[-1], 'uniform', 'solvers')
for f in sorted(os.listdir(sd)):
    p = os.path.join(sd, f)
    t = (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)).read()
    m = re.search(r'sensitivities\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)', t)
    if m:
        open(os.path.join(out, 'sens_' + f.removesuffix('.gz')), 'w').write('\n'.join(m.group(2).split()) + '\n')
od = os.path.join(case, 'optimisation', 'objective', '0')
for f in sorted(os.listdir(od)):
    shutil.copy(os.path.join(od, f), os.path.join(out, 'objective', f))
PY
        echo "== reference written: $DATA/$n/ref"
    done
    exit 0
fi

runVela() {
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" -strict -case . > log.vela 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
for n in $CASES; do
    c="$WORK/$n"
    prepare "$n" "$c"
    echo "== $n"
    runVela "$c"
    compare "$DATA/$n/ref" "$c" || fail=1
done

echo "== must-fail control: sbendLaminar with nu 1e-6 relative higher"
c="$WORK/control_nu"
prepare sbendLaminar "$c"
edit "$c/constant/transportProperties" "re.sub(r'(\bnu\s+(?:nu\s+\[[^]]*\]\s+)?)([0-9.eE+-]+);', lambda m: m.group(1) + repr(float(m.group(2)) * (1 + 1e-6)) + ';', s)"
runVela "$c"
if compare "$DATA/sbendLaminar/ref" "$c"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== must-fail control: sbendMultiPoint with the eikonal convection scheme at the default"
c="$WORK/control_eikonal"
prepare sbendMultiPoint "$c"
edit "$c/system/fvSchemes" "re.sub(r'div\(-yPhi,daas[12]\)[^;]*;', '', s)"
runVela "$c"
if compare "$DATA/sbendMultiPoint/ref" "$c"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "adjoint_v2412_validation: PASS" || { echo "adjoint_v2412_validation: FAIL"; exit 1; }

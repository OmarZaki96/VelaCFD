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
#   sbendSmooth        sbendLaminar with v2412's "multiple" sensitivities of
#                      two "surface" types, one smoothed on a finite-area mesh
#                      of the walls (smoothSensitivities, meanRadiusMultiplier)
#                      and one writing all its surface files
#   ductSmooth         the same smoothing on a doubly curved 3-D wall (a
#                      blockMesh duct with an arched floor), where v2412's
#                      area-mesh point and edge normals differ from v1912's
# Further: serial, linear solvers tightened to
# tolerance 1e-15, relTol 0 (maxIter 5000), 20 iterations per solver.
# Compared: the surface-point sensitivities each adjoint solver writes to
# <time>/uniform/solvers/<solver> (they depend on the primal, adjoint,
# eikonal and mesh-movement adjoint solutions) within 1e-8 of their largest
# value, and the objective files (layout and values within 1e-8 relative).
# For the "multiple" cases the sensitivity field files of the last time
# (faceSens*, pointSens*, smoothedSurfaceSens*: their names, and their
# patch and point values within 1e-8 of each file's largest value).
# Must-fail controls: sbendLaminar with nu 1e-6 relative higher, and
# sbendMultiPoint with the eikonal convection scheme left at the default
# (Gauss linear) must FAIL, and so must ductSmooth with meanRadiusMultiplier
# 2.02 in place of 2.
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
        sbendSmooth|ductSmooth) t=sbend/laminar ;;
    esac
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/sensitivityMaps/$t/0" "$TUT/sensitivityMaps/$t/constant" "$TUT/sensitivityMaps/$t/system" "$c/"
    rm -f "$c/system/decomposeParDict"
    cp -r "$TUT/resources/meshes/$mesh/polyMesh" "$c/constant/"
    case $n in sbendLaminar|sbendSmooth) cp -f "$TUT/resources/param/sbend/"* "$c/0/" ;; esac
    chmod -R u+w "$c"
    edit "$c/system/optimisationDict" "re.sub(r'\bsensitivities(\s*\{[^}]*?)\btype(\s)', r'designVariables\1sensitivityType\2', s, count=1)"
    if [ "$n" = sbendMultiPoint ]; then
        edit "$c/system/optimisationDict" "re.sub(r'\n[ \t]*useSolverNameForFields\s+true;', '', s)"
        edit "$c/system/fvSchemes" "re.sub(r'div\(-yPhi,da\)(\s+)([^;]*;)', r'div(-yPhi,daas1)\1\2\n    div(-yPhi,daas2)\1\2', s)"
        edit "$c/system/fvSolution" "re.sub(r'\|da\"', '|da.*\"', re.sub(r'\n(\s*)da(\s+[0-9.]+;)', r'\n\1\"da.*\"\2', s))"
    fi
    edit "$c/system/optimisationDict" "re.sub(r'nIters\s+\d+;', 'nIters $NITERS;', s)"
    edit "$c/system/fvSolution" "re.sub(r'(relTol\s+)[0-9.eE+-]+;', r'\g<1>0; maxIter 5000;', re.sub(r'(tolerance\s+)[0-9.eE+-]+;', r'\g<1>1e-15;', s))"
    case $n in sbendSmooth|ductSmooth) smoothSetup "$n" "$c" ;; esac
}

# smoothSetup <case> <dir>: v2412 "multiple" surface sensitivities with
# finite-area smoothing (and, for ductSmooth, the 3-D duct mesh)
smoothSetup() {
    local n=$1 c=$2 patches="lower upper" mult=${SMOOTH_MULT:-2}
    if [ "$n" = ductSmooth ]; then
        patches=lower
        rm -rf "${c:?}/constant/polyMesh"
        cat > "$c/system/blockMeshDict" <<'BM'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices ((0 0 0) (0.1 0 0) (0.1 0.02 0) (0 0.02 0)
          (0 0 0.02) (0.1 0 0.02) (0.1 0.02 0.02) (0 0.02 0.02));
blocks (hex (0 1 2 3 4 5 6 7) (20 8 8) simpleGrading (1 1 1));
edges (arc 0 1 (0.05 0.004 0) arc 4 5 (0.05 0.004 0.02)
       arc 0 4 (0 0.003 0.01) arc 1 5 (0.1 0.003 0.01));
boundary
(
    Inlet { type patch; faces ((0 4 7 3)); }
    Outlet { type patch; faces ((1 2 6 5)); }
    lower { type wall; faces ((0 1 5 4)); }
    upper { type wall; faces ((3 7 6 2)); }
    frontBack { type wall; faces ((0 3 2 1)); }
    sideWall { type wall; faces ((4 5 6 7)); }
);
BM
        (cd "$c" && "$BUILD/vela" blockMesh -case . > log.blockMesh 2>&1) ||
            { echo "blockMesh failed in $c"; tail -20 "$c/log.blockMesh"; exit 1; }
        # the empty front and back become walls like sideWall
        for f in "$c"/0/*; do
            [ -f "$f" ] || continue
            grep -q frontBack "$f" || continue
            edit "$f" "re.sub(r'(frontBack\s*\{)[^}]*\}', lambda m: m.group(1) + re.search(r'sideWall\s*\{([^}]*)\}', s).group(1) + '}', s)"
        done
    fi
    edit "$c/system/optimisationDict" "re.sub(r'designVariables\s*\{[^}]*\}', '''designVariables
    {
        sensitivityType multiple;
        sensitivityTypes (faceBased faceBasedR2);
        patches ($patches);
        faceBased
        {
            sensitivityType    surface;
            patches            ($patches);
            includeSurfaceArea true;
            writeAllSurfaceFiles true;
        }
        faceBasedR2
        {
            sensitivityType      surface;
            patches              ($patches);
            includeSurfaceArea   true;
            smoothSensitivities  true;
            meanRadiusMultiplier $mult;
            suffix               Rmult2;
            iters                1000;
        }
    }''', s, count=1)"
    mkdir -p "$c/system/finite-area"
    cat > "$c/system/finite-area/faSchemes" <<'FA'
FoamFile { version 2.0; format ascii; class dictionary; object faSchemes; }
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear limited 0.333; }
interpolationSchemes { default linear; }
lnGradSchemes { default limited 0.333; }
FA
    cat > "$c/system/finite-area/faSolution" <<'FA'
FoamFile { version 2.0; format ascii; class dictionary; object faSolution; }
solvers { smoothedSens { solver PCG; preconditioner DIC; tolerance 1e-08; relTol 0.01; } }
relaxationFactors { smoothedSens 0.4; }
FA
}

# FIELDPY <case dir>: the sensitivity field files of the last time, as
# {file name: {patch: values, "points": [[index, value] where not zero]}}
# (JSON on stdout)
FIELDPY='
import gzip, json, os, re, sys
case = sys.argv[1]
times = sorted((d for d in os.listdir(case) if re.fullmatch(r"[0-9.]+", d)), key=float)
d = os.path.join(case, times[-1]); out = {}
lst = r"nonuniform\s+List<\w+>\s*(\d+)\s*\((.*?)\)\s*;"
for f in sorted(os.listdir(d)):
    name = f.removesuffix(".gz")
    if not re.match(r"(faceSens|pointSens|smoothedSurfaceSens)", name):
        continue
    p = os.path.join(d, f)
    t = (gzip.open(p, "rt") if p.endswith(".gz") else open(p)).read()
    vals = {}
    i = t.index("internalField"); b = t.index("boundaryField")
    m = re.search(lst, t[i:b], re.S)
    if m:
        # point fields: only the entries that are not zero (on the patches)
        v = [float(x) for x in re.findall(r"[-+0-9.eE]+", m.group(2))]
        vals["points"] = [[j, x] for j, x in enumerate(v) if x != 0]
    for m in re.finditer(r"\n\s*([^\s{}]+)\s*\n\s*\{(.*?)\n\s*\}", t[b:], re.S):
        v = re.search(r"value\s+" + lst, m.group(2), re.S)
        if v:
            vals[m.group(1)] = [float(x) for x in re.findall(r"[-+0-9.eE]+", v.group(2))]
    out[name] = vals
json.dump(out, sys.stdout, indent=0)
'
export FIELDPY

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
    if not a:
        print(f'  {solver} sensitivities: none (as in the reference) ok'); continue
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
fr = os.path.join(ref, 'fields.json')
if os.path.exists(fr):
    import json, subprocess
    a = json.load(open(fr))
    b = json.loads(subprocess.run([sys.executable, '-c', os.environ['FIELDPY'], case], check=True, capture_output=True, text=True).stdout)
    if sorted(a) != sorted(b):
        print(f'  sensitivity field files differ: reference {sorted(a)}, VelaCFD {sorted(b)}'); ok = False
    for name in sorted(a):
        for k, x in sorted(a[name].items()):
            y = b.get(name, {}).get(k)
            if k == 'points' and y is not None:
                da, db = dict(x), dict(y)
                keys = sorted(set(da) | set(db))
                x = [da.get(j, 0.0) for j in keys]; y = [db.get(j, 0.0) for j in keys]
            if y is None or len(y) != len(x):
                print(f'  {name} {k}: missing or of another size'); ok = False; continue
            scale = max([abs(v) for v in x] + [1e-300])
            d = max([abs(p - q) for p, q in zip(x, y)] + [0.0])
            good = d <= tol * scale
            ok &= good
            print(f'  {name} {k}: rel {d / scale:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

CASES=${VELA_ADJ2412_CASES:-"sbendLaminar sbendMultiPoint nacaLift nacaLiftTurbulent sbendSmooth ductSmooth"}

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
        case $n in sbendSmooth|ductSmooth) python3 -c "$FIELDPY" "$c" > "$DATA/$n/ref/fields.json" ;; esac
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

echo "== must-fail control: ductSmooth with meanRadiusMultiplier 2.02"
c="$WORK/control_radius"
SMOOTH_MULT=2.02 prepare ductSmooth "$c"
runVela "$c"
if compare "$DATA/ductSmooth/ref" "$c"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "adjoint_v2412_validation: PASS" || { echo "adjoint_v2412_validation: FAIL"; exit 1; }

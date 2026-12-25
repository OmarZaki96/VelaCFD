#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# adjointOptimisationFoam's two motorBike tutorials against OpenFOAM v1912:
#
#   sensitivityMaps/motorBike    drag of the motorBike patch group,
#                                averaged primal, SIMPLEC (consistent),
#                                Spalart-Allmaras with Spalding wall
#                                functions, ATC pointCells, surfacePoints
#                                sensitivities with the adjoint eikonal
#   shapeOptimisation/motorBike  the same flow with volumetricBSplinesFI
#                                sensitivities, conjugate gradient with the
#                                Armijo line search and the bounded
#                                volumetric B-splines morpher: two cycles,
#                                then cumulativeDisplacement
#
# The tutorials mesh the motorBike with snappyHexMesh at level 7 on 20
# processors. The gate meshes it at level 4 (refinementBox level 3, 31 571
# cells) with OpenFOAM's snappyHexMesh, and both codes run on that mesh with
# tight linear solvers and 30 primal and 30 adjoint iterations per cycle
# (averaging from iteration 15).
#
# The Debian OpenFOAM v1912 build computes potentialFoam's
# fvc::reconstruct(phi) with its defective tensor & vector product (see
# docs/solvers.md), which gives velocities of 4e4 on this mesh and makes the
# optimisation diverge, so both codes start from VelaCFD's exact potential
# flow. (potentialFoam itself is not compared here: on this snappy mesh
# the two codes' phi differ by 2e-4, an open item.)
#
# Compared (1e-8 of the largest value): every field of the written times,
# the objective, sensitivity, correction and control-point files, and the
# cumulative displacement. Later shape cycles amplify round-off in both
# codes alike (VelaCFD against itself on 1 and 4 threads: 1e-5 by the third
# cycle's last line-search step), so the gate stops after two.
#
# Must-fail control: UInf of the drag objective changed by 0.1% in
# VelaCFD's copy of the sensitivity-map case.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/adjoint/adjoint_motorbike_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adjoint_motorbike_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v adjointOptimisationFoam >/dev/null || { echo "OpenFOAM is not sourced (adjointOptimisationFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="python3 $HERE/../solvers/compare_fields.py"
RTOL=1e-8

ROOT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/adjointOptimisationFoam/shapeOptimisation/motorBike" ]; then ROOT=$d; break; fi
done
[ -n "$ROOT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT=$ROOT/incompressible/adjointOptimisationFoam
echo "== OpenFOAM: $(command -v adjointOptimisationFoam), tutorials: $TUT, work dir: $WORK"

edit() {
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
runOF() {  # <dir> <application> [args]
    local d=$1
    shift
    (cd "$d" && "$@" > "log.$1" 2>&1) || { echo "$1 failed in $d"; tail -20 "$d/log.$1"; exit 1; }
}
runVela() {  # <dir> [vela args]
    local d=$1
    shift
    (cd "$d" && "$BUILD/vela" "$@" > "log.vela${1:+.$1}" 2>&1) ||
        { echo "vela $* failed in $d"; tail -20 "$d/log.vela${1:+.$1}"; exit 1; }
}

# -- the mesh: the tutorial's snappyHexMesh at level 4 --------------------------
m="$WORK/mesh"
rm -rf "${m:?}"
cp -r "$TUT/shapeOptimisation/motorBike" "$m"
chmod -R u+w "$m"
cp "$ROOT/resources/geometry/motorBike.obj.gz" "$m/constant/triSurface/"
edit "$m/system/snappyHexMeshDict" "s.replace('level 7;', 'level 4;', 1).replace('level (7 7);', 'level (4 4);', 1).replace('levels ((1E15 4));', 'levels ((1E15 3));', 1)"
runOF "$m" surfaceFeatureExtract
runOF "$m" blockMesh
runOF "$m" snappyHexMesh -overwrite
echo "   $(grep -m1 'cells:' "$m/log.snappyHexMesh" || true)"

# case <dir> <shape|sens>: the tutorial on the gate's mesh, tight solvers,
# 30 + 30 iterations, ASCII output.
mkcase() {
    local d=$1 src=$TUT/shapeOptimisation/motorBike
    [ "$2" = sens ] && src=$TUT/sensitivityMaps/motorBike
    rm -rf "${d:?}"
    cp -r "$src" "$d"
    chmod -R u+w "$d"
    rm -f "$d/Allrun" "$d/Allclean"
    [ -d "$d/constant/controlPoints.org" ] && cp -r "$d/constant/controlPoints.org" "$d/constant/controlPoints"
    cp -r "$m/constant/polyMesh" "$d/constant/"
    rm -rf "$d/0"
    cp -r "$d/0.orig" "$d/0"
    python3 - "$d" <<'PY'
import re, sys
d = sys.argv[1]
p = f"{d}/system/fvSolution"
s = open(p).read()
i, j = s.index("solvers"), s.index("potentialFlow")
s = (s[:i] + "solvers\n{\n"
     '    "p|pa|Phi|ma" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 20000; }\n'
     '    "U|Ua|nuTilda|nuaTilda|yWall|da" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }\n'
     "}\n\n" + s[j:])
open(p, "w").write(s)
p = f"{d}/system/optimisationDict"
s = open(p).read()
s = re.sub(r"nIters\s+\d+;", "nIters 30;", s)
s = re.sub(r"startIter\s+\d+;", "startIter 15;", s)
open(p, "w").write(s)
# The advectionDiffusion wall distance: a fixed 15 iterations (its 1e-5
# tolerance meets round-off on the moved meshes).
p = f"{d}/system/fvSchemes"
s = open(p).read()
s = re.sub(r"(advectionDiffusionCoeffs\s*\{[^}]*?)tolerance\s+[^;]*;", r"\1tolerance 1e-12;", s)
s = re.sub(r"(advectionDiffusionCoeffs\s*\{[^}]*?)maxIter\s+[^;]*;", r"\1maxIter 15;", s)
open(p, "w").write(s)
p = f"{d}/system/controlDict"
s = open(p).read()
for k, v in (("writePrecision", "17"), ("writeFormat", "ascii"), ("writeCompression", "off")):
    s = re.sub(k + r"\s+[^;]*;", f"{k} {v};", s)
open(p, "w").write(s)
PY
}

fail=0
# cmpopt <of dir> <vela dir>: every file under optimisation/, numbers to
# RTOL of the file's largest value.
cmpopt() {
    python3 - "$1/optimisation" "$2/optimisation" "$RTOL" <<'PY' || fail=1
import os, re, sys
a, b, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
ok = True
for root, _, files in sorted(os.walk(a)):
    for f in sorted(files):
        pa = os.path.join(root, f)
        pb = os.path.join(b, os.path.relpath(pa, a))
        if not os.path.exists(pb):
            print(f"  {os.path.relpath(pa, a)}: missing in VelaCFD's run  FAILED")
            ok = False
            continue
        x = [float(t) for t in num.findall(open(pa).read())]
        y = [float(t) for t in num.findall(open(pb).read())]
        if len(x) != len(y):
            print(f"  {os.path.relpath(pa, a)}: {len(x)} vs {len(y)} numbers  FAILED")
            ok = False
            continue
        ref = max((abs(v) for v in x), default=0) or 1
        d = max((abs(p - q) for p, q in zip(x, y)), default=0) / ref
        good = d <= tol
        ok &= good
        print(f"  {os.path.relpath(pa, a)}: {len(x)} numbers, rel {d:.2e}" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}

# -- initial potential flow ----------------------------------------------------
s="$WORK/sens"
sv="$WORK/sens_vela"
mkcase "$s" sens
cp -r "$s" "$sv"
# Both codes start from the exact potential flow.
runVela "$sv" -solver potentialFoam -writephi
cp "$sv/0/U" "$sv/0/p" "$sv/0/phi" "$s/0/"

# -- sensitivity maps ----------------------------------------------------------
c="${sv}_control"
rm -rf "${c:?}"
cp -r "$sv" "$c"
edit "$c/system/optimisationDict" "s.replace('UInf       20;', 'UInf       20.02;')"
runOF "$s" adjointOptimisationFoam
runVela "$sv" -strict
echo "== sensitivityMaps/motorBike: fields at 60"
sfields=$(cd "$s/60" && ls | grep -v "^uniform$\|^polyMesh$" | tr '\n' ' ')
$FIELDS "$sv/60" "$s/60" $RTOL $sfields || fail=1
cmpopt "$s" "$sv"

# -- shape optimisation, two cycles, then cumulativeDisplacement ---------------
o="$WORK/shape"
ov="$WORK/shape_vela"
mkcase "$o" shape
edit "$o/system/controlDict" "re.sub(r'endTime\s+[^;]*;', 'endTime 2;', s)"
cp "$sv/0/U" "$sv/0/p" "$o/0/"
cp -r "$o" "$ov"
runOF "$o" writeActiveDesignVariables
runOF "$o" adjointOptimisationFoam
runOF "$o" cumulativeDisplacement
runVela "$ov" writeActiveDesignVariables
runVela "$ov" -strict
# VelaCFD's cumulativeDisplacement is not on main yet: OpenFOAM's utility
# post-processes VelaCFD's moved meshes (the points are compared below).
runOF "$ov" cumulativeDisplacement
for t in 1 2; do
    echo "== shapeOptimisation/motorBike: fields at $t"
    ofields=$(cd "$o/$t" && ls | grep -v "^uniform$\|^polyMesh$\|^meshPhi$" | tr '\n' ' ')
    $FIELDS "$ov/$t" "$o/$t" $RTOL $ofields || fail=1
done
echo "== shapeOptimisation/motorBike: optimisation files"
cmpopt "$o" "$ov"
echo "== shapeOptimisation/motorBike: moved points at 2"
python3 - "$o/2/polyMesh/points" "$ov/2/polyMesh/points" "$RTOL" <<'PY' || fail=1
import re, sys
def pts(p):
    s = open(p).read()
    s = s[s.index("\n(") + 2:]
    return [float(x) for x in re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", s)]
a, b = pts(sys.argv[1]), pts(sys.argv[2])
d = max(abs(x - y) for x, y in zip(a, b)) if len(a) == len(b) else float("inf")
print(f"  points: {len(a) // 3} points, max |diff| {d:.2e}" + ("" if d <= 1e-12 else "  FAILED"))
sys.exit(0 if d <= 1e-12 else 1)
PY

echo "== control: drag UInf changed by 0.1% (must fail)"
runVela "$c" -strict
if python3 - "$s/optimisation" "$c/optimisation" <<'PY'
import re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
f = "/objective/0/dragadjS1"
x = [float(t) for t in num.findall(open(sys.argv[1] + f).read())]
y = [float(t) for t in num.findall(open(sys.argv[2] + f).read())]
sys.exit(0 if max(abs(p - q) for p, q in zip(x, y)) <= 1e-8 * max(abs(v) for v in x) else 1)
PY
then
    echo "control passed: the comparison cannot tell UInf apart"
    fail=1
else
    echo "  control fails as it should"
fi

[ $fail = 0 ] && echo "adjoint motorBike: matches OpenFOAM" || { echo "adjoint motorBike: FAILED"; exit 1; }

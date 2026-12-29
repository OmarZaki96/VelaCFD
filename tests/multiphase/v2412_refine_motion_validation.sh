#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's dynamicRefineFvMesh with a `solvers`
# dictionary, used for cases whose controlDict banner names v2412
# (io::v2412Dialect()). In v2412 dynamicRefineFvMesh is a
# dynamicMotionSolverListFvMesh: each mesh update first refines (and
# unrefines) the mesh at its current points, then the listed motion solvers
# move it. The motion's initial points (points0) follow every refinement as
# points0MotionSolver::updateMesh maps them: a kept point keeps its own, a
# new point takes its master point's plus its offset from the master scaled
# by the bounding-box spans. v1912 ignores the `solvers` dictionary and only
# refines (the interFoam oscillatingBox tutorial of v2412 needs both).
#
# The case is a 1 m box of 10^3 cells (atmosphere on top, walls elsewhere)
# with water up to y = 0.2, refined twice around the interface and moved
# whole by a solidBody oscillatingLinearMotion, 6 steps of interFoam (the
# damBreak tutorial's schemes and transport, every linear solver converged
# to 1e-12, the alpha predictor with at least 10 sweeps). OpenFOAM v1912, which CI installs, has no v2412, so the fields,
# points and points0 at the end are compared with what OpenFOAM v2412
# computed for the same case, stored gzipped in
# tests/multiphase/data/v2412RefineMotion (15 digits): points0 must agree to
# 1e-12, the points to 1e-12 and the fields to TOL 1e-9. Checks: the log
# names the v2412 forms and both refinements; the same case with a v1912
# banner (refined, not moved) must FAIL against the reference points.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored references
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the case CI runs).
#
# Usage: tests/multiphase/v2412_refine_motion_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_refine_motion_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_refine_motion_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412RefineMotion"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-9
CMP="U p_rgh alpha.water"
STEPS=6
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak/damBreak" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

# makeCase <dir> <release>: the damBreak tutorial's constant and system files
# with a 3-D box mesh, its own initial fields, the banner, the run length,
# ascii output, converged solvers and the refining, moving mesh; meshed with
# the OpenFOAM utilities (also used by the VelaCFD runs).
makeCase() {
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh" "$c/0"
    # The tutorial #sincludes cellPointFace sets (system/sampling); this gate
    # compares fields only, and sets refuse refined meshes with point values.
    rm -f "$c/system/sampling"
    python3 - "$c" "$2" "$STEPS" <<'PY'
import os, re, sys
c, release, steps = sys.argv[1], sys.argv[2], int(sys.argv[3])
def edit(p, f):
    s = open(p).read(); s2 = f(s)
    if s2 == s:
        sys.exit("edit had no effect on " + p)
    open(p, "w").write(s2)
def setk(s, k, v):
    if re.search(r"^\s*" + k + r"\s", s, re.M):
        return re.sub(r"^(\s*" + k + r"\s+)[^;]+;", lambda m: m.group(1) + v + ";", s, count=1, flags=re.M)
    return s + "\n" + k + " " + v + ";\n"
def control(s):
    s = re.sub(r"Version:  v[0-9]+", "Version:  " + release, s, count=1)
    for k, v in (("deltaT", "1e-05"), ("endTime", "%g" % (1e-5 * steps)), ("writeControl", "timeStep"),
                 ("writeInterval", str(steps)), ("adjustTimeStep", "no"), ("writeFormat", "ascii"),
                 ("writePrecision", "15"), ("writeCompression", "off")):
        s = setk(s, k, v)
    return s
edit(c + "/system/controlDict", control)
def solution(t):
    t = re.sub(r"(\brelTol\s+)[^;]+;", r"\g<1>0;", t)
    t = re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-12;", t)
    # The MULES predictor's one symGaussSeidel sweep would leave the alpha
    # solve to the smoother's cell order (VelaCFD's is multicolour): converge it.
    t = re.sub(r"(MULESCorr\s+yes;)", r"\g<1>\n        minIter         10;", t)
    return re.sub(r"(\bmaxIter\s+)[^;]+;", r"\g<1>2000;", t)
edit(c + "/system/fvSolution", solution)
head = lambda cls, obj: ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n"
                         "    object      %s;\n}\n\n" % (cls, obj))
open(c + "/system/blockMeshDict", "w").write(head("dictionary", "blockMeshDict") + """\
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (10 10 10) simpleGrading (1 1 1));
boundary
(
    atmosphere { type patch; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (0 3 2 1) (4 5 6 7)); }
);
""")
open(c + "/system/setFieldsDict", "w").write(head("dictionary", "setFieldsDict") + """\
defaultFieldValues (volScalarFieldValue alpha.water 0);
regions (boxToCell { box (0 0 0) (1 0.2 1); fieldValues (volScalarFieldValue alpha.water 1); });
""")
os.makedirs(c + "/0")
open(c + "/0/U", "w").write(head("volVectorField", "U") + """\
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }
    walls { type movingWallVelocity; value uniform (0 0 0); }
}
""")
open(c + "/0/p_rgh", "w").write(head("volScalarField", "p_rgh") + """\
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    atmosphere { type totalPressure; p0 uniform 0; }
    walls { type fixedFluxPressure; value uniform 0; }
}
""")
open(c + "/0/alpha.water", "w").write(head("volScalarField", "alpha.water") + """\
dimensions      [0 0 0 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }
    walls { type zeroGradient; }
}
""")
open(c + "/constant/dynamicMeshDict", "w").write(head("dictionary", "dynamicMeshDict") + """\
dynamicFvMesh   dynamicRefineFvMesh;
solvers
{
    box
    {
        motionSolver            solidBody;
        solidBodyMotionFunction oscillatingLinearMotion;
        amplitude               (0.1 0.02 0);
        omega                   6.283185307179586;
    }
}
refineInterval  1;
field           alpha.water;
lowerRefineLevel 0.001;
upperRefineLevel 0.999;
unrefineLevel   10;
nBufferLayers   1;
maxRefinement   2;
maxCells        200000;
dumpLevel       false;
correctFluxes   ((phi none) (nHatf none) (rhoPhi none) (alphaPhi0.water none) (ghf none) (alphaPhiUn none));
""")
PY
    grep -q "Version:  $2 " "$c/system/controlDict" || { echo "no banner in $c/system/controlDict"; exit 1; }
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
        { echo "meshing failed in $c"; exit 1; }
}

endTime() {  # <case dir>: the last time directory
    (cd "$1" && ls -d [0-9]* | sort -g | tail -1)
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    c="$WORK/box.of"
    makeCase "$c" v2412
    (cd "$c" && interFoam > log.interFoam 2>&1) || { echo "interFoam failed in $c"; exit 1; }
    t=$(endTime "$c")
    mkdir -p "$REF"
    for f in $CMP; do gzip -9 -c "$c/$t/$f" > "$REF/$f.gz"; done
    for f in points points0; do gzip -9 -c "$c/$t/polyMesh/$f" > "$REF/$f.gz"; done
    echo "references written to $REF"
    exit 0
fi

# maxPointDiff <points file> <reference points file>: the largest coordinate
# difference (inf for another number of points).
maxPointDiff() {
    python3 - "$1" "$2" <<'PY'
import re, sys
def pts(p):
    s = open(p).read()
    m = re.search(r"\n(\d+)\s*\n\(", s)
    n = int(m.group(1))
    return re.findall(r"\(([-+0-9.eE]+) ([-+0-9.eE]+) ([-+0-9.eE]+)\)", s[m.end():])[:n]
a, b = pts(sys.argv[1]), pts(sys.argv[2])
if len(a) != len(b):
    print("inf"); sys.exit()
print(max(abs(float(x) - float(y)) for p, q in zip(a, b) for x, y in zip(p, q)))
PY
}
within() { python3 -c "import sys; sys.exit(0 if float('$1') <= $2 else 1)"; }

fail=0
ref="$WORK/box.ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in $CMP points points0; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
for rel in v2412 v1912; do
    c="$WORK/box.$rel"
    makeCase "$c" $rel
    if [ $rel = v1912 ]; then
        # v1912 does not read the solvers dictionary: not -strict.
        (cd "$c" && "$BUILD/vela" > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    fi
    t=$(endTime "$c")
    d=$(maxPointDiff "$c/$t/polyMesh/points" "$ref/points")
    if [ $rel = v2412 ]; then
        echo "== refining, moving box, v2412 banner: fields at $t against OpenFOAM v2412"
        grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
            { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
        n=$(grep -c "^Refined from" "$c/log.vela" || true)
        [ "$n" = 2 ] || { echo "  $n refinements, expected 2  FAILED"; fail=1; }
        d0=$(maxPointDiff "$c/$t/polyMesh/points0" "$ref/points0")
        echo "  points0: max |diff| = $d0"
        within "$d0" 1e-12 || { echo "  points0 FAILED"; fail=1; }
        echo "  points: max |diff| = $d"
        within "$d" 1e-12 || { echo "  points FAILED"; fail=1; }
        python3 "$FIELDS" "$c/$t" "$ref" $TOL $CMP || fail=1
    elif within "$d" 1e-12; then
        echo "  v1912 banner: the points match the v2412 reference  FAILED"; fail=1
    else
        echo "  v1912 banner: the points differ from the v2412 reference (max $d), as they should"
    fi
done

[ $fail -eq 0 ] && echo "v2412 dynamicRefineFvMesh with motion: matches OpenFOAM v2412" ||
    { echo "v2412 refine + motion: FAILED"; exit 1; }

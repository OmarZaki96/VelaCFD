#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 oscillatingLinearMotion solid-body
# motion, used for cases whose controlDict banner names v2412
# (io::v2412Dialect()): omega and amplitude are Function1s of time, and the
# optional phaseShift (Function1, time) and verticalShift (Function1, vector)
# give the displacement amplitude sin(omega (t + phaseShift)) +
# verticalShift (v1912: constant omega and amplitude, no shifts; the
# interFoam sloshingCylinder tutorial of v2412 uses both shifts).
#
# The case is the interFoam damBreak tutorial with the whole mesh moving by
# dynamicMotionSolverFvMesh/solidBody oscillatingLinearMotion (omega a
# table, phaseShift, verticalShift), 3 steps. OpenFOAM v1912, which CI
# installs, has no v2412, so the fields and points are compared with what
# OpenFOAM v2412 computed for the same case, stored gzipped in
# tests/multiphase/data/v2412Motion (15 digits); the points must agree to
# 1e-12 and the fields to TOL 1e-8 (every linear solver converged to 1e-12;
# U agrees to 1e-10 after one step and to 5e-9 after three, the usual
# round-off growth of the interface). Checks: the log names the v2412
# forms; the same case with a v1912 banner must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored references
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the case CI runs).
#
# Usage: tests/multiphase/v2412_motion_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_motion_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_motion_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412Motion"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
CMP="U p_rgh alpha.water"
STEPS=3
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

# makeCase <dir> <release>: copies the tutorial, sets the banner, the run
# length, ascii output, converged solvers and the moving mesh, and meshes it
# with the OpenFOAM utilities (also used by the VelaCFD runs).
makeCase() {
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh"
    python3 - "$c" "$2" "$STEPS" <<'PY'
import re, sys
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
    for k, v in (("deltaT", "0.002"), ("endTime", repr(0.002 * steps)), ("writeControl", "timeStep"),
                 ("writeInterval", str(steps)), ("adjustTimeStep", "no"), ("writeFormat", "ascii"),
                 ("writePrecision", "15"), ("writeCompression", "off")):
        s = setk(s, k, v)
    return s
edit(c + "/system/controlDict", control)
def solution(t):
    t = re.sub(r"(\brelTol\s+)[^;]+;", r"\g<1>0;", t)
    t = re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-12;", t)
    return re.sub(r"(\bmaxIter\s+)[^;]+;", r"\g<1>2000;", t)
edit(c + "/system/fvSolution", solution)
open(c + "/constant/dynamicMeshDict", "w").write("""FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      dynamicMeshDict;
}

dynamicFvMesh   dynamicMotionSolverFvMesh;
motionSolver    solidBody;
solidBodyMotionFunction oscillatingLinearMotion;
oscillatingLinearMotionCoeffs
{
    amplitude     (0.02 0.01 0);
    omega         table ((0 20) (1 30));
    phaseShift    0.01;
    verticalShift (0.003 -0.002 0);
}
""")
PY
    grep -q "Version:  $2 " "$c/system/controlDict" || { echo "no banner in $c/system/controlDict"; exit 1; }
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && cp 0/alpha.water.orig 0/alpha.water &&
        setFields > log.setFields 2>&1) || { echo "meshing failed in $c"; exit 1; }
}

endTime() {  # <case dir>: the last time directory
    (cd "$1" && ls -d [0-9]* | sort -g | tail -1)
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    c="$WORK/damBreak.of"
    makeCase "$c" v2412
    (cd "$c" && interFoam > log.interFoam 2>&1) || { echo "interFoam failed in $c"; exit 1; }
    t=$(endTime "$c")
    mkdir -p "$REF"
    for f in $CMP; do gzip -9 -c "$c/$t/$f" > "$REF/$f.gz"; done
    gzip -9 -c "$c/$t/polyMesh/points" > "$REF/points.gz"
    echo "references written to $REF"
    exit 0
fi

# maxPointDiff <points file> <reference points file>: the largest coordinate
# difference.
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

fail=0
ref="$WORK/damBreak.ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in $CMP points; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
for rel in v2412 v1912; do
    c="$WORK/damBreak.$rel"
    makeCase "$c" $rel
    if [ $rel = v1912 ]; then
        # v1912 reads constant omega/amplitude and no shifts: give it a
        # constant omega (the shifts are then unread, so not -strict).
        sed -i 's/omega         table ((0 20) (1 30));/omega         20;/' "$c/constant/dynamicMeshDict"
        (cd "$c" && "$BUILD/vela" > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    fi
    t=$(endTime "$c")
    d=$(maxPointDiff "$c/$t/polyMesh/points" "$ref/points")
    if [ $rel = v2412 ]; then
        echo "== damBreak with oscillatingLinearMotion, v2412 banner: fields at $t against OpenFOAM v2412"
        grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
            { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
        echo "  points: max |diff| = $d"
        python3 -c "import sys; sys.exit(0 if float('$d') <= 1e-12 else 1)" || { echo "  points FAILED"; fail=1; }
        python3 "$FIELDS" "$c/$t" "$ref" $TOL $CMP || fail=1
    elif python3 -c "import sys; sys.exit(0 if float('$d') <= 1e-12 else 1)"; then
        echo "  v1912 banner: the points match the v2412 reference  FAILED"; fail=1
    else
        echo "  v1912 banner: the points differ from the v2412 reference (max $d), as they should"
    fi
done

[ $fail -eq 0 ] && echo "v2412 oscillatingLinearMotion: matches OpenFOAM v2412" || { echo "v2412 motion: FAILED"; exit 1; }

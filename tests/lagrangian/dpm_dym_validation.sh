#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of DPMDyMFoam (DPMFoam on a moving mesh): VelaCFD against
# a real OpenFOAM installation. v1912 has no DPMDyMFoam tutorial, so the
# cases are the DPMFoam Goldschmidt bed (24750 glass beads, coupled cloud,
# ErgunWenYu drag, symmetry planes) on a moving mesh, continued from a
# static DPMFoam state at 0.001 s (from t = 0 the first step is a shock:
# alphac's old level is the empty-bed 1). The points written at 0.001 s are
# those of the motion at that time, so the first move is one step's.
#
# Linear solvers tightened in both codes as in dpm_validation.sh.
#
#   translate  linearMotion (0 0 0.5) m/s (upwards), no collisions, 10 steps: the
#              carrier (U.air, p, alpha.air, phi.air, Ucf, meshPhi) and every
#              parcel at 0.0011 and 0.0012 s to 1e-9, the cloud summary of
#              every step
#   collide    the same motion with the tutorial's pair collisions, 4 steps
#              (OpenFOAM rebuilds the interaction lists before every
#              collision on a changing mesh, ~1 min per step): carrier and
#              parcels (positions of a colliding cloud are written in the
#              geometry at the start of the step) to 1e-9
#   rotate     rotatingMotion about z (5 rad/s), no collisions, 2 steps. The
#              faces are no longer axis-aligned, and the Debian v1912 build's
#              tmp<tensorField> & tmp<vectorField> aliasing defect corrupts
#              fvc::reconstruct (that OpenFOAM run blows up within ten
#              steps; a correctly compiled v1912 agrees with VelaCFD to
#              1e-13). VelaCFD runs with VELA_EMULATE_V1912_ALIASING=3d,
#              which reproduces the defect; checks the stale symmetry
#              constraints and normals of a rotated mesh, to 1e-9.
# (A sideways translation, (0 0.5 0), is not used: OpenFOAM's particle
# tracking never finishes its fourth step, with or without the defect below.)
# Must-fail control: VelaCFD with the translation velocity 0.5 -> 0.5005
# must fail the translate comparison.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/dpm_dym_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SOLVERS=$(cd "$HERE/../solvers" && pwd)
BUILD=$(cd "${1:?usage: dpm_dym_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v DPMDyMFoam >/dev/null || { echo "OpenFOAM is not sourced (DPMDyMFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/DPMFoam/Goldschmidt" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/DPMFoam/Goldschmidt"
echo "== OpenFOAM: $(command -v DPMDyMFoam), tutorial: $TUT, work dir: $WORK"

edit() {  # file python-expression-on-s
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

# The static state at 0.001 s (DPMFoam, as dpm_validation.sh's exact part).
base="$WORK/base"
rm -rf "$base"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base"/[1-9]* "$base"/0.[0-9]* "$base/constant/polyMesh"
grep -q "startFrom *latestTime;" "$base/system/controlDict" || { echo "the tutorial does not start from latestTime"; exit 1; }
edit "$base/system/controlDict" "re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat ascii;', s)"
edit "$base/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 15;', s)"
edit "$base/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 0.001;', s)"
edit "$base/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 0.001;', s)"
edit "$base/system/fvSolution" "re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)"
edit "$base/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', s)"
edit "$base/system/fvSolution" "s.replace('solver          GAMG;', 'solver          PCG;').replace('smoother        GaussSeidel;', 'preconditioner  DIC;\n        maxIter         2000;')"
# CorrectPhi's pcorr (a moving mesh corrects the face-velocity flux).
edit "$base/system/fvSolution" "s.replace('solvers\n{', 'solvers\n{\n    \"pcorr.*\"\n    {\n        solver PCG;\n        preconditioner DIC;\n        tolerance 1e-14;\n        relTol 0;\n        maxIter 2000;\n    }\n', 1)"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
grep -q "collisionModel pairCollision;" "$base/constant/kinematicCloudProperties" ||
    { echo "the tutorial does not use pairCollision"; exit 1; }
grep -q "type            noSlip;" "$base/0/U.air" || { echo "the tutorial's walls are not noSlip"; exit 1; }
base_n="$WORK/base_nocollide"
rm -rf "$base_n"
cp -r "$base" "$base_n"
edit "$base_n/constant/kinematicCloudProperties" "s.replace('collisionModel pairCollision;', 'collisionModel none;')"
(cd "$base" && DPMFoam > log.of 2>&1) &
p1=$!
(cd "$base_n" && DPMFoam > log.of 2>&1) || { echo "OpenFOAM (static state) failed"; exit 1; }
wait "$p1" || { echo "OpenFOAM (static state) failed"; exit 1; }

mk() {  # name base endTime writeInterval motion-function coeffs
    local d="$WORK/$1"
    rm -rf "${d:?}"
    mkdir "$d"
    cp -r "$2/0" "$2/0.001" "$2/constant" "$2/system" "$d/"
    edit "$d/system/controlDict" "re.sub(r'\napplication\s+[^;]*;', '\napplication DPMDyMFoam;', s)"
    edit "$d/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $3;', s)"
    edit "$d/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $4;', s)"
    # Moving walls: the wall velocity of the moved faces.
    for t in 0 0.001; do
        edit "$d/$t/U.air" "re.sub(r'(walls\s*\{\s*type\s+)[^;]*;[^}]*', r'\1movingWallVelocity;\n        value           uniform (0 0 0);\n    ', s, count=1)"
    done
    cat > "$d/constant/dynamicMeshDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver solidBody;
solidBodyMotionFunction $5;
$6
EOF
}
# The points of the motion at 0.001 s.
movePoints() {  # case kind
    mkdir -p "$1/0.001/polyMesh"
    python3 - "$1/constant/polyMesh/points" "$1/0.001/polyMesh/points" "$2" <<'PY'
import math, re, sys
src, dst, kind = sys.argv[1:4]
s = open(src).read()
head, body = s.split("\n(", 1)
def f(m):
    x, y, z = map(float, m.groups())
    if kind == "translate":
        z = z + 0.5 * 0.001
    else:
        a = 5 * 0.001
        c, sn = math.cos(a), math.sin(a)
        x, y = x * c - y * sn, x * sn + y * c
    return "(%.17g %.17g %.17g)" % (x, y, z)
open(dst, "w").write(head + "\n(" + re.sub(r"\(([-\d.e+]+) ([-\d.e+]+) ([-\d.e+]+)\)", f, body))
PY
}
translate="velocity (0 0 0.5);"
rotate="origin (0 0 0);
axis (0 0 1);
omega 5;"
for w in of vela; do
    mk "translate_$w" "$base_n" 0.0012 0.0001 linearMotion "$translate"
    movePoints "$WORK/translate_$w" translate
    mk "collide_$w" "$base" 0.00108 0.00004 linearMotion "$translate"
    movePoints "$WORK/collide_$w" translate
    mk "rotate_$w" "$base_n" 0.00104 0.00002 rotatingMotion "$rotate"
    movePoints "$WORK/rotate_$w" rotate
done
mk control "$base_n" 0.0012 0.0001 linearMotion "velocity (0 0 0.5005);"
movePoints "$WORK/control" translate

pids=()
for c in translate_of collide_of rotate_of; do
    (cd "$WORK/$c" && DPMDyMFoam > log.of 2>&1) &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || { echo "OpenFOAM failed"; tail "$WORK"/*_of/log.of; exit 1; }; done
for c in translate_vela collide_vela control; do
    "$BUILD/vela" -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 ||
        { echo "vela failed ($c)"; tail -20 "$WORK/$c/log.vela"; exit 1; }
done
VELA_EMULATE_V1912_ALIASING=3d "$BUILD/vela" -strict -case "$WORK/rotate_vela" > "$WORK/rotate_vela/log.vela" 2>&1 ||
    { echo "vela failed (rotate)"; tail -20 "$WORK/rotate_vela/log.vela"; exit 1; }
grep Timing "$WORK/translate_vela/log.vela" || true

compare() {  # case times... (fields, parcels, cloud summary)
    local c=$1 r=0
    shift
    for t in "$@"; do
        python3 "$SOLVERS/compare_fields.py" "$WORK/${c}_vela/$t" "$WORK/${c}_of/$t" 1e-9 \
            U.air p alpha.air phi.air Ucf meshPhi || r=1
        python3 "$HERE/compare_cloud.py" "$WORK/${c}_of/$t/lagrangian/kinematicCloud" \
            "$WORK/${c}_vela/$t/lagrangian/kinematicCloud" 1e-9 || r=1
    done
    return $r
}
fail=0
echo "-- translate (linearMotion, no collisions, 10 steps)"
compare translate 0.0011 0.0012 || fail=1
python3 "$HERE/compare_cloud_log.py" "$WORK/translate_of/log.of" "$WORK/translate_vela/log.vela" --min-steps 10 || fail=1
echo "-- collide (linearMotion, pair collisions, 4 steps)"
compare collide 0.00104 0.00108 || fail=1
python3 "$HERE/compare_cloud_log.py" "$WORK/collide_of/log.of" "$WORK/collide_vela/log.vela" --min-steps 4 || fail=1
echo "-- rotate (rotatingMotion, 2 steps, v1912 aliasing emulated)"
compare rotate 0.00102 0.00104 || fail=1

echo "-- must-fail control (translation velocity 0.5 -> 0.5005)"
if python3 "$SOLVERS/compare_fields.py" "$WORK/control/0.0012" "$WORK/translate_of/0.0012" 1e-9 U.air p phi.air Ucf meshPhi \
    > "$WORK/control.txt" 2>&1; then
    echo "== control: the perturbed run PASSED (the gate cannot detect a change): FAIL"
    fail=1
else
    echo "== control: detected (as it must be)"
fi

[ "$fail" = 0 ] && echo "== DPMDyMFoam validation: PASS" || { echo "== DPMDyMFoam validation: FAIL"; exit 1; }

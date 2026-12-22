#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of particle tracking on a moving mesh: VelaCFD (the `vela`
# command, as icoUncoupledKinematicParcelDyMFoam) against a real OpenFOAM
# installation. The case is the hopperInitialState tutorial (3300 glass
# beads, collisions off, walls rebounding: e 0.97, mu 0.09) with the whole
# mesh rotating as a solid body (rotatingMotion about the hopper's middle),
# so the parcels are tracked through moving tets and rebound from moving
# walls. Parcels are matched by origId and every one is compared (position,
# velocity, diameter, age). The cloud is deterministic, so the match is to
# round-off.
#
# Cases:
#   moving    walls with movingWallVelocity, omega 8 rad/s, to 0.1 s
#   noslip    the tutorial's noSlip walls (fixed zero U: the wall's
#             tangential velocity in the rebound is the carrier's, its
#             normal velocity the mesh motion's), to 0.05 s
#   mixer     the mixerVesselAMI2D tutorial (multiSolidBody rotor and
#             stator, cyclicAMI between them, cellPoint U from the moving
#             walls) without pair collisions, to 0.05 s: parcels cross the
#             rotating AMI (checked: some parcel changes cell zone)
#   collide   the mixerVesselAMI2D tutorial as it is (pairCollision with
#             2 move-collide sub-cycles: the tets move over each
#             sub-cycle's part of the mesh motion; wall contacts with the
#             moving rotor and stator), to 5 ms: every parcel and the
#             cloud summary of every step (contacts start after ~2.5 ms;
#             checked: rotational kinetic energy appears)
#   restart   moving, restarted at 0.05 s from OpenFOAM's own output
#             (moved points, lagrangian and uniform/lagrangian state;
#             the injector removed, see below)
# The cloud summary of the log must match too.
#
# Must-fail control: noslip with omega changed by 0.1% in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/kinematic_dym_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: kinematic_dym_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v icoUncoupledKinematicParcelDyMFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (icoUncoupledKinematicParcelDyMFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_cloud.py"
TOL=${VELA_CLOUD_TOL:-1e-9}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
MIXER="$TUT/lagrangian/icoUncoupledKinematicParcelDyMFoam/mixerVesselAMI2D"
[ -d "$MIXER" ] || { echo "OpenFOAM tutorial $MIXER not found"; exit 1; }
TUT="$TUT/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState"
echo "== OpenFOAM: $(command -v icoUncoupledKinematicParcelDyMFoam), tutorial: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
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
setControl() {  # case endTime writeInterval
    edit "$1/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $2;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $3;', s)"
}
motion() {  # case omega
    cat > "$1/constant/dynamicMeshDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
solver solidBody;
solidBodyCoeffs
{
    solidBodyMotionFunction rotatingMotion;
    rotatingMotionCoeffs { origin (0.15 0.25 0); axis (0 0 1); omega $2; }
}
EOF
}

base="$WORK/hopper"
rm -rf "${base:?}"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base"/[1-9]* "$base"/0.[0-9]* "$base/constant/polyMesh"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
edit "$base/system/controlDict" "re.sub(r'\napplication\s+[^;]*;', '\napplication icoUncoupledKinematicParcelDyMFoam;', s)"
edit "$base/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 15;', s)"
# The moving walls' velocity (fvc::meshPhi) needs a ddt scheme.
edit "$base/system/fvSchemes" "re.sub(r'(ddtSchemes\s*\{\s*default\s+)none;', r'\1Euler;', s)"
edit "$base/constant/kinematicCloudProperties" "re.sub(r'collisionModel\s+\w+;', 'collisionModel none;', s)"
edit "$base/constant/kinematicCloudProperties" "re.sub(r'patchInteractionModel\s+none;', \
    'patchInteractionModel standardWallInteraction;\\n    standardWallInteractionCoeffs { type rebound; e 0.97; mu 0.09; }', s)"
motion "$base" 8

mk() {  # name: copies the base case
    rm -rf "${WORK:?}/$1"
    cp -r "$base" "$WORK/$1"
}
mk moving
setControl "$WORK/moving" 0.1 0.05
edit "$WORK/moving/0/U" "s.replace('type            noSlip;', 'type            movingWallVelocity;\\n        value           uniform (0 0 0);')"
mk noslip
setControl "$WORK/noslip" 0.05 0.025

rm -rf "${WORK:?}/mixer"
cp -r "$MIXER" "$WORK/mixer"
chmod -R u+w "$WORK/mixer"
rm -rf "$WORK/mixer"/log.* "$WORK/mixer/constant/polyMesh"
setControl "$WORK/mixer" 0.05 0.025
edit "$WORK/mixer/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 15;', s)"
edit "$WORK/mixer/system/controlDict" "re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat ascii;', s)"
edit "$WORK/mixer/constant/kinematicCloudProperties" "re.sub(r'collisionModel\s+\w+;', 'collisionModel none;', s)"
(cd "$WORK/mixer" && m4 system/blockMeshDict.m4 > system/blockMeshDict && blockMesh > log.blockMesh 2>&1) ||
    { echo "mixer blockMesh failed"; exit 1; }
rm -rf "${WORK:?}/collide"
cp -r "$WORK/mixer" "$WORK/collide"
cp "$MIXER/constant/kinematicCloudProperties" "$WORK/collide/constant/"
chmod u+w "$WORK/collide/constant/kinematicCloudProperties"
setControl "$WORK/collide" 0.005 0.0025

fail=0
runOF() {
    (cd "$1" && icoUncoupledKinematicParcelDyMFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -strict -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# Numbers of the cloud summary of the log (all time steps).
summaryCompare() {  # of-log vela-log
    python3 - "$1" "$2" <<'PY'
import re, sys
def nums(p):
    out, on = [], False
    for line in open(p):
        if line.startswith("Cloud: ") and "injector" not in line:
            on = True
        elif line.startswith(("ExecutionTime", "Timing")):
            on = False
        elif on and line.strip() and not re.match(r"\s*Added", line):
            out.append([float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", line)])
    return out
a, b = nums(sys.argv[1]), nums(sys.argv[2])
if len(a) != len(b):
    sys.exit("cloud summaries differ in length: %d vs %d lines" % (len(a), len(b)))
worst = 0.0
for x, y in zip(a, b):
    if len(x) != len(y):
        sys.exit("cloud summary lines differ: %s vs %s" % (x, y))
    for u, v in zip(x, y):
        # absolute floor: momentum components that are round-off zeros
        worst = max(worst, abs(u - v) / max(abs(u), abs(v), 1e-6))
print("cloud summary: max relative difference %.3e" % worst)
sys.exit(0 if worst < 1e-9 else 1)
PY
}
compareCase() {  # name times...
    local name=$1
    shift
    local ok=1
    for t in "$@"; do
        echo "-- $name, t = $t"
        python3 "$COMPARE" "$WORK/$name/$t/lagrangian/kinematicCloud" "$WORK/${name}_vela/$t/lagrangian/kinematicCloud" \
            "$TOL" || ok=0
    done
    summaryCompare "$WORK/$name/log.of" "$WORK/${name}_vela/log.vela" || ok=0
    [ "$ok" = 1 ] && echo "== $name: PASS" || { echo "== $name: FAIL"; fail=1; }
}

for name in moving noslip mixer collide; do
    rm -rf "${WORK:?}/${name}_vela"
    cp -r "$WORK/$name" "$WORK/${name}_vela"
done
rm -rf "${WORK:?}/noslip_control"
cp -r "$WORK/noslip" "$WORK/noslip_control"
motion "$WORK/noslip_control" 8.008

for name in moving noslip mixer collide; do runOF "$WORK/$name"; done
runVela "$WORK/moving_vela"
grep -q "^VelaCFD .* vela (icoUncoupledKinematicParcelDyMFoam)" "$WORK/moving_vela/log.vela" ||
    { echo "vela did not run icoUncoupledKinematicParcelDyMFoam"; fail=1; }
runVela "$WORK/noslip_vela"
runVela "$WORK/mixer_vela"
runVela "$WORK/collide_vela"
runVela "$WORK/noslip_control"

compareCase moving 0.05 0.1
compareCase noslip 0.025 0.05
compareCase mixer 0.025 0.05
compareCase collide 0.0025 0.005
grep -q "move-collide subCycles" "$WORK/collide/log.of" ||
    { echo "collide case: no move-collide sub-cycles"; fail=1; }
grep -q "Rotational kinetic energy       = [1-9]" "$WORK/collide/log.of" ||
    { echo "collide case: no contact (no rotational kinetic energy)"; fail=1; }
# Some parcel crossed the AMI between the rotor and the stator zone.
python3 - "$WORK/mixer" <<'PY' || { echo "mixer case: no parcel crossed the AMI"; fail=1; }
import re, sys
d = sys.argv[1]
def items(p):
    t = open(p).read()
    t = t[t.index("\n(", t.index("FoamFile")) :] if "FoamFile" in t else t
    return t
def cells(t):
    L = open(d + "/" + t + "/lagrangian/kinematicCloud/positions").read().split("\n")
    i = next(k for k, l in enumerate(L) if re.fullmatch(r"\d+", l.strip()))
    n = int(L[i])
    ids = open(d + "/" + t + "/lagrangian/kinematicCloud/origId").read().split("\n")
    j = next(k for k, l in enumerate(ids) if re.fullmatch(r"\d+", l.strip()))
    return {int(ids[j + 2 + k]): int(L[i + 2 + k].rsplit(")", 1)[1]) for k in range(n)}
z = open(d + "/constant/polyMesh/cellZones").read()
m = re.search(r"rotor\s*\{.*?cellLabels\s+List<label>\s+(\d+)\s*\((.*?)\)", z, re.S)
rotor = set(int(x) for x in m.group(2).split())
a, b = cells("0.025"), cells("0.05")
moved = sum(1 for k in a if k in b and (a[k] in rotor) != (b[k] in rotor))
print("mixer: %d parcels changed zone between 0.025 and 0.05 s" % moved)
sys.exit(0 if moved > 0 else 1)
PY
python3 - "$WORK/moving/0.1/polyMesh/points" "$WORK/moving_vela/0.1/polyMesh/points" <<'PY' || fail=1
import re, sys
def pts(p):
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", open(p).read().split("\n(", 1)[1])]
a, b = pts(sys.argv[1]), pts(sys.argv[2])
d = max(abs(u - v) for u, v in zip(a, b)) if len(a) == len(b) else float("inf")
print("moved points: max |diff| %.3e" % d)
sys.exit(0 if d < 1e-12 else 1)
PY
# The moving walls really are hit (the rotation moves the parcels sideways).
python3 - "$WORK/moving/log.of" <<'PY' || { echo "moving case: no sideways momentum (the walls never pushed a parcel)"; fail=1; }
import re, sys
px = [abs(float(m)) for m in re.findall(r"\n    Linear momentum\s+= \(([-\d.e+]+)", open(sys.argv[1]).read())]
sys.exit(0 if px and px[-1] > 1e-3 else 1)
PY

# Restart from OpenFOAM's 0.05 s output.
for c in restart restart_vela; do
    rm -rf "${WORK:?}/$c"
    mkdir "$WORK/$c"
    cp -r "$WORK/moving/0" "$WORK/moving/0.05" "$WORK/moving/constant" "$WORK/moving/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
    # OpenFOAM's manualInjection looks its positions up again at a restart,
    # on the moved mesh, where some are outside: no injector (all parcels
    # were injected at 0).
    edit "$WORK/$c/constant/kinematicCloudProperties" \
        "re.sub(r'injectionModels\s*\{.*?\n    \}', 'injectionModels\n    {\n    }', s, flags=re.S)"
done
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareCase restart 0.1
for f in cloudProperties kinematicCloudOutputProperties; do
    a="$WORK/restart/0.1/uniform/lagrangian/kinematicCloud/$f"
    b="$WORK/restart_vela/0.1/uniform/lagrangian/kinematicCloud/$f"
    if ! diff -q <(sed '1,/^\/\/ \*/d' "$a") <(sed '1,/^\/\/ \*/d' "$b") >/dev/null; then
        echo "uniform/lagrangian/kinematicCloud/$f differs:"
        diff <(sed '1,/^\/\/ \*/d' "$a") <(sed '1,/^\/\/ \*/d' "$b") | head -10
        fail=1
    fi
done

echo "-- must-fail control (omega changed by 0.1%)"
if python3 "$COMPARE" "$WORK/noslip/0.05/lagrangian/kinematicCloud" \
    "$WORK/noslip_control/0.05/lagrangian/kinematicCloud" "$TOL" >/dev/null; then
    echo "== control: the perturbed run PASSED the comparison (the gate cannot detect a change): FAIL"
    fail=1
else
    echo "== control: detected (as it must be)"
fi

[ "$fail" = 0 ] && echo "== moving-mesh kinematic cloud validation: PASS" ||
    { echo "== moving-mesh kinematic cloud validation: FAIL"; exit 1; }

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of DPMFoam: VelaCFD against a real OpenFOAM installation
# on the Goldschmidt tutorial (24750 glass beads fluidised by air from the
# bottom: coupled cloud, carrier volume fraction, ErgunWenYu drag,
# soft-sphere collisions, local rebound on every patch, symmetry planes).
#
# The linear solvers are tightened in both codes (tolerance 1e-14, relTol
# 0, PCG instead of GAMG for p): VelaCFD's DIC and Gauss-Seidel are
# multicolour variants that converge along another path than OpenFOAM's
# sequential ones, so with the tutorial's loose tolerances the two would
# differ by the solver tolerance rather than by round-off. Everything else
# is the tutorial as it is.
#
#   exact        100 steps (to 0.002 s): the cloud summary of every step to
#                1e-9 and, at 0.001 s, every parcel (matched by origId) and
#                the fields U.air, p, alpha.air and phi.air to 1e-9 (the bed
#                is chaotic: OpenFOAM's own runs with the particle density
#                changed by 1e-9 differ by 1e-5 in single parcel velocities
#                at 0.01 s)
#   restart      OpenFOAM and VelaCFD both continue VelaCFD's 0.001 s output
#                (carrier, cloud and collision records) to 0.002 s and must
#                agree to 1e-9 (a restart differs from the continuous run:
#                ddt(alphac) is zero in its first step, in both codes)
#   statistical  at 0.01 ... 0.05 s, bulk statistics of the cloud (heights
#                along z) within 3x OpenFOAM's own scatter (two more
#                OpenFOAM runs with the particle density changed by 1e-9)
#                plus a tenth of compare_cloud_stats.py's default floor
# Must-fail control: VelaCFD with the air viscosity raised by 20% must fall
# outside the statistical bands.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/dpm_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SOLVERS=$(cd "$HERE/../solvers" && pwd)
BUILD=$(cd "${1:?usage: dpm_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v DPMFoam >/dev/null || { echo "OpenFOAM is not sourced (DPMFoam not found)"; exit 1; }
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
echo "== OpenFOAM: $(command -v DPMFoam), tutorial: $TUT, work dir: $WORK"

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

base="$WORK/goldschmidt"
rm -rf "$base"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base"/[1-9]* "$base"/0.[0-9]* "$base/constant/polyMesh"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
grep -q "collisionModel pairCollision;" "$base/constant/kinematicCloudProperties" ||
    { echo "the tutorial does not use pairCollision"; exit 1; }
grep -q "ErgunWenYuDrag" "$base/constant/kinematicCloudProperties" ||
    { echo "the tutorial does not use ErgunWenYuDrag"; exit 1; }
edit "$base/system/controlDict" "re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat ascii;', s)"
edit "$base/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 15;', s)"
edit "$base/system/fvSolution" "re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)"
edit "$base/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', s)"
edit "$base/system/fvSolution" "s.replace('solver          GAMG;', 'solver          PCG;').replace('smoother        GaussSeidel;', 'preconditioner  DIC;\n        maxIter         2000;')"

mk() {  # name endTime writeInterval
    rm -rf "${WORK:?}/${1:?}"
    cp -r "$base" "$WORK/$1"
    edit "$WORK/$1/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $2;', s)"
    edit "$WORK/$1/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $3;', s)"
}
mk of_exact 0.002 0.001
mk vela_exact 0.002 0.001
mk of 0.05 0.01
mk of_up 0.05 0.01
mk of_down 0.05 0.01
mk vela 0.05 0.01
mk vela_control 0.05 0.01
edit "$WORK/of_up/constant/kinematicCloudProperties" "re.sub(r'rho0(\s+)2526;', r'rho0\g<1>2526.0000025;', s)"
edit "$WORK/of_down/constant/kinematicCloudProperties" "re.sub(r'rho0(\s+)2526;', r'rho0\g<1>2525.9999975;', s)"
edit "$WORK/vela_control/constant/transportProperties" "re.sub(r'\nnu(\s+)1e-05;', r'\nnu\g<1>1.2e-05;', s)"

# OpenFOAM runs in parallel, then VelaCFD's (two at a time, two threads
# each, so the CPU backend's threads are not oversubscribed).
pids=()
for c in of_exact of of_up of_down; do
    (cd "$WORK/$c" && DPMFoam > log.of 2>&1) &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || { echo "OpenFOAM failed"; tail "$WORK"/of*/log.of; exit 1; }; done
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
"$BUILD/vela" -strict -case "$WORK/vela_exact" > "$WORK/vela_exact/log.vela" 2>&1 ||
    { echo "vela failed"; tail -20 "$WORK/vela_exact/log.vela"; exit 1; }
pids=()
for c in vela vela_control; do
    "$BUILD/vela" -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || { echo "vela failed"; tail -20 "$WORK"/vela*/log.vela; exit 1; }; done
grep Timing "$WORK/vela/log.vela" || true

fail=0
echo "-- exact part: cloud summary of every step to 0.002 s"
python3 "$HERE/compare_cloud_log.py" "$WORK/of_exact/log.of" "$WORK/vela_exact/log.vela" --min-steps 100 || fail=1
echo "-- exact part: every parcel and the carrier at 0.001 s"
python3 "$HERE/compare_cloud.py" "$WORK/of_exact/0.001/lagrangian/kinematicCloud" \
    "$WORK/vela_exact/0.001/lagrangian/kinematicCloud" 1e-9 || fail=1
python3 "$SOLVERS/compare_fields.py" "$WORK/vela_exact/0.001" "$WORK/of_exact/0.001" 1e-9 \
    U.air p alpha.air phi.air || fail=1

echo "-- restart: OpenFOAM and VelaCFD continue VelaCFD's 0.001 s output to 0.002 s"
grep -q "startFrom *latestTime;" "$base/system/controlDict" || { echo "the tutorial does not start from latestTime"; exit 1; }
for c in of_restart vela_restart; do
    rm -rf "${WORK:?}/${c:?}"
    mkdir "$WORK/$c"
    cp -r "$WORK/vela_exact/0" "$WORK/vela_exact/0.001" "$WORK/vela_exact/constant" "$WORK/vela_exact/system" \
        "$WORK/$c/"
done
(cd "$WORK/of_restart" && DPMFoam > log.of 2>&1) || { echo "OpenFOAM restart failed"; tail "$WORK/of_restart/log.of"; exit 1; }
"$BUILD/vela" -strict -case "$WORK/vela_restart" > "$WORK/vela_restart/log.vela" 2>&1 ||
    { echo "vela restart failed"; tail -20 "$WORK/vela_restart/log.vela"; exit 1; }
python3 "$HERE/compare_cloud_log.py" "$WORK/of_restart/log.of" "$WORK/vela_restart/log.vela" --min-steps 50 || fail=1

for t in 0.01 0.02 0.03 0.04 0.05; do
    echo "-- statistical part, t = $t"
    python3 "$HERE/compare_cloud_stats.py" "$WORK/vela/$t/lagrangian/kinematicCloud" \
        "$WORK/of/$t/lagrangian/kinematicCloud" "$WORK/of_up/$t/lagrangian/kinematicCloud" \
        "$WORK/of_down/$t/lagrangian/kinematicCloud" --up z --floor 0.1 || fail=1
done

echo "-- must-fail control (air viscosity 1e-5 -> 1.2e-5)"
detected=0
for t in 0.01 0.02 0.03 0.04 0.05; do
    if ! python3 "$HERE/compare_cloud_stats.py" "$WORK/vela_control/$t/lagrangian/kinematicCloud" \
        "$WORK/of/$t/lagrangian/kinematicCloud" "$WORK/of_up/$t/lagrangian/kinematicCloud" \
        "$WORK/of_down/$t/lagrangian/kinematicCloud" --up z --floor 0.1 > "$WORK/control_$t.txt"; then
        echo "t = $t: outside the bands: $(grep -c OUTSIDE "$WORK/control_$t.txt") statistics"
        detected=1
    fi
done
if [ "$detected" = 1 ]; then
    echo "== control: detected (as it must be)"
else
    echo "== control: the perturbed run PASSED every statistical comparison (the gate cannot detect a change): FAIL"
    fail=1
fi

[ "$fail" = 0 ] && echo "== DPMFoam validation: PASS" || { echo "== DPMFoam validation: FAIL"; exit 1; }

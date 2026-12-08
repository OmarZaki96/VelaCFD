#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of particle collisions (pairCollision): VelaCFD against a
# real OpenFOAM installation on the hopperInitialState tutorial as it is
# (3300 glass beads falling into a 2-D hopper and settling, soft-sphere
# collisions between parcels and with the walls), to 0.25 s.
#
# Granular flow is chaotic: the round-off of summing a parcel's contact
# forces in another order grows until single parcels go their own way.
# The gate therefore has two parts:
#   exact        every parcel (matched by origId) at 0.02 s to 1e-9, and
#                the cloud summary of every step until then to 1e-9
#                (momentum relative to its magnitude, energies relative to
#                the total kinetic energy; compare_cloud_log.py)
#   statistical  at 0.05 ... 0.25 s, bulk statistics (count, mean and
#                spread of positions, height quantiles, mean speed, kinetic
#                energy) within 3x OpenFOAM's own scatter (two more
#                OpenFOAM runs with the particle density changed by 1e-9)
#                plus a small floor; see compare_cloud_stats.py
#   restart      OpenFOAM continues VelaCFD's 0.02 s output (parcels and
#                collision records) and must reproduce VelaCFD's own steps
#                to 0.025 s to 1e-9
# Must-fail control: VelaCFD with the pair friction coefficient changed from
# 0.52 to 0.3 must fall outside the statistical bands.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/collision_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: collision_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v icoUncoupledKinematicParcelFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (icoUncoupledKinematicParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState"
echo "== OpenFOAM: $(command -v icoUncoupledKinematicParcelFoam), tutorial: $TUT, work dir: $WORK"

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

base="$WORK/hopper"
rm -rf "$base"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base"/[1-9]* "$base"/0.[0-9]* "$base/constant/polyMesh"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
grep -q "collisionModel pairCollision;" "$base/constant/kinematicCloudProperties" ||
    { echo "the tutorial does not use pairCollision"; exit 1; }
edit "$base/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 0.25;', s)"
edit "$base/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 0.01;', s)"
edit "$base/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 15;', s)"

mk() {  # name
    rm -rf "$WORK/$1"
    cp -r "$base" "$WORK/$1"
}
mk of
mk of_up
mk of_down
mk vela
mk vela_control
edit "$WORK/of_up/constant/kinematicCloudProperties" "re.sub(r'rho0(\s+)964;', r'rho0\g<1>964.000001;', s)"
edit "$WORK/of_down/constant/kinematicCloudProperties" "re.sub(r'rho0(\s+)964;', r'rho0\g<1>963.999999;', s)"
edit "$WORK/vela_control/constant/kinematicCloudProperties" "re.sub(r'(\n\s+mu\s+)0\.52;', r'\g<1>0.3;', s)"

# OpenFOAM runs and VelaCFD runs, each set in parallel.
pids=()
for c in of of_up of_down; do
    (cd "$WORK/$c" && icoUncoupledKinematicParcelFoam > log.of 2>&1) &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || { echo "OpenFOAM failed"; tail "$WORK"/of*/log.of; exit 1; }; done
pids=()
for c in vela vela_control; do
    "$BUILD/vela" -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || { echo "vela failed"; tail -20 "$WORK"/vela*/log.vela; exit 1; }; done
grep Timing "$WORK/vela/log.vela" || true

fail=0
echo "-- exact part: every parcel at 0.02 s"
python3 "$HERE/compare_cloud.py" "$WORK/of/0.02/lagrangian/kinematicCloud" \
    "$WORK/vela/0.02/lagrangian/kinematicCloud" 1e-9 || fail=1
echo "-- exact part: cloud summary of every step to 0.02 s"
python3 "$HERE/compare_cloud_log.py" "$WORK/of/log.of" "$WORK/vela/log.vela" --to 0.02 --min-steps 400 || fail=1

echo "-- restart: OpenFOAM continues VelaCFD's 0.02 s output (collision records included) to 0.025 s"
rm -rf "$WORK/of_restart"
mkdir "$WORK/of_restart"
cp -r "$WORK/vela/0" "$WORK/vela/0.02" "$WORK/vela/constant" "$WORK/vela/system" "$WORK/of_restart/"
edit "$WORK/of_restart/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
edit "$WORK/of_restart/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 0.025;', s)"
(cd "$WORK/of_restart" && icoUncoupledKinematicParcelFoam > log.of 2>&1) || { echo "OpenFOAM restart failed"; tail "$WORK/of_restart/log.of"; exit 1; }
python3 "$HERE/compare_cloud_log.py" "$WORK/vela/log.vela" "$WORK/of_restart/log.of" --min-steps 100 || fail=1

for t in 0.05 0.1 0.15 0.2 0.25; do
    echo "-- statistical part, t = $t"
    python3 "$HERE/compare_cloud_stats.py" "$WORK/vela/$t/lagrangian/kinematicCloud" \
        "$WORK/of/$t/lagrangian/kinematicCloud" "$WORK/of_up/$t/lagrangian/kinematicCloud" \
        "$WORK/of_down/$t/lagrangian/kinematicCloud" || fail=1
done

echo "-- must-fail control (pair friction 0.52 -> 0.3)"
detected=0
for t in 0.05 0.1 0.15 0.2 0.25; do
    if ! python3 "$HERE/compare_cloud_stats.py" "$WORK/vela_control/$t/lagrangian/kinematicCloud" \
        "$WORK/of/$t/lagrangian/kinematicCloud" "$WORK/of_up/$t/lagrangian/kinematicCloud" \
        "$WORK/of_down/$t/lagrangian/kinematicCloud" > "$WORK/control_$t.txt"; then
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

[ "$fail" = 0 ] && echo "== particle collision validation: PASS" || { echo "== particle collision validation: FAIL"; exit 1; }

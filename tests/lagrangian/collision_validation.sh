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
#                energy) as ensemble means: three VelaCFD runs against seven
#                OpenFOAM runs (the particle density changed by 0, +-1e-9,
#                +-2e-9, +-3e-9), within 4 standard errors of the pooled
#                spread plus a small floor; see compare_cloud_ensemble.py.
#                One run is one sample of a chaotic flow: single VelaCFD
#                runs land anywhere in OpenFOAM's spread, and one of them
#                can sit in its tail.
#   emptying     the hopperEmptying tutorial: OpenFOAM's 0.05 s cloud mapped
#                (mapFields) onto the opened hopper, every parcel after
#                100 steps to 1e-9, with a pair-friction must-fail control
#   restart      OpenFOAM continues VelaCFD's 0.02 s output (parcels and
#                collision records) and must reproduce VelaCFD's own steps
#                to 0.025 s to 1e-9
# Must-fail control: VelaCFD's ensemble with the pair friction coefficient
# changed from 0.52 to 0.3 must fall outside the statistical bands.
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
rho() {  # case density
    edit "$WORK/$1/constant/kinematicCloudProperties" "re.sub(r'rho0(\s+)964;', r'rho0\g<1>$2;', s)"
}
# The ensembles: the reference runs (unchanged density) first.
OF_RUNS=(of of_up of_down of_up2 of_down2 of_up3 of_down3)
VELA_RUNS=(vela vela_up vela_down)
CONTROL_RUNS=(vela_control vela_control_up vela_control_down)
for c in "${OF_RUNS[@]}" "${VELA_RUNS[@]}" "${CONTROL_RUNS[@]}"; do mk "$c"; done
for c in of_up vela_up vela_control_up; do rho "$c" 964.000001; done
for c in of_down vela_down vela_control_down; do rho "$c" 963.999999; done
rho of_up2 964.000002
rho of_down2 963.999998
rho of_up3 964.000003
rho of_down3 963.999997
for c in "${CONTROL_RUNS[@]}"; do
    edit "$WORK/$c/constant/kinematicCloudProperties" "re.sub(r'(\n\s+mu\s+)0\.52;', r'\g<1>0.3;', s)"
done

# Runs four at a time (one core each).
NPAR=${VELA_GATE_JOBS:-4}
run_all() {  # kind case...
    local kind=$1 c pids=() names=()
    shift
    for c in "$@"; do
        if [ "$kind" = of ]; then
            (cd "$WORK/$c" && icoUncoupledKinematicParcelFoam > log.of 2>&1) &
        else
            OMP_NUM_THREADS=1 "$BUILD/vela" -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 &
        fi
        pids+=($!)
        names+=("$c")
        if [ "${#pids[@]}" -ge "$NPAR" ]; then
            wait "${pids[0]}" || { echo "$kind failed: ${names[0]}"; tail -20 "$WORK/${names[0]}"/log.*; exit 1; }
            pids=("${pids[@]:1}")
            names=("${names[@]:1}")
        fi
    done
    local i
    for i in "${!pids[@]}"; do
        wait "${pids[$i]}" || { echo "$kind failed: ${names[$i]}"; tail -20 "$WORK/${names[$i]}"/log.*; exit 1; }
    done
}
run_all of "${OF_RUNS[@]}"
run_all vela "${VELA_RUNS[@]}" "${CONTROL_RUNS[@]}"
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

echo "-- hopperEmptying: OpenFOAM's 0.05 s cloud mapped onto the opened hopper, 0.005 s"
# The second half of the tutorial: mapFields carries the parcels and their
# collision records onto the hopperEmptying mesh (outlet open), then both
# codes run 100 steps (granular chaos breaks 1e-9 agreement by about 200).
EMPTY="$(dirname "$TUT")/hopperEmptying"
rm -rf "$WORK/empty"
cp -r "$EMPTY" "$WORK/empty"
chmod -R u+w "$WORK/empty"
rm -rf "$WORK/empty/0" && cp -r "$WORK/empty/0.orig" "$WORK/empty/0"
edit "$WORK/empty/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 0.005;', s)"
edit "$WORK/empty/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 0.005;', s)"
edit "$WORK/empty/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 15;', s)"
(cd "$WORK/empty" && blockMesh > log.blockMesh 2>&1 && mapFields "$WORK/of" -sourceTime 0.05 > log.mapFields 2>&1) ||
    { echo "hopperEmptying set-up failed"; tail "$WORK/empty"/log.*; exit 1; }
for c in empty_vela empty_control; do rm -rf "${WORK:?}/$c"; cp -r "$WORK/empty" "$WORK/$c"; done
edit "$WORK/empty_control/constant/kinematicCloudProperties" "re.sub(r'(\n\s+mu\s+)0\.52;', r'\g<1>0.3;', s)"
(cd "$WORK/empty" && icoUncoupledKinematicParcelFoam > log.of 2>&1) || { echo "OpenFOAM hopperEmptying failed"; tail "$WORK/empty/log.of"; exit 1; }
for c in empty_vela empty_control; do
    OMP_NUM_THREADS=1 "$BUILD/vela" -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 ||
        { echo "vela $c failed"; tail "$WORK/$c/log.vela"; exit 1; }
done
python3 "$HERE/compare_cloud.py" "$WORK/empty/0.005/lagrangian/kinematicCloud" \
    "$WORK/empty_vela/0.005/lagrangian/kinematicCloud" 1e-9 || fail=1
python3 "$HERE/compare_cloud_log.py" "$WORK/empty/log.of" "$WORK/empty_vela/log.vela" --min-steps 90 || fail=1
if python3 "$HERE/compare_cloud.py" "$WORK/empty/0.005/lagrangian/kinematicCloud" \
    "$WORK/empty_control/0.005/lagrangian/kinematicCloud" 1e-9 > "$WORK/empty_control/compare.txt"; then
    echo "  must-fail control (pair friction 0.3): PASSED the comparison"; fail=1
else
    echo "  must-fail control (pair friction 0.3): detected (as required)"
fi

clouds() {  # time case...
    local t=$1 c
    shift
    for c in "$@"; do echo "$WORK/$c/$t/lagrangian/kinematicCloud"; done
}
ensemble() {  # time vela-case...
    local t=$1
    shift
    # shellcheck disable=SC2046
    python3 "$HERE/compare_cloud_ensemble.py" --factor 4 --vela $(clouds "$t" "$@") --ref $(clouds "$t" "${OF_RUNS[@]}")
}
for t in 0.05 0.1 0.15 0.2 0.25; do
    echo "-- statistical part, t = $t"
    ensemble "$t" "${VELA_RUNS[@]}" || fail=1
done

echo "-- must-fail control (pair friction 0.52 -> 0.3)"
detected=0
for t in 0.05 0.1 0.15 0.2 0.25; do
    if ! ensemble "$t" "${CONTROL_RUNS[@]}" > "$WORK/control_$t.txt"; then
        echo "t = $t: outside the bands: $(grep -c OUTSIDE "$WORK/control_$t.txt") statistics"
        detected=1
    fi
done
if [ "$detected" = 1 ]; then
    echo "== control: detected (as it must be)"
else
    echo "== control: the perturbed runs PASSED every statistical comparison (the gate cannot detect a change): FAIL"
    fail=1
fi

[ "$fail" = 0 ] && echo "== particle collision validation: PASS" || { echo "== particle collision validation: FAIL"; exit 1; }

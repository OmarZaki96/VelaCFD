#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the molecular dynamics solvers: VelaCFD (the `vela`
# command, as mdInitialise, mdFoam and mdEquilibrationFoam) against a real
# OpenFOAM installation.
#
# Cases:
#   mdBox      (tests/lagrangian/mdBox) a 4 x 4 x 3 nm box: a tethered fcc
#              argon solid (restrainedHarmonicSpring) under liquid water with
#              dissolved argon; Lennard-Jones (plain and shifted),
#              Maitland-Smith with doubleSigmoid scaling and written tables,
#              damped Coulomb with shiftedForce, gravity, walls and an
#              outlet patch.
#   nanoNozzle the mdFoam tutorial (110k water molecules), 2 steps.
#
# mdInitialise: OpenFOAM seeds the velocities and orientations from the
# clock, so only the deterministic part is compared exactly (count,
# positions, barycentric coordinates, id, special, tether positions,
# constant/idList); the velocities are checked statistically (mean linear
# kinetic energy of the nanoNozzle water within 2%).
# mdFoam / mdEquilibrationFoam start from OpenFOAM's own initial state. The
# step summaries and the clouds must agree to 1e-9 relative: OpenFOAM builds
# its interaction lists in octree order, so the force sums differ in
# round-off, and molecular dynamics amplifies that (about 1e-12 after 500
# steps, chaotic after a few thousand).
#   md       mdBox, 400 steps, written every 100
#   equil    mdBox with mdEquilibrationFoam (targetTemperature 250), 200 steps
#   restart  mdBox restarted at step 100 by both codes from OpenFOAM's output
#   nozzle   nanoNozzle, 2 steps
#
# Must-fail control: the mdBox run is repeated with the O-O Lennard-Jones
# epsilon changed by 1e-6 relative in the VelaCFD copy, and it must FAIL.
# Determinism: the mdBox run is repeated and must give the same files.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/md_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: md_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v mdFoam >/dev/null || { echo "OpenFOAM is not sourced (mdFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
MD="python3 $HERE/compare_md.py"
RTOL=1e-9
INIT_FIELDS=coordinates,id,special,specialPosition

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/discreteMethods/molecularDynamics/mdFoam/nanoNozzle" ]; then
        TUT=$d/discreteMethods/molecularDynamics/mdFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v mdFoam), tutorials: $TUT, work dir: $WORK"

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
# setKey <controlDict> <key> <value>
setKey() {
    edit "$1" "re.sub(r'\n$2\s+[^;]*;', '\n$2 $3;', s)"
}

runOF() {  # <dir> <app>
    (cd "$1" && "$2" > "log.$2" 2>&1) || { echo "$2 failed in $1"; tail -20 "$1/log.$2"; exit 1; }
}
runVela() {  # <dir> [vela arguments]
    local d=$1
    shift
    "$BUILD/vela" "$@" -strict -case "$d" > "$d/log.vela" 2>&1 || { echo "vela failed in $d"; tail -20 "$d/log.vela"; exit 1; }
}
# copyCase <from> <to> <time dirs...>: constant, system and the given times.
copyCase() {
    local from=$1 to=$2
    shift 2
    rm -rf "$to"
    mkdir -p "$to"
    cp -r "$from/constant" "$from/system" "$to/"
    for t in "$@"; do cp -r "$from/$t" "$to/"; done
}

fail=0
initCheck() {  # <label> <OpenFOAM case> <VelaCFD case>
    echo "-- init: $1"
    $MD cloud "$2/0/lagrangian/moleculeCloud" "$3/0/lagrangian/moleculeCloud" 0 $INIT_FIELDS || fail=1
    $MD idlist "$2/constant/idList" "$3/constant/idList" || fail=1
}
runCheck() {  # <label> <OpenFOAM case> <VelaCFD case>
    echo "-- $1"
    $MD log "$2/log.$(sed -n 's/^application *\([A-Za-z]*\);.*/\1/p' "$2/system/controlDict")" "$3/log.vela" $RTOL || fail=1
    for w in $(cd "$2" && ls -d [0-9]* | grep -v '^0$'); do
        [ -d "$2/$w/lagrangian" ] || continue
        echo "  at $w"
        $MD cloud "$2/$w/lagrangian/moleculeCloud" "$3/$w/lagrangian/moleculeCloud" $RTOL || fail=1
    done
}

# -- mdBox -------------------------------------------------------------------
of="$WORK/box.of"
rm -rf "$of"
cp -r "$HERE/mdBox" "$of"
chmod -R u+w "$of"
setKey "$of/system/controlDict" endTime 4e-13
setKey "$of/system/controlDict" writeInterval 1e-13
(cd "$of" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
init="$WORK/box.init"
rm -rf "$init"
cp -r "$of" "$init"
runOF "$of" mdInitialise
runVela "$init" mdInitialise
initCheck mdBox "$of" "$init"

base="$WORK/box.base"
copyCase "$of" "$base" 0
vela="$WORK/box.vela"
copyCase "$of" "$vela" 0
runOF "$of" mdFoam
runVela "$vela"
runCheck "mdFoam: mdBox, 400 steps" "$of" "$vela"

# -- mdEquilibrationFoam ------------------------------------------------------
for c in of vela; do
    copyCase "$base" "$WORK/equil.$c" 0
    setKey "$WORK/equil.$c/system/controlDict" application mdEquilibrationFoam
    setKey "$WORK/equil.$c/system/controlDict" endTime 2e-13
    setKey "$WORK/equil.$c/system/controlDict" writeInterval 5e-14
done
runOF "$WORK/equil.of" mdEquilibrationFoam
runVela "$WORK/equil.vela"
runCheck "mdEquilibrationFoam: mdBox, 200 steps" "$WORK/equil.of" "$WORK/equil.vela"

# -- restart -----------------------------------------------------------------
for c in of vela; do
    copyCase "$of" "$WORK/restart.$c" 1e-13
    setKey "$WORK/restart.$c/system/controlDict" endTime 2e-13
done
runOF "$WORK/restart.of" mdFoam
runVela "$WORK/restart.vela"
runCheck "restart at 1e-13" "$WORK/restart.of" "$WORK/restart.vela"

# -- determinism ---------------------------------------------------------------
again="$WORK/box.again"
copyCase "$base" "$again" 0
runVela "$again"
echo "-- determinism"
for f in coordinates v pi a; do
    cmp -s "$vela/4e-13/lagrangian/moleculeCloud/$f" "$again/4e-13/lagrangian/moleculeCloud/$f" \
        || { echo "  $f differs between two runs  FAILED"; fail=1; }
done
cmp -s <(grep -Ev '^(Case|Timing|ExecutionTime)' "$vela/log.vela") <(grep -Ev '^(Case|Timing|ExecutionTime)' "$again/log.vela") \
    || { echo "  the logs differ between two runs  FAILED"; fail=1; }

# -- must-fail control -----------------------------------------------------------
ctl="$WORK/box.control"
copyCase "$base" "$ctl" 0
edit "$ctl/system/potentialDict" "s.replace('1.07690722e-21', '1.07690830e-21', 1)"
runVela "$ctl"
echo "-- must-fail control (O-O epsilon changed by 1e-6)"
if $MD cloud "$of/4e-13/lagrangian/moleculeCloud" "$ctl/4e-13/lagrangian/moleculeCloud" $RTOL > "$ctl/compare.log"; then
    echo "  the control matched OpenFOAM: the comparison cannot detect a change  FAILED"
    fail=1
else
    echo "  differs as expected"
fi

# -- nanoNozzle --------------------------------------------------------------------
of="$WORK/nozzle.of"
rm -rf "$of"
cp -r "$TUT/nanoNozzle" "$of"
chmod -R u+w "$of"
rm -rf "$of"/log.* "$of/constant/polyMesh"
setKey "$of/system/controlDict" endTime 2e-15
setKey "$of/system/controlDict" writeInterval 2e-15
setKey "$of/system/controlDict" writePrecision 17
(cd "$of" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
init="$WORK/nozzle.init"
rm -rf "$init"
cp -r "$of" "$init"
runOF "$of" mdInitialise
runVela "$init" mdInitialise
initCheck nanoNozzle "$of" "$init"
echo "-- init: nanoNozzle temperature"
$MD temperature "$of/0/lagrangian/moleculeCloud" "$init/0/lagrangian/moleculeCloud" 2.99072e-26 0.02 || fail=1
vela="$WORK/nozzle.vela"
copyCase "$of" "$vela" 0
runOF "$of" mdFoam
runVela "$vela"
runCheck "mdFoam: nanoNozzle, 2 steps" "$of" "$vela"

if [ "$fail" -ne 0 ]; then
    echo "MD VALIDATION FAILED"
    exit 1
fi
echo "MD VALIDATION PASSED"

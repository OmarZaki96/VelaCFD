#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's waterCooler tutorial
# (multiphase/compressibleInterFoam/laminar/waterCooler): two cases started
# together by `mpirun -app`, one world each. The fluid world
# (compressibleInterFoam: water under air in a 1 x 0.6 box, 300 K) sits on
# the solid world (solidFoam: a 0.2 m steel plate at 400 K underneath). The
# fluid's bottom and the solid's top are mappedWall patches with sampleWorld
# and sampleDatabase true, carrying
# compressible::turbulentTemperatureRadCoupledMixed (kappaMethod fluidThermo
# and solidThermo); both worlds run the syncObjects function object, so each
# side sees what the other kept at the end of the previous time step (its
# own values in the first one). OpenFOAM v1912, which CI installs, has no
# multi-world runs, so the results are compared with what OpenFOAM v2412
# computed for the same case, stored in
# tests/heatTransfer/data/v2412WaterCooler/ref/<world> (time 0.02,
# 17 digits).
#
# The case (data/.../case) is the tutorial after its Allrun.pre (blockMesh,
# setFields), four steps of 0.005 s instead of ten, with tight linear
# solvers (PCG/DIC and PBiCGStab/DILU to 1e-14 in place of GAMG and
# smoothSolver). The flow and the phase fraction must agree within 1e-9
# (they agree to ~1e-12), the fluid temperature within 1e-7 of its largest
# change from 300 K (~3e-9: 2e-10 K, the round-off of the 1e5 Pa pressure
# level reaching the energy) and the solid's, which changes by only 2e-4 K
# in four steps, within 1e-10 of its value (~3e-12).
# Must-fail controls: the solid's conductivity 80.8 instead of 80 (seen by
# the fluid only through the coupling), and no syncObjects in either world
# (nothing exchanged: no heat crosses the wall). Determinism: a second run
# writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
# MPIRUN overrides the launcher (default: mpirun --oversubscribe, plus
# --allow-run-as-root when running as root).
#
# Usage: tests/heatTransfer/v2412_water_cooler_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_water_cooler_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_water_cooler_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412WaterCooler"
FIELDS="$HERE/../solvers/compare_fields.py"
END=0.02
TOL=${VELA_WC_TOL:-1e-9}
TTOL=${VELA_WC_TTOL:-1e-7}
STOL=${VELA_WC_STOL:-1e-10}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
# One host thread per process (the worlds wait for each other).
export OMP_NUM_THREADS=1

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# run dir fluid-cmd solid-cmd: both worlds at once
run() {
    local d=$1
    printf -- '-np 1 %s\n-np 1 %s\n' "$2" "$3" > "$d/app.schema"
    (cd "$d" && timeout 600 $MPIRUN -app "$d/app.schema" > "$d/log.run" 2>&1) ||
        { tail -20 "$d/log.run"; return 1; }
}

runVela() {
    run "$1" "$BUILD/vela -case $1/fluid -world fluid -strict" "$BUILD/vela -case $1/solid -world solid -strict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    run "$c" "compressibleInterFoam -case $c/fluid -world fluid" "solidFoam -case $c/solid -world solid"
    rm -rf "$DATA/ref"
    for w in fluid solid; do
        mkdir -p "$DATA/ref/$w"
        for f in T U p_rgh alpha.water; do
            [ -f "$c/$w/$END/$f" ] && cp "$c/$w/$END/$f" "$DATA/ref/$w/"
        done
    done
    echo "reference written to $DATA/ref"
    exit 0
fi

# compareRun dir: the fields of both worlds against the reference
compareRun() {
    local d=$1 ok=0
    python3 "$FIELDS" "$d/fluid/$END" "$DATA/ref/fluid" "$TOL" U p_rgh alpha.water || ok=1
    python3 "$FIELDS" "$d/fluid/$END" "$DATA/ref/fluid" "$TTOL" T@300 || ok=1
    python3 "$FIELDS" "$d/solid/$END" "$DATA/ref/solid" "$STOL" T || ok=1
    return $ok
}

fail=0
c="$WORK/vela"
fresh "$c"
runVela "$c" || { echo "Vela run failed"; exit 1; }
echo "== waterCooler, time $END"
compareRun "$c" || fail=1

# Determinism: a second run writes the same bytes.
c2="$WORK/vela2"
fresh "$c2"
runVela "$c2" || { echo "second Vela run failed"; exit 1; }
for w in fluid solid; do
    for f in T U p_rgh alpha.water; do
        [ -f "$c/$w/$END/$f" ] || continue
        cmp -s "$c/$w/$END/$f" "$c2/$w/$END/$f" || { echo "determinism: $w/$f differs between runs"; fail=1; }
    done
done

# control label edit-command...: must FAIL against the reference
control() {
    local label=$1 ctl="$WORK/control"
    shift
    fresh "$ctl"
    (cd "$ctl" && "$@")
    if ! runVela "$ctl"; then
        echo "must-fail control ($label): the run failed"
        fail=1
        return
    fi
    if compareRun "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control ($label) fails as required"
    fi
}
control "solid kappa 80.8" sed -i 's/kappa   80;/kappa   80.8;/' solid/constant/thermophysicalProperties
grep -q "kappa   80.8;" "$WORK/control/solid/constant/thermophysicalProperties" ||
    { echo "control edit did not apply"; fail=1; }
noSync() {
    for w in fluid solid; do
        python3 - "$w/system/controlDict" <<'EOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"functions\s*\{.*\}\s*", "", s, flags=re.S)
open(p, "w").write(s)
EOF
    done
}
control "no syncObjects" noSync

if [ $fail = 0 ]; then echo "v2412 waterCooler validation PASSED"; else echo "v2412 waterCooler validation FAILED"; fi
exit $fail

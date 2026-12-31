#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# fieldAverage across a restart, in the v1912 and v2412 forms, against
# OpenFOAM v1912's restarted run (v2412 gives the same values and the same
# state file). Case: the icoFoam cavity, tight solvers, 4 steps of 5 ms;
# U averaged on time and p on iterations, both with prime2Mean. The run
# stops at 0.01 and restarts from there. OpenFOAM keeps each field's
# totalIter and totalTime in uniform/functionObjects/functionObjectProperties
# (average1 { U { totalIter 2; totalTime 0.01; } ... }) and reads the means
# back, so the restarted averages continue the first run's.
# The reference fields of OpenFOAM's restarted run and its state entry are
# stored in tests/functionObjects/data/fieldAverageRestart.
# Tolerance 1e-12 (Vela matches to 4e-16). Must-fail control: the same
# restart with restartOnRestart yes (averaging starts again) must FAIL.
#
# Usage: tests/functionObjects/field_average_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "field_average_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: field_average_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/fieldAverageRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
STORE="UMean pMean UPrime2Mean pPrime2Mean U p"
TOL=1e-12
export OMP_NUM_THREADS=1 VELA_NATURAL_DIC=1

refDir=$WORK/ref
rm -rf "${refDir:?}"
mkdir -p "$refDir"
for f in $STORE; do gunzip -c "$REF/$f.gz" > "$refDir/$f"; done

# run <dir> <version> [restartOnRestart]: 0.01, then restart to 0.02.
run() {
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$REF/case.tar.gz" -C "$1"
    [ "$2" = v1912 ] || find "$1" -type f -exec sed -i "s/Version:  v1912/Version:  $2/" {} +
    [ -z "${3:-}" ] || sed -i 's/fields ( U {/restartOnRestart yes; fields ( U {/' "$1/system/controlDict"
    sed -i 's/^endTime .*/endTime 0.01;/' "$1/system/controlDict"
    (cd "$1" && "$VELA" -strict > log.vela1 2>&1) || { echo "vela failed ($1, first run)"; tail -20 "$1/log.vela1"; exit 1; }
    sed -i 's/^endTime .*/endTime 0.02;/; s/^startFrom .*/startFrom latestTime;/' "$1/system/controlDict"
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { echo "vela failed ($1, restart)"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
for v in v1912 v2412; do
    echo "== $v"
    run "$WORK/$v" "$v"
    if diff <(sed -n '/^average1/,/^}/p' "$WORK/$v/0.01/uniform/functionObjects/functionObjectProperties") \
        "$REF/functionObjectProperties.average1"; then
        echo "PASS $v state entry"
    else
        echo "FAIL $v state entry"
        fail=1
    fi
    if python3 "$FIELDS" "$WORK/$v/0.02" "$refDir" "$TOL" $STORE; then echo "PASS $v restart"; else
        echo "FAIL $v restart"
        fail=1
    fi
done
ctl=$WORK/restartOnRestart
run "$ctl" v1912 restartOnRestart
if python3 "$FIELDS" "$ctl/0.02" "$refDir" "$TOL" $STORE > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: restartOnRestart yes matches the continued averages"
    fail=1
else
    echo "PASS must-fail control (restartOnRestart yes)"
fi
exit $fail

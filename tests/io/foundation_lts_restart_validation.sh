#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 and 14 multicomponentFluid with local time
# stepping, restarted from a burning flame: the first local time step of a
# restart has no heat-release time scale. OpenFOAM 13 and 14 take Qdot from
# the reaction rates, which are zero until the first reaction solve, and do
# not read the Qdot written in the start time (v1912 to v2606 read it).
# The case: counterFlowFlame2DLTS on a 25 x 10 mesh, run by OpenFOAM to
# iteration 150 (the flame burns, 2088 K), restarted for one iteration with
# tight solver tolerances and the tutorial's Qdot function object, against OpenFOAM 13's and 14's own iteration 151
# (data/foundationLtsRestart.tar.gz). VelaCFD had used the stored Qdot:
# rDeltaT 9x and U 0.3 off.
# The OpenFOAM 14 run has constant/chemistryProperties only as
# chemistryProperties.orig, which OpenFOAM 13/14 read when the file itself is
# missing (as SandiaD_LTS ships it; Vela refused the reactions before).
# Must-fail control: maxCo 0.9 against the maxCo 1 results.
#
# Usage: tests/io/foundation_lts_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_lts_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_lts_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)/ltsRestart
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_LTS_RESTART_TOL:-1e-7}
NAMES="T U CH4 O2 H2O p rDeltaT"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
rm -rf "${WORK:?}"
mkdir -p "$WORK/data"
tar -xzf "$HERE/data/foundationLtsRestart.tar.gz" -C "$WORK/data"

run() {  # name version [edit]
    local c=$WORK/$1
    rm -rf "${c:?}"
    cp -r "$WORK/data/of$2/case" "$c"
    # The tutorial's function objects: Qdot (written each step).
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object functions; }\n#includeFunc Qdot\n' \
        > "$c/system/functions"
    [ -z "${3:-}" ] || sed -i "$3" "$c/system/fvSolution"
    [ "$2" != 14 ] || mv "$c/constant/chemistryProperties" "$c/constant/chemistryProperties.orig"
    (cd "$c" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} "$BUILD/vela" > log.vela 2>&1 < /dev/null) ||
        { tail -20 "$c/log.vela"; echo "FAIL: $1: VelaCFD did not run"; exit 1; }
}

fail=0
for v in 13 14; do
    run of$v $v
    if python3 "$FIELDS" "$WORK/of$v/151" "$WORK/data/of$v/ref" "$TOL" $NAMES; then
        echo "PASS: OpenFOAM $v restart"
    else
        echo "FAIL: OpenFOAM $v restart"; fail=1
    fi
done

run control 13 's/maxCo *1;/maxCo 0.9;/'
if python3 "$FIELDS" "$WORK/control/151" "$WORK/data/of13/ref" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    echo "FAIL: control (maxCo 0.9) matched the maxCo 1 results"; fail=1
else
    echo "PASS: control (maxCo 0.9) differs"
fi

[ "$fail" = 0 ] || { echo "== foundation LTS restart validation: FAIL"; exit 1; }
echo "== foundation LTS restart validation: PASS"

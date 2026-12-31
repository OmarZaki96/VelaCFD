#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the limitVelocity fvOption in rhoSimpleFoam against
# stored OpenFOAM v2412 results.
# OpenFOAM limits the selected cells and the boundary values of patches that
# do not fix U (v2412: whatever the selection), then corrects U's boundary
# conditions (v1912 always, v2412 when something was limited), so
# inletOutlet and flowRateInletVelocity faces follow the limited cells.
# VelaCFD left the limited face values in place, and the energy and
# turbulence equations saw them (T 0.2 of its range off after 3 steps).
#
# The case (data/v2412LimitVelocity/case) is the v2412 squareBend tutorial
# on a coarse mesh (1488 cells), tight solvers, limitVelocity max 0.02 on
# all cells, 3 iterations. U, T, p, k and epsilon within 1e-9 of their
# largest magnitude (T above 300 K). The log reports v2412's counts.
# Must-fail control: max 0.021.
# Determinism: a second run writes identical bytes.
#
# Usage: tests/compressible/v2412_limit_velocity_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_limit_velocity_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_limit_velocity_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412LimitVelocity"
FIELDS="$HERE/../solvers/compare_fields.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

rm -rf "${WORK:?}/ref"
mkdir -p "$WORK/ref"
for f in U T p k epsilon; do gunzip -c "$DATA/ref/$f.gz" > "$WORK/ref/$f"; done

fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}
run() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}
compare() {
    python3 "$FIELDS" "$1/3" "$WORK/ref" 1e-9 U T@300 p k epsilon
}

fail=0
echo "== limitVelocity in rhoSimpleFoam against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
run "$c"
compare "$c" || { echo "FAILED"; fail=1; }
want="limitVelocity limU Limited 1488 (100%) of cells, with max limit 0.02"
if grep -qF "$want" "$c/log.vela"; then
    echo "  log: v2412's counts"
else
    echo "  log line missing: $want  FAILED"
    grep "Limited" "$c/log.vela" | tail -2
    fail=1
fi

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d"
same=1
for f in U T p k epsilon; do cmp -s "$c/3/$f" "$d/3/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

echo "== must-fail control"
ctl="$WORK/control"
fresh "$ctl"
sed -i 's/max 0.02;/max 0.021;/' "$ctl/system/fvOptions"
grep -q "max 0.021;" "$ctl/system/fvOptions" || { echo "must-fail control: the edit changed nothing"; fail=1; }
run "$ctl"
if compare "$ctl" > "$WORK/control.log" 2>&1; then
    cat "$WORK/control.log"
    echo "must-fail control (max 0.021) PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (max 0.021): fails as required"
fi

if [ $fail = 0 ]; then
    echo "== v2412 limitVelocity validation: PASS"
else
    echo "== v2412 limitVelocity validation: FAIL"
    exit 1
fi

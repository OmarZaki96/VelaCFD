#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the solarLoad sun tracking of OpenFOAM v2412 in a run
# that starts on the second day (t = 86400 s), against stored v2412 results.
#
# The case (data/v2412SolarTracking/case) is the simpleCarSolarPanel
# tutorial's block mesh without the car: opaque walls, a transparent roof,
# buoyantPimpleFoam, two steps of 1 s, sunDirTracking with an update every
# second, the sun's clock starting at 10 h. It checks two rules:
# - v2412's solar calculator wraps the elapsed time into one day (local time
#   startTime + fmod(t/3600, 24)). v1912 adds the elapsed hours as they
#   are, so at t = 86400 s its clock reads 34 h, the hour angle is positive
#   and the sun stands on the afternoon side.
# - OpenFOAM places the sun when the model is built, at the start time, and
#   moves it at every update past a multiple of the interval, the first
#   step included. Vela placed it at t = 0 for the first step.
# The walls' qr and direct sunlight (qprimaryRad_0/1) at both steps must
# agree within 1e-9 of their largest magnitude, T and U within 1e-7.
# Must-fail controls: the sun's clock at 34 h (the v1912 rule), an update
# interval of 86402 s (the sun stays where it was built for the first step),
# and band 1 absorptivity 0.71 instead of 0.7.
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results.
#
# Usage: tests/heatTransfer/v2412_solar_tracking_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_solar_tracking_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_solar_tracking_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412SolarTracking"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/../solvers/compare_patches.py"
TIMES="86401 86402"
END=86402
QFIELDS="qr qprimaryRad_0 qprimaryRad_1"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && buoyantPimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    for t in $TIMES; do
        mkdir -p "$DATA/ref/$t"
        for f in $QFIELDS; do gzip -9c "$c/$t/$f" > "$DATA/ref/$t/$f.gz"; done
    done
    for f in T U p_rgh; do gzip -9c "$c/$END/$f" > "$DATA/ref/$END/$f.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi

rm -rf "${WORK:?}/ref"
for t in $TIMES; do
    mkdir -p "$WORK/ref/$t"
    for f in $QFIELDS; do gunzip -c "$DATA/ref/$t/$f.gz" > "$WORK/ref/$t/$f"; done
done
for f in T U p_rgh; do gunzip -c "$DATA/ref/$END/$f.gz" > "$WORK/ref/$END/$f"; done

run() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compare() {
    local ok=0 t
    for t in $TIMES; do
        echo "  t = $t"
        python3 "$PATCHES" "$1/$t" "$WORK/ref/$t" 1e-9 $QFIELDS || ok=1
    done
    python3 "$FIELDS" "$1/$END" "$WORK/ref/$END" 1e-7 T@300 U || ok=1
    return $ok
}

fail=0
echo "== v2412 solarLoad sun tracking from t = 86400 s, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
run "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d"
same=1
for t in $TIMES; do for f in $QFIELDS; do cmp -s "$c/$t/$f" "$d/$t/$f" || same=0; done; done
for f in T U p_rgh; do cmp -s "$c/$END/$f" "$d/$END/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label sed-expression file
control() {
    local ctl="$WORK/control"
    fresh "$ctl"
    cp "$ctl/$3" "$WORK/control.before"
    sed -i "$2" "$ctl/$3"
    if cmp -s "$ctl/$3" "$WORK/control.before"; then
        echo "must-fail control ($1): the edit changed nothing in $3"
        fail=1
        return
    fi
    run "$ctl" || { echo "must-fail control ($1): the run failed"; fail=1; return; }
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($1) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($1): fails as required"
    fi
}
echo "== must-fail controls"
control "sun clock at 34 h" 's/startTime               10;/startTime               34;/' constant/radiationProperties
control "no update at the first step" 's/sunTrackingUpdateInterval 1;/sunTrackingUpdateInterval 86402;/' constant/radiationProperties
control "absorptivity 0.71" '/".\*"/,/}/ s/absorptivity (0.3 0.7)/absorptivity (0.3 0.71)/' constant/boundaryRadiationProperties

if [ $fail = 0 ]; then
    echo "== v2412 solarLoad sun tracking validation: PASS"
else
    echo "== v2412 solarLoad sun tracking validation: FAIL"
    exit 1
fi

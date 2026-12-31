#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a v2412 chtMultiRegionFoam restart of a region case
# with a directionalPressureGradientExplicitSource, against stored OpenFOAM
# v2412 results.
#
# The fvOption writes its pressure gradient to
# <time>/<region>/uniform/<name>Properties but reads it back, at start-up,
# from <time>/uniform/<name>Properties (the time path, without the region),
# in every release. So a region case restarts from a zero gradient (its
# log says "Initial pressure gradient = 4{(0 0 0)}"). VelaCFD read the file
# it wrote and restarted from the saved gradient: cabin U 66% off after
# three steps.
#
# The case (data/v2412GradientSourceRestart/case.tar.gz) is the v2412Humidity
# box (a 10 x 3 cell windshield under a 10 x 9 cell cabin, humid air blown
# from the left) with the windshieldCondensation tutorial's airDeflection
# source on 4 cells across x = 0.05 (DarcyForchheimer, D 5e5, flowDir
# (1 0.2 0)), run by OpenFOAM v2412 to t = 0.05 (steps of 0.01 s). Three
# steps to t = 0.08. U, T, H2O and nut of the cabin and T of the windshield
# must agree within 1e-7 of their largest magnitude (they agree to 2e-8).
# Must-fail control: the saved gradient copied to 0.05/uniform, where
# OpenFOAM would read it.
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results.
#
# Usage: tests/heatTransfer/v2412_gradient_source_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_gradient_source_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_gradient_source_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412GradientSourceRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
END=0.08
FLUID="T U H2O nut"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

fresh() {
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar xzf "$DATA/case.tar.gz" -C "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref/cabin" "$DATA/ref/windshield"
    for f in $FLUID; do gzip -9nc "$c/$END/cabin/$f" > "$DATA/ref/cabin/$f.gz"; done
    gzip -9nc "$c/$END/windshield/T" > "$DATA/ref/windshield/T.gz"
    echo "reference written to $DATA/ref"
    exit 0
fi

rm -rf "${WORK:?}/ref"
for r in cabin windshield; do
    mkdir -p "$WORK/ref/$r"
    for g in "$DATA/ref/$r"/*.gz; do gunzip -c "$g" > "$WORK/ref/$r/$(basename "$g" .gz)"; done
done

run() {
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compare() {
    local ok=0
    echo "  cabin:"
    python3 "$FIELDS" "$1/$END/cabin" "$WORK/ref/cabin" 1e-7 T U H2O nut || ok=1
    echo "  windshield:"
    python3 "$FIELDS" "$1/$END/windshield" "$WORK/ref/windshield" 1e-7 T || ok=1
    return $ok
}

fail=0
echo "== v2412 restart with a pressure-gradient source in a region, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
run "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d"
same=1
for f in $FLUID; do cmp -s "$c/$END/cabin/$f" "$d/$END/cabin/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

echo "== must-fail control"
ctl="$WORK/control"
fresh "$ctl"
cp "$ctl/0.05/cabin/uniform/airDeflectionProperties" "$ctl/0.05/uniform/"
if ! run "$ctl"; then
    echo "must-fail control: the run failed"
    fail=1
elif compare "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (saved gradient where OpenFOAM reads it): fails as required"
fi

if [ $fail = 0 ]; then
    echo "== v2412 gradient-source restart validation: PASS"
else
    echo "== v2412 gradient-source restart validation: FAIL"
    exit 1
fi

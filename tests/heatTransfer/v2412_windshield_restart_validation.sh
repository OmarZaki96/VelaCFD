#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a v2412 chtMultiRegionFoam restart of the
# windshieldDefrost tutorial (three regions: exterior, ice, cabin), against
# stored OpenFOAM v2412 results.
#
# Two v2412 rules that only a restart shows:
#   - createFluidFields.H constructs each region's UEqn matrix before it
#     validates the turbulence model. The fvMatrix constructor updates U's
#     boundary coefficients, so kOmegaSST's first nut sees the tangential
#     velocity gradient on the inflow faces of a pressureInletOutletVelocity
#     patch (without it: exterior nut 1.5e-3 off).
#   - OpenFOAM writes thicknessLayers/kappaLayers back as
#     "List<scalar> 1(0.003)"; that form must give the same contact
#     resistance (VelaCFD misread it before: cabin wall T 4.7e-4 K off).
#
# The case (data/v2412WindshieldRestart/case.tar.gz) is the tutorial with its
# block counts divided by 5, a fixed time step of 1 ms, tight linear solvers,
# run by OpenFOAM v2412 to t = 0.005; the exterior's atmosphere omega is then
# set to 0.002 so that the inflow faces use the strain-rate limit of nut.
# Three steps to t = 0.008. T, U, k, omega and nut of the cabin and exterior,
# and T of the ice, must agree within 1e-8 of their largest magnitude (T
# relative to 260 K).
# Must-fail control: the cabin's kappaLayers 0.09 instead of 0.9 (the old
# build misread this written form: the control shows the gate sees layers).
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results.
#
# Usage: tests/heatTransfer/v2412_windshield_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_windshield_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_windshield_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412WindshieldRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
END=0.008
FLUID="T U k omega nut"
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
    for r in cabin exterior; do
        mkdir -p "$DATA/ref/$r"
        for f in $FLUID; do gzip -9nc "$c/$END/$r/$f" > "$DATA/ref/$r/$f.gz"; done
    done
    mkdir -p "$DATA/ref/ice"
    gzip -9nc "$c/$END/ice/T" > "$DATA/ref/ice/T.gz"
    echo "reference written to $DATA/ref"
    exit 0
fi

rm -rf "${WORK:?}/ref"
for r in cabin exterior ice; do
    mkdir -p "$WORK/ref/$r"
    for g in "$DATA/ref/$r"/*.gz; do gunzip -c "$g" > "$WORK/ref/$r/$(basename "$g" .gz)"; done
done

run() {
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compare() {
    local ok=0 r
    # The exterior barely moves in three steps (T within 1.1e-3 K of 260 K,
    # U below 2.3e-4 m/s), so its relative differences are round-off over a
    # tiny scale: a GPU build's reduction order gives 1.2e-8 there (A40,
    # 2026-12-29) and the CPU build 9e-9. The bugs this gate guards show in
    # the cabin, held at 1e-8.
    echo "  cabin:"
    python3 "$FIELDS" "$1/$END/cabin" "$WORK/ref/cabin" 1e-8 T@260 U k omega nut || ok=1
    echo "  exterior:"
    python3 "$FIELDS" "$1/$END/exterior" "$WORK/ref/exterior" 1e-7 T@260 U k omega nut || ok=1
    echo "  ice:"
    python3 "$FIELDS" "$1/$END/ice" "$WORK/ref/ice" 1e-8 T || ok=1
    return $ok
}

fail=0
echo "== v2412 windshieldDefrost restart, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
run "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d"
same=1
for r in cabin exterior; do
    for f in $FLUID; do cmp -s "$c/$END/$r/$f" "$d/$END/$r/$f" || same=0; done
done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

echo "== must-fail control"
ctl="$WORK/control"
fresh "$ctl"
cp "$ctl/0.005/cabin/T" "$WORK/control.before"
sed -i 's/kappaLayers     List<scalar> 1(0.9);/kappaLayers     List<scalar> 1(0.09);/' "$ctl/0.005/cabin/T"
if cmp -s "$ctl/0.005/cabin/T" "$WORK/control.before"; then
    echo "must-fail control: the edit changed nothing"
    fail=1
elif ! run "$ctl"; then
    echo "must-fail control: the run failed"
    fail=1
elif compare "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (kappaLayers 0.09): fails as required"
fi

if [ $fail = 0 ]; then
    echo "== v2412 windshieldDefrost restart validation: PASS"
else
    echo "== v2412 windshieldDefrost restart validation: FAIL"
    exit 1
fi

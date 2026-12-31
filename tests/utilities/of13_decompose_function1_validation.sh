#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
# OpenFOAM 13's decomposePar forms of the aeratedStirredTankMRF patch
# conditions (case from make_of13_decompose_function1_case.py), against what
# OpenFOAM 13 wrote for the same case, stored gzipped in
# tests/utilities/data/of13DecomposeFunction1:
#   - flowRateInletVelocity with a scale Function1: scale (a linearRamp:
#     start, duration), xScale (constant 1 when not given) and value (a
#     constant whose unit [m^3/min] is converted to SI), each in its
#     dictionary form, keywords padded at every depth
#   - rotatingWallVelocity: omega (in rpm, from an #include) as a constant
#     Function1 in rad/s, dictionary form
#   - MRFslip and MRFnoSlip: value as read, zero without one
#   - prghPressure: p, value, then rho (always)
#   - omegaWallFunction: generic (OpenFOAM 13's decomposePar links no
#     momentum transport library and the case loads none), written as read
# The processor U, U.b, p_rgh and omega files (after the banner) must be
# identical. Must-fail controls: the flow rate 1.12 -> 1.13 m^3/min, and
# omega 500 -> 505 rpm, must FAIL.
# Usage: tests/utilities/of13_decompose_function1_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of13_decompose_function1_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_decompose_function1_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13DecomposeFunction1"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

run() {  # run <name> [flow rate] [rpm]
    local c="$WORK/$1"
    rm -rf "${c:?}"
    python3 "$HERE/make_of13_decompose_function1_case.py" "$c" ${2:-1.12} ${3:-500}
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) ||
        { echo "  vela failed ($1)"; tail -3 "$c/log.decomposePar"; return 2; }
}
same() {  # same <name>: 0 when every processor field file matches the reference
    local k f
    for k in 0 1; do
        for f in U U.b p_rgh omega; do
            cmp -s <(gzip -dc "$REF/processor$k/$f.gz" | sed -n '/^FoamFile/,$p') \
                <(sed -n '/^FoamFile/,$p' "$WORK/$1/processor$k/0/$f") || { echo "  differs: processor$k/0/$f"; return 1; }
        done
    done
}

fail=0
if run case && same case; then echo "ok   decomposed OpenFOAM 13 field forms"; else
    echo "FAIL decomposed OpenFOAM 13 field forms"
    diff <(gzip -dc "$REF/processor0/U.gz" | sed -n '/^FoamFile/,$p') <(sed -n '/^FoamFile/,$p' "$WORK/case/processor0/0/U") | head -20 || true
    fail=1
fi
for ctl in "flow 1.13 500" "rpm 1.12 505"; do
    set -- $ctl
    if run "control_$1" "$2" "$3" && same "control_$1"; then echo "FAIL control $1 ($2 m^3/min, $3 rpm) still matches"; fail=1; else
        echo "ok   control $1 ($2 m^3/min, $3 rpm) differs (must-fail)"
    fi
done
exit $fail

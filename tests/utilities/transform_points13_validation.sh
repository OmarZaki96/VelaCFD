#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela transformPoints "<transformations>"` on an OpenFOAM 13 (Foundation)
# case against the log and points OpenFOAM 13's transformPoints wrote,
# stored gzipped in tests/utilities/data/transformPoints13 (CI has no
# OpenFOAM 13). The case is the "zones" block mesh of
# make_create_patch13_cases.py (made with vela blockMesh, gated by
# blockMesh13); the transformations: an anisotropic scale with a zero
# factor, translate/Rx/translate, Ra about a skew axis then scale, Rz.
#
# The points from their FoamFile line on and the log from "Create time" on
# (the case path replaced by CASE) must be identical. Must-fail control:
# Rz=-45.0001 against the Rz=-45 reference must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/transform_points13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "transform_points13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: transform_points13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/transformPoints13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

SPECS=("scale=(1 0 1)" "translate=(1.2 0 0), Rx=90, translate=(-1.2 0 0)" "Ra=(0 0.6 0.8) 33, scale=(2 1 0.5)" "Rz=-45")
rm -rf "$WORK/gen"
python3 "$HERE/make_create_patch13_cases.py" "$WORK/gen"

body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p' | sed "s|$1|CASE|g"; }
CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
run() {  # case dir, transformations
    rm -rf "$1"
    cp -r "$WORK/gen/zones" "$1"
    (cd "$1" && "${CMD[@]}" blockMesh > log.blockMesh 2>&1 && "${CMD[@]}" transformPoints "$2" > log.transformPoints 2>&1)
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v transformPoints >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for k in "${!SPECS[@]}"; do
        d="$WORK/case$k"
        run "$d" "${SPECS[$k]}" || { echo "OpenFOAM failed for ${SPECS[$k]}"; exit 1; }
        logBody "$d" < "$d/log.transformPoints" | gzip -9n > "$REF/log$k.gz"
        body < "$d/constant/polyMesh/points" | gzip -9n > "$REF/points$k.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference index, case dir
    cmp -s <(gunzip -c "$REF/points$1.gz") <(body < "$2/constant/polyMesh/points") &&
        cmp -s <(gunzip -c "$REF/log$1.gz") <(logBody "$2" < "$2/log.transformPoints")
}

fail=0
for k in "${!SPECS[@]}"; do
    d="$WORK/case$k"
    if run "$d" "${SPECS[$k]}" && compare "$k" "$d"; then
        echo "PASS ${SPECS[$k]}"
    else
        echo "FAIL ${SPECS[$k]}"; tail -5 "$d/log.transformPoints" || true; fail=1
    fi
done

if run "$WORK/control" "Rz=-45.0001" && compare 3 "$WORK/control"; then
    echo "control (Rz=-45.0001) unexpectedly PASSED"; fail=1
else
    echo "control (Rz=-45.0001) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "transformPoints13 validation PASSED"; else echo "transformPoints13 validation FAILED"; exit 1; fi

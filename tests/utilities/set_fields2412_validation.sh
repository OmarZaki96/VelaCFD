#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela setFields` on an OpenFOAM v2412 case against the log and fields
# v2412's setFields wrote, stored in tests/utilities/data/setFields2412 (CI
# has no v2412). The case (make_set_fields2412_case.py, meshed by `vela
# blockMesh`) has a non-conformal cyclicAMI couple: the log carries the AMI
# creation lines and the couple's values are interpolated; a generic patch
# field (alphaContactAngle), fixedFluxPressure, totalPressure, an #include'd
# top-level entry and a face source that catches internal faces (v2412's
# warning) are written or logged as v2412 does. The log must match from
# "Create time" on and the fields byte for byte below their banner.
# Must-fail control: a wider sphere of cells must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/set_fields2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "set_fields2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: set_fields2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REFS="$HERE/data/setFields2412"
MAKE="$HERE/make_set_fields2412_case.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="alpha.water p_rgh U T"

# Makes case <dir> (with `control`: the wider sphere), meshes it with VelaCFD's
# blockMesh, runs setFields (OpenFOAM's or VelaCFD's) and keeps the log from
# "Create time" on and the fields below their banner in <dir>.out/.
run() {  # command dir [control]
    local d=$2 f
    rm -rf "$d" "$d.out"
    python3 "$MAKE" "$d" ${3:-}
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    (cd "$d" && $1 > log.run 2>&1) || true
    mkdir -p "$d.out"
    sed -n '/^Create time/,$p' "$d/log.run" > "$d.out/log"
    for f in $FIELDS; do
        [ -f "$d/0/$f" ] && sed -n '/^FoamFile/,$p' "$d/0/$f" > "$d.out/$f"
    done
    return 0
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v setFields > /dev/null || { echo "MAKE_REFERENCE=1 needs OpenFOAM v2412 sourced"; exit 1; }
    run setFields "$WORK/of"
    rm -rf "$REFS"
    cp -r "$WORK/of.out" "$REFS"
    echo "reference written to $REFS"
    exit 0
fi

fail=0
run "$BUILD/vela setFields" "$WORK/vela"
if diff -r "$REFS" "$WORK/vela.out" > "$WORK/vela.diff"; then
    echo "setFields2412: ok"
else
    echo "setFields2412: FAIL"
    head -30 "$WORK/vela.diff"
    fail=1
fi

run "$BUILD/vela setFields" "$WORK/control" control
if diff -r -q "$REFS" "$WORK/control.out" > /dev/null; then
    echo "setFields2412 control: matched although the sphere differs (FAIL)"
    fail=1
else
    echo "setFields2412 control: differs as it must"
fi
exit $fail

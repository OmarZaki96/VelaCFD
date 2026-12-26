#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela checkMesh -writeAllFields -writeAllSurfaceFields` on OpenFOAM v2606
# cases against the fields v2606 wrote, stored in
# tests/utilities/data/checkMesh2606 (CI has no v2606). The cases are the
# "zones" and "plane" cases of make_check_mesh2412_cases.py with a v2606
# banner. v2606 writes face_<field> surface fields beside nonOrthoAngle,
# faceWeight, skewness, cellVolumeRatio and minPyrVolume, takes the larger
# value on patch faces for faceWeight and each patch face's own pyramid for
# minPyrVolume. Every field file must be identical from its FoamFile line
# on, the log from "Writing fields with mesh quality parameters" on.
# Must-fail control: "zones" with one corner moved (z 0.6 -> 0.61) must FAIL.
# MAKE_REFERENCE=1 with v2606 sourced rewrites the reference.
#
# Usage: tests/utilities/check_mesh2606_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "check_mesh2606_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: check_mesh2606_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/checkMesh2606"
MAKE="$HERE/make_check_mesh2412_cases.py"
CASES="zones plane"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

rm -rf "$WORK/cases" "$WORK/control"
python3 "$MAKE" "$WORK/cases"
python3 "$MAKE" "$WORK/control" control
for f in "$WORK"/cases/*/system/controlDict "$WORK"/control/*/system/controlDict; do
    sed -i 's/Version:  v2412 /Version:  v2606 /' "$f"
done

run() {  # case dir -> fields in <dir>/constant, log.check
    (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    [ "$(basename "$1")" = zones ] && python3 "$MAKE" "$1" zones
    (cd "$1" && "${V[@]}" checkMesh -constant -writeAllFields -writeAllSurfaceFields > log.check 2>&1)
}
fields() { (cd "$1/constant" && ls | grep -v '^polyMesh$' | sort); }
body() { case $1 in *.gz) gunzip -c "$1" ;; *) cat "$1" ;; esac | sed -n '/^FoamFile/,$p'; }
logOf() { sed -n '/^Writing fields with mesh quality parameters/,$p' | grep -v '^End$\|^ExecutionTime' | sed '/^$/d'; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v checkMesh >/dev/null || { echo "OpenFOAM v2606 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        run "$WORK/cases/$c" || { echo "OpenFOAM failed for $c"; exit 1; }
        mkdir -p "$REF/$c"
        for f in $(fields "$WORK/cases/$c"); do body "$WORK/cases/$c/constant/$f" > "$REF/$c/${f%.gz}"; done
        logOf < "$WORK/cases/$c/log.check" > "$REF/$c/log"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir
    local r=0 f
    [ "$(cd "$REF/$1" && ls | grep -v '^log$' | sort)" = "$(fields "$2" | sed 's/\.gz$//')" ] ||
        { echo "  field list differs"; r=1; }
    for f in $(cd "$REF/$1" && ls | grep -v '^log$'); do
        local g="$2/constant/$f"
        [ -f "$g" ] || g="$g.gz"
        [ -f "$g" ] && cmp -s "$REF/$1/$f" <(body "$g") || { echo "  $f differs"; r=1; }
    done
    cmp -s "$REF/$1/log" <(logOf < "$2/log.check") || { echo "  log differs"; r=1; }
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -n 5 "$WORK/cases/$c/log.check"; fail=1
    fi
done
if run "$WORK/control/zones" && compare zones "$WORK/control/zones" > /dev/null; then
    echo "control unexpectedly PASSED"; fail=1
else
    echo "control FAILED as expected"
fi

if [ $fail = 0 ]; then echo "checkMesh2606 validation PASSED"; else echo "checkMesh2606 validation FAILED"; exit 1; fi

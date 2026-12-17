#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela setFields` on OpenFOAM 13 (Foundation) cases against the log and
# fields OpenFOAM 13's setFields wrote for the same synthetic cases, stored
# gzipped in tests/utilities/data/setFields13 (CI has no OpenFOAM 13). The
# cases come from make_set_fields13_cases.py: defaultValues, then zones of
# zone generators (box, sphere, cylinder, select outside; face zones from
# a box through internal faces and from a patch), a missing field, and
# InfoSwitches/writeOptionalEntries. Each case's mesh is made with
# blockMesh first (vela blockMesh, itself gated by blockMesh13).
#
# Fields T and U from their FoamFile line on and the setFields log from
# "Create time" on must be identical. Must-fail control: the "cells" box
# made wider must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/set_fields13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "set_fields13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: set_fields13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/setFields13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="cells faces optional"
rm -rf "$WORK/cases"
python3 "$HERE/make_set_fields13_cases.py" "$WORK/cases"

body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }

CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
run() {  # case dir: blockMesh, then setFields
    (cd "$1" && "${CMD[@]}" blockMesh > log.blockMesh 2>&1 && "${CMD[@]}" setFields > log.setFields 2>&1)
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v setFields >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
        mkdir -p "$REF/$c"
        run "$d" || { echo "OpenFOAM failed for $c"; exit 1; }
        logBody < "$d/log.setFields" | gzip -9n > "$REF/$c/log.gz"
        for f in T U; do body < "$d/0/$f" | gzip -9n > "$REF/$c/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the fields and the log match
    local r=0 f n
    local dir="$2/0"
    for f in "$REF/$1"/*.gz; do
        n=$(basename "$f" .gz)
        [ "$n" = log ] && continue
        if [ ! -f "$dir/$n" ]; then echo "  $n missing"; r=1; continue; fi
        if ! cmp -s <(gunzip -c "$f") <(body < "$dir/$n"); then
            echo "  $n differs:"; diff <(gunzip -c "$f") <(body < "$dir/$n") | head -6 || true
            r=1
        fi
    done
    for f in "$dir"/*; do
        [ -f "$REF/$1/$(basename "$f").gz" ] || { echo "  extra file $(basename "$f")"; r=1; }
    done
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.setFields"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.setFields") | head -6 || true
        r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -5 "$WORK/cases/$c/log.setFields" 2>/dev/null || tail -5 "$WORK/cases/$c/log.blockMesh"; fail=1
    fi
done

# Must-fail control: a wider box (fresh fields from the generator).
ctl="$WORK/cases/control"
rm -rf "$ctl"
python3 "$HERE/make_set_fields13_cases.py" "$WORK/ctlgen"
cp -r "$WORK/ctlgen/cells" "$ctl"
sed -i 's/(0.9 0.6 1)/(1.1 0.6 1)/' "$ctl/system/setFieldsDict"
if run "$ctl" && compare cells "$ctl" > /dev/null; then
    echo "control (wider box) unexpectedly PASSED"; fail=1
else
    echo "control (wider box) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "setFields13 validation PASSED"; else echo "setFields13 validation FAILED"; exit 1; fi

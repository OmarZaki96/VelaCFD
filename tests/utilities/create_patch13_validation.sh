#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela createPatch` on OpenFOAM 13 (Foundation) cases against the log and
# polyMesh OpenFOAM 13's createPatch wrote for the same synthetic cases,
# stored gzipped in tests/utilities/data/createPatch13 (CI has no
# OpenFOAM 13). The cases come from make_create_patch13_cases.py: `patches`
# as a dictionary and as the older list, box, patch and normal zone
# generators, faces moved into an existing patch by group and regular
# expression, zero-sized patches removed (constraint types kept),
# -overwrite, -noOverwrite and -dict. Each case's mesh is made with
# blockMesh first (vela blockMesh, itself gated by blockMesh13).
#
# Every polyMesh file from its FoamFile line on and the createPatch log
# from "Create time" on must be identical. Must-fail control: the "zones"
# inlet box made taller (more faces) must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/create_patch13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "create_patch13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: create_patch13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/createPatch13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="zones existing normal list"
rm -rf "$WORK/cases"
python3 "$HERE/make_create_patch13_cases.py" "$WORK/cases"

meshDir() {  # case -> written polyMesh directory (relative to the case)
    case $1 in
        list) echo 0.5/polyMesh ;;
        *) echo constant/polyMesh ;;
    esac
}
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }

CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
run() {  # case dir: blockMesh, then createPatch with the case's options
    local args=()
    while IFS= read -r -d '' a; do args+=("$a"); done < "$1/args"
    (cd "$1" && "${CMD[@]}" blockMesh > log.blockMesh 2>&1 && "${CMD[@]}" createPatch "${args[@]}" > log.createPatch 2>&1)
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v createPatch >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
        mkdir -p "$REF/$c"
        run "$d" || { echo "OpenFOAM failed for $c"; exit 1; }
        logBody < "$d/log.createPatch" | gzip -9n > "$REF/$c/log.gz"
        for f in "$d/$(meshDir "$c")"/*; do body < "$f" | gzip -9n > "$REF/$c/$(basename "$f").gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the polyMesh files and the log match
    local r=0 f n
    local dir="$2/$(meshDir "$1")"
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
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.createPatch"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody < "$2/log.createPatch") | head -6 || true
        r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -5 "$WORK/cases/$c/log.createPatch" 2>/dev/null || tail -5 "$WORK/cases/$c/log.blockMesh"; fail=1
    fi
done

# Must-fail control: a taller inlet box.
ctl="$WORK/cases/control"
rm -rf "$ctl"
cp -r "$WORK/cases/zones" "$ctl"
rm -rf "$ctl/constant/polyMesh"
sed -i 's/(0.01 0.5 0.51)/(0.01 0.8 0.51)/' "$ctl/system/createPatchDict"
if run "$ctl" && compare zones "$ctl" > /dev/null; then
    echo "control (taller inlet box) unexpectedly PASSED"; fail=1
else
    echo "control (taller inlet box) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "createPatch13 validation PASSED"; else echo "createPatch13 validation FAILED"; exit 1; fi

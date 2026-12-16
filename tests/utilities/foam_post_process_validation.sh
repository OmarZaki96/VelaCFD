#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela foamPostProcess` (OpenFOAM 13's foamPostProcess) running the
# OpenFOAM 13 `sets` function object against the output OpenFOAM 13 wrote
# for the same synthetic cases, stored gzipped in
# tests/utilities/data/foamPostProcess (CI installs OpenFOAM v1912, whose
# sets are a different function). The cases come from
# make_post_process_cases.py: a warped 3-D hex mesh and a warped 2-D slab
# (symmetryPlane, wall, patch and empty patches), scalar, vector and
# symmTensor fields at two times, and lineUniform, lineFace, lineCell and
# lineCellFace sets (lines starting on and outside the boundary, every axis
# form) with cell and cellPoint interpolation, and a missing field.
#
# Every postProcessing file must be identical, and the log from
# "Create time" on (ExecutionTime lines dropped): the "Reading fields:"
# lists in OpenFOAM 13's hash order, the missing-field warnings.
#
# Must-fail control: box3d setsCellPoint run with the uni line's nPoints
# 24 instead of 23 must FAIL against the reference. MAKE_REFERENCE=1 with
# OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foam_post_process_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foam_post_process_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foam_post_process_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foamPostProcess"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="box3d slab2d"
FUNCS="setsCell setsCellPoint setsCellPointFace setsTensor setsMissing probesCell"
rm -rf "$WORK/cases"
python3 "$HERE/make_post_process_cases.py" "$WORK/cases"

outputs() {  # case dir -> postProcessing files, relative
    (cd "$1" && find postProcessing -type f | sort)
}
refPath() {  # case, postProcessing/<path> -> stored file (files/<path>.gz: git ignores postProcessing/)
    echo "$REF/$1/files/${2#postProcessing/}.gz"
}
logBody() {  # log -> from "Create time" on
    sed -n '/^Create time/,$p' | grep -av '^ExecutionTime'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamPostProcess >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        mkdir -p "$REF/$c"
        for fn in $FUNCS; do
            (cd "$WORK/cases/$c" && foamPostProcess -func "$fn" > "log.$fn" 2>&1) ||
                { echo "OpenFOAM failed for $c $fn"; exit 1; }
            logBody < "$WORK/cases/$c/log.$fn" | gzip -9n > "$REF/$c/log.$fn.gz"
        done
        for f in $(outputs "$WORK/cases/$c"); do
            r=$(refPath "$c" "$f")
            mkdir -p "$(dirname "$r")"
            gzip -9n < "$WORK/cases/$c/$f" > "$r"
        done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir, functions -> 0 when every output matches
    local r=0 f fn
    for f in $( (cd "$REF/$1/files" && find . -name '*.gz' | sed 's|^\./|postProcessing/|; s/\.gz$//'; outputs "$2") | sort -u); do
        local func=${f#postProcessing/}; func=${func%%/*}
        case " $3 " in *" $func "*) ;; *) continue ;; esac
        if [ ! -f "$(refPath "$1" "$f")" ]; then echo "  $f written (OpenFOAM 13 writes none)"; r=1; continue; fi
        if [ ! -f "$2/$f" ]; then echo "  $f missing"; r=1; continue; fi
        if ! cmp -s <(gunzip -c "$(refPath "$1" "$f")") "$2/$f"; then
            echo "  $f differs:"; diff <(gunzip -c "$(refPath "$1" "$f")") "$2/$f" | head -4 || true
            r=1
        fi
    done
    for fn in $3; do
        if ! cmp -s <(gunzip -c "$REF/$1/log.$fn.gz") <(logBody < "$2/log.$fn"); then
            echo "  log.$fn differs:"; diff <(gunzip -c "$REF/$1/log.$fn.gz") <(logBody < "$2/log.$fn") | head -6 || true
            r=1
        fi
    done
    return $r
}

fail=0
for c in $CASES; do
    ok=1
    for fn in $FUNCS; do
        (cd "$WORK/cases/$c" && "$BUILD/vela" foamPostProcess -func "$fn" > "log.$fn" 2>&1) ||
            { echo "FAIL $c: vela foamPostProcess -func $fn failed"; tail -3 "$WORK/cases/$c/log.$fn"; ok=0; }
    done
    if [ $ok = 1 ] && compare "$c" "$WORK/cases/$c" "$FUNCS"; then echo "PASS $c"; else echo "FAIL $c"; fail=1; fi
done

echo "== must-fail control (box3d setsCellPoint, uni with 24 points)"
rm -rf "$WORK/control" && cp -r "$WORK/cases/box3d" "$WORK/control"
rm -rf "$WORK/control/postProcessing"
python3 - "$WORK/control/system/setsCellPoint" <<'EOF'
import sys
p = sys.argv[1]
s = open(p).read()
assert "nPoints 23;" in s
open(p, "w").write(s.replace("nPoints 23;", "nPoints 24;", 1))
EOF
(cd "$WORK/control" && "$BUILD/vela" foamPostProcess -func setsCellPoint > log.setsCellPoint 2>&1) ||
    { echo "vela failed for the control"; exit 1; }
if compare box3d "$WORK/control" setsCellPoint > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the changed line"; fail=1
else
    echo "PASS must-fail control"
fi

[ "$fail" = 0 ] && echo "== foamPostProcess validation: PASS" || { echo "== foamPostProcess validation: FAIL"; exit 1; }

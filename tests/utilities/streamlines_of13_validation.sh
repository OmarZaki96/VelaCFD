#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13 `streamlines` function object run by `vela foamPostProcess`
# against the tracks OpenFOAM 13 wrote for the same cases, stored gzipped
# in tests/utilities/data/streamlinesOF13 (CI installs OpenFOAM v1912,
# whose streamLine is a different function). The cases are the warped 3-D
# hex mesh and 2-D slab of make_post_process_cases.py (symmetryPlane, wall,
# patch and empty patches; tracks end on walls and patches), at two times,
# with the functions of make_streamlines_funcs.py: both directions joined
# at the seeds, a fixed track length with cell values, and backward tracks
# that run out of life.
#
# Every tracks.vtk must be identical (VTK floats), and the log from
# "Create time" on (ExecutionTime lines and the source location of
# OpenFOAM's warnings dropped), with the "Track got stuck" warnings of the
# fixed-length tracks that stall between two cells of opposite flow.
#
# Must-fail control: box3d streamlinesBoth with 8 seeds instead of 7 must
# FAIL against the reference. MAKE_REFERENCE=1 with OpenFOAM 13 sourced
# rewrites the reference.
#
# Usage: tests/utilities/streamlines_of13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "streamlines_of13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: streamlines_of13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/streamlinesOF13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="box3d slab2d"
FUNCS="streamlinesBoth streamlinesLength streamlinesBack streamlinesRandom"
rm -rf "$WORK/cases"
python3 "$HERE/make_post_process_cases.py" "$WORK/cases"
python3 "$HERE/make_streamlines_funcs.py" "$WORK/cases/box3d" 0.43
python3 "$HERE/make_streamlines_funcs.py" "$WORK/cases/slab2d" 0.05

outputs() {  # case dir -> postProcessing files, relative
    (cd "$1" && find postProcessing -type f | sort)
}
refPath() {  # case, postProcessing/<path> -> stored file (files/<path>.gz: git ignores postProcessing/)
    echo "$REF/$1/files/${2#postProcessing/}.gz"
}
logBody() {  # log -> from "Create time" on
    sed -n '/^Create time/,$p' | grep -av '^ExecutionTime'
}
logNorm() {  # stored or Vela log body -> without the source location of OpenFOAM's warnings
    grep -av '^    From function \|^    in file '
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
        if ! cmp -s <(gunzip -c "$REF/$1/log.$fn.gz" | logNorm) <(logBody < "$2/log.$fn" | logNorm); then
            echo "  log.$fn differs:"
            diff <(gunzip -c "$REF/$1/log.$fn.gz" | logNorm) <(logBody < "$2/log.$fn" | logNorm) | head -6 || true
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

echo "== must-fail control (box3d streamlinesBoth, 8 seeds)"
rm -rf "$WORK/control" && cp -r "$WORK/cases/box3d" "$WORK/control"
rm -rf "$WORK/control/postProcessing"
python3 - "$WORK/control/system/streamlinesBoth" <<'EOF2'
import sys
p = sys.argv[1]
s = open(p).read()
assert "nPoints 7;" in s
open(p, "w").write(s.replace("nPoints 7;", "nPoints 8;", 1))
EOF2
(cd "$WORK/control" && "$BUILD/vela" foamPostProcess -func streamlinesBoth > log.streamlinesBoth 2>&1) ||
    { echo "vela failed for the control"; exit 1; }
if compare box3d "$WORK/control" streamlinesBoth > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the changed seeds"; fail=1
else
    echo "PASS must-fail control"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 13 streamlines validation: PASS" || { echo "== OpenFOAM 13 streamlines validation: FAIL"; exit 1; }

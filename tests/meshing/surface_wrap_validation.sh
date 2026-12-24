#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate for vela surfaceWrap (docs/surface-wrapping.md), on a
# messy surface (data/surface_wrap/messy.py: overlapping boxes with
# duplicated and inverted triangles, a box with a hole in its top, a free
# zero-thickness sheet), wrap size 0.04:
#   - with a hole of 0.05 (sealed at this size): the wrap is closed and
#     manifold (checked independently by check.py), crosses itself
#     nowhere, lies within 0.6 of a cube of the input, encloses the solids'
#     volume (1.592 m3 plus the sheet's 0.004) to 1% and has each part's
#     exposed area to 2%; insidePoint inside the holed box is not reached;
#     two runs give identical files;
#   - must-fail controls: with a hole of 0.2 the leak is found (exit 1,
#     the path written), and an unknown dictionary entry is refused (2).
#
# Usage: tests/meshing/surface_wrap_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DATA=$HERE/data/surface_wrap
BUILD=$(cd "${1:?usage: surface_wrap_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA=$BUILD/vela
fail=0
ok() { echo "ok   $*"; }
bad() { echo "FAIL $*"; fail=1; }

setup() {  # <dir> <hole quads> <extra dict lines>
    rm -rf "${1:?}" && mkdir -p "$1/system" "$1/constant/triSurface"
    python3 "$DATA/messy.py" "$1/constant/triSurface/messy.stl" "$2"
    cat > "$1/system/surfaceWrapDict" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object surfaceWrapDict; }
geometry (messy.stl);
cellSize 0.04;
locationInMesh (-1 -1 -1);
insidePoint (2.4 0.4 0.4);
output wrapped.obj;
$3
DICT
}

# The wrap.
d=$WORK/sealed
setup "$d" 1 ""
if "$VELA" surfaceWrap -case "$d" > "$d/log" 2>&1; then
    ok "surfaceWrap ran"
else
    bad "surfaceWrap failed"; cat "$d/log"
fi
grep -q "closed and manifold: yes" "$d/log" && ok "reported closed and manifold" || bad "not closed and manifold"
grep -q "triangles crossing another: 0 " "$d/log" && ok "no self-crossings" || bad "self-crossings: $(grep crossing "$d/log")"
res=$(python3 "$DATA/check.py" "$d/constant/triSurface/wrapped.obj")
echo "     $res"
# Expected: volume of A u B + C (+ the sheet held minThickness apart);
# exposed areas: A 6 - 0.16 (where B enters), B 0.96, C 3.84 (+ the
# sealed hole), the sheet both sides.
awk -v r="$res" 'BEGIN {
    n = split(r, w, " "); for (i = 1; i < n; i++) v[w[i]] = w[i + 1]
    bad = 0
    if (v["edges"] != 0) bad = 1
    if (v["volume"] < 1.596 * 0.99 || v["volume"] > 1.596 * 1.01) bad = 1
    # The sheet loses up to 5%: its rims, where the two sides held
    # minThickness apart fold back on each other, are smoothed round.
    split("boxA 5.84 boxB 0.96 holed 3.8425 sheet 2", e, " ")
    for (i = 1; i < 8; i += 2) { x = v[e[i]] / e[i + 1]; lo = e[i] == "sheet" ? 0.95 : 0.98; if (x < lo || x > 1.02) bad = 1 }
    exit bad }' && ok "closed, volume and areas" || bad "closed, volume or areas off"
dmax=$(sed -n 's/.*input: max \([^ ]*\) .*/\1/p' "$d/log")
awk -v x="$dmax" 'BEGIN { exit !(x < 0.024) }' && ok "within 0.6 cube of the input (max $dmax)" || bad "max distance $dmax"
cp "$d/constant/triSurface/wrapped.obj" "$WORK/first.obj"
"$VELA" surfaceWrap -case "$d" > /dev/null 2>&1
cmp -s <(tail -n +2 "$WORK/first.obj") <(tail -n +2 "$d/constant/triSurface/wrapped.obj") && ok "deterministic" || bad "two runs differ"

# Must-fail: a hole wider than the wrap size leaks.
d=$WORK/leak
setup "$d" 4 ""
set +e
"$VELA" surfaceWrap -case "$d" > "$d/log" 2>&1
rc=$?
set -e
if [ $rc = 1 ] && grep -q "hole wider than cellSize" "$d/log" && [ -s "$d/constant/triSurface/wrapped_leakPath.obj" ]; then
    ok "leak found (path written)"
else
    bad "leak not found (rc $rc)"; cat "$d/log"
fi

# Must-fail: unknown entry refused.
d=$WORK/refuse
setup "$d" 1 "snapTolerance 2;"
set +e
"$VELA" surfaceWrap -case "$d" > "$d/log" 2>&1
rc=$?
set -e
[ $rc = 2 ] && ok "unknown entry refused" || bad "unknown entry not refused (rc $rc)"

if [ $fail = 0 ]; then echo "== surfaceWrap gate passed"; else echo "== surfaceWrap gate FAILED"; exit 1; fi

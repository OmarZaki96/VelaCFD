#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela transformPoints` on an OpenFOAM v2412 case against the logs and files
# v2412's transformPoints wrote, stored in tests/utilities/data/
# transformPoints2412 (CI has no v2412). The case (make_transform_points
# 2412_case.py, meshed by `vela blockMesh`) has U, R and p in time 0 and moved
# points in time 0.5. Each run starts from a fresh copy; the log must match
# from "Create time" on and the points (constant and 0.5) and fields must
# match byte for byte below their banner (points read from time 0.5 at time
# 0.7 are written into 0.7, as OpenFOAM does). Runs cover -recentre, -translate,
# -centre/-auto-centre, every rotation option, -scale (scalar, vector,
# equal vector), -cylToCart, -time and -rotateFields.
# Must-fail control: the "angle" run with 34 degrees in place of 33 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/transform_points2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "transform_points2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: transform_points2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REFS="$HERE/data/transformPoints2412"
MAKE="$HERE/make_transform_points2412_case.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# name|options (eval'd)
RUNS="roty|-rotate-y -90 -rotateFields
angle|-recentre -translate '(1 2 3)' -auto-centre -rotate-angle '((1 1 0) 33)' -scale '(2 1 0.5)'
rpy|-rollPitchYaw '(10 20 30)' -centre '(0.1 0.2 0)' -scale 0.001
ypr|-yawPitchRoll '(10 20 30)' -rotateFields -scale '(3 3 3)'
rotate|-rotate '((1 0 0) (0 1 1))' -rotate-x 45 -time constant
cyl|-cylToCart '((1 2 3) (0 1 1) (1 0 0))'
time|-time 0.5 -rotate-z 30 -auto-origin
timeFields|-time 0.7 -rotate-x 15 -rotateFields
later|-time 0.7 -translate '(0 0 1)'"
FILES="constant/polyMesh/points 0.5/polyMesh/points 0.7/polyMesh/points 0/U 0/R 0/p"

rm -rf "$WORK/base"
python3 "$MAKE" "$WORK/base"
(cd "$WORK/base" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
python3 "$MAKE" "$WORK/base" fields

# Runs transformPoints (OpenFOAM's or VelaCFD's) with <options> on a fresh
# copy <dir>; keeps the log from "Create time" on and the files below their
# banner (those that exist) in <dir>.out/.
run() {  # command dir options
    local d=$2 f
    rm -rf "$d" "$d.out"
    cp -r "$WORK/base" "$d"
    (cd "$d" && eval "$1 $3" > log.run 2>&1) || true
    mkdir -p "$d.out"
    sed -n '/^Create time/,$p' "$d/log.run" > "$d.out/log"
    for f in $FILES; do
        [ -f "$d/$f" ] || continue
        mkdir -p "$d.out/$(dirname "$f")"
        sed -n '/^FoamFile/,$p' "$d/$f" > "$d.out/$f"
    done
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v transformPoints > /dev/null || { echo "MAKE_REFERENCE=1 needs OpenFOAM v2412 sourced"; exit 1; }
    rm -rf "$REFS"
    while IFS='|' read -r name args; do
        run transformPoints "$WORK/of_$name" "$args"
        mkdir -p "$REFS"
        cp -r "$WORK/of_$name.out" "$REFS/$name"
    done <<< "$RUNS"
    echo "reference written to $REFS"
    exit 0
fi

fail=0
while IFS='|' read -r name args; do
    run "$BUILD/vela transformPoints" "$WORK/vela_$name" "$args"
    if diff -r "$REFS/$name" "$WORK/vela_$name.out" > "$WORK/$name.diff"; then
        echo "transformPoints2412 $name: ok"
    else
        echo "transformPoints2412 $name: FAIL"
        head -20 "$WORK/$name.diff"
        fail=1
    fi
done <<< "$RUNS"

# Must-fail control.
run "$BUILD/vela transformPoints" "$WORK/control" \
    "-recentre -translate '(1 2 3)' -auto-centre -rotate-angle '((1 1 0) 34)' -scale '(2 1 0.5)'"
if diff -r -q "$REFS/angle" "$WORK/control.out" > /dev/null; then
    echo "transformPoints2412 control: matched although the angle differs (FAIL)"
    fail=1
else
    echo "transformPoints2412 control: differs as it must"
fi
exit $fail

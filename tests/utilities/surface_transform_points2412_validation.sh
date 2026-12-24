#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela surfaceTransformPoints` in an OpenFOAM v2412 case directory against
# the logs and surfaces v2412's surfaceTransformPoints wrote, stored in
# tests/utilities/data/surfaceTransformPoints2412 (CI has no v2412). Inputs,
# written here: "bump.obj" (two groups, quads and triangles, coordinates
# whose sum rounds differently when read with strtod) and "bump.stl" (ASCII,
# two solids, repeated vertices merged the v2412 way). Each run's log must
# match from "Reading surf" on, and the OBJ written must match byte for
# byte but its date line. Runs cover -read-scale, -recentre, -translate,
# -centre/-auto-centre, every rotation, -write-scale (scalar, vector) and
# -cylToCart. Must-fail control: the "angle" run with 34 degrees in place of
# 33 must FAIL. MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/surface_transform_points2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "surface_transform_points2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: surface_transform_points2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REFS="$HERE/data/surfaceTransformPoints2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# The case: a v2412 controlDict (the banner sets the dialect) and the inputs.
rm -rf "$WORK/base"
mkdir -p "$WORK/base/system"
python3 - "$WORK/base" <<'PY'
import math
import sys

d = sys.argv[1]
open(d + "/system/controlDict", "w").write(
    r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      controlDict;
}

application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
"""
)
# A 6 x 4 grid of points on a bump; x values like 0.321381 (+0.2)*0.5 sit
# on a rounding edge read with strtod.
nx, ny = 6, 4
pts = []
for j in range(ny):
    for i in range(nx):
        x = 0.321381 * i
        y = 0.25 * j + 0.0101 * i
        z = 0.1 * math.sin(0.7 * i) * math.cos(0.9 * j)
        pts.append((x, y, z))
fmt = lambda p: " ".join("%.6g" % c for c in p)
with open(d + "/bump.obj", "w") as f:
    f.write("# synthetic\n")
    for p in pts:
        f.write("v %s\n" % fmt(p))
    for j in range(ny - 1):
        f.write("g %s\n" % ("lower" if j == 0 else "upper"))
        for i in range(nx - 1):
            a, b = j * nx + i + 1, j * nx + i + 2
            c, e = a + nx + 1, a + nx
            if i % 2:
                f.write("f %d %d %d\nf %d %d %d\n" % (a, b, c, a, c, e))
            else:
                f.write("f %d %d %d %d\n" % (a, b, c, e))
with open(d + "/bump.stl", "w") as f:
    for name, rows in (("lower", range(0, 2)), ("upper", range(2, ny - 1))):
        f.write("solid %s\n" % name)
        for j in rows:
            for i in range(nx - 1):
                a, b = j * nx + i, j * nx + i + 1
                c, e = a + nx + 1, a + nx
                for tri in ((a, b, c), (a, c, e)):
                    f.write("  facet normal 0 0 1\n    outer loop\n")
                    for k in tri:
                        f.write("      vertex %s\n" % fmt(pts[k]))
                    f.write("    endloop\n  endfacet\n")
        f.write("endsolid %s\n" % name)
PY

# name|input|options (eval'd)
RUNS="roty|bump.obj|-rotate-y -90
angle|bump.obj|-recentre -translate '(1 2 3)' -auto-centre -rotate-angle '((1 1 0) 33)' -write-scale '(2 1 0.5)'
rpy|bump.stl|-rollPitchYaw '(10 20 30)' -centre '(0.1 0.2 0)' -scale 0.001
ypr|bump.obj|-read-scale 2 -yawPitchRoll '(10 20 30)' -write-scale '(3 3 3)'
rotate|bump.stl|-rotate '((1 0 0) (0 1 1))' -translate '(0.1 0.101 0.103)'
scale|bump.obj|-translate '(0.2 0.3 0.3)' -write-scale '(0.5)'
cyl|bump.stl|-cylToCart '((1 2 3) (0 1 1) (1 0 0))'
rotx|bump.stl|-translate '(0 0 5)' -centre '(0 0 5)' -rotate-x 45 -auto-origin"

# Runs surfaceTransformPoints (OpenFOAM's or VelaCFD's) on a fresh copy
# <dir>; keeps the log from "Reading surf" on and out.obj without its date
# line in <dir>.out/.
run() {  # command dir input options
    local d=$2
    rm -rf "$d" "$d.out"
    cp -r "$WORK/base" "$d"
    (cd "$d" && eval "$1 $4 $3 out.obj" > log.run 2>&1) || true
    mkdir -p "$d.out"
    sed -n '/^Reading surf/,$p' "$d/log.run" > "$d.out/log"
    if [ -f "$d/out.obj" ]; then grep -v '^# Wavefront OBJ file written' "$d/out.obj" > "$d.out/out.obj"; fi
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v surfaceTransformPoints > /dev/null || { echo "MAKE_REFERENCE=1 needs OpenFOAM v2412 sourced"; exit 1; }
    rm -rf "$REFS"
    while IFS='|' read -r name input args; do
        run surfaceTransformPoints "$WORK/of_$name" "$input" "$args"
        mkdir -p "$REFS"
        cp -r "$WORK/of_$name.out" "$REFS/$name"
    done <<< "$RUNS"
    echo "reference written to $REFS"
    exit 0
fi

fail=0
while IFS='|' read -r name input args; do
    run "$BUILD/vela surfaceTransformPoints" "$WORK/vela_$name" "$input" "$args"
    if diff -r "$REFS/$name" "$WORK/vela_$name.out" > "$WORK/$name.diff"; then
        echo "surfaceTransformPoints2412 $name: ok"
    else
        echo "surfaceTransformPoints2412 $name: FAIL"
        head -20 "$WORK/$name.diff"
        fail=1
    fi
done <<< "$RUNS"

# Must-fail control.
run "$BUILD/vela surfaceTransformPoints" "$WORK/control" bump.obj \
    "-recentre -translate '(1 2 3)' -auto-centre -rotate-angle '((1 1 0) 34)' -write-scale '(2 1 0.5)'"
if diff -r -q "$REFS/angle" "$WORK/control.out" > /dev/null; then
    echo "surfaceTransformPoints2412 control: matched although the angle differs (FAIL)"
    fail=1
else
    echo "surfaceTransformPoints2412 control: differs as it must"
fi
exit $fail

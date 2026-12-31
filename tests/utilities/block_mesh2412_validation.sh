#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela blockMesh` on OpenFOAM v2412 cases against the polyMesh v2412's
# blockMesh wrote for the same synthetic cases, stored gzipped in
# tests/utilities/data/blockMesh2412 (CI has no v2412). The cases come from
# make_block_mesh2412_cases.py and carry v2412's banner: arcs about an
# origin (with a radius multiplier and an off-bisector origin), v2412's
# three-point arc, the `grading` keyword with 1 and 3 entries, "-$var",
# "${{ expr }}", #eval, #if / #elif / #else, "${FLAG:-true}", and an ASCII
# wedge whose points v2412 writes with at least 10 digits from #eval
# values expanded at 16; and a "transform" case (prescale, an axisAngle
# transform with an origin, scale, #eval cell counts and (block face)
# patch faces); "project" (a cube in a sphere: projected edges, some
# reversed and graded, and faces projected by (block face) and by vertices),
# "cylinder" (a face and edges projected onto a cylinder) and "spheroid"
# (the "project" cube in an ellipsoid, its radius read via "$[(vector) ..]"),
# "trisurf" (the cube projected onto a triangulated ball, STL), and "merge"
# (two mergePatchPairs sharing points; its zone files are compared too),
# "couple" (two cyclicAMI patches paired by a coupleGroup alone), "periodic"
# (a cyclicPeriodicAMI pair with a translational periodic cyclic and
# nTransforms/maxIter off their defaults), "acmi" (a cyclicACMI pair defined
# in the blockMeshDict, each couple's blockage on the same block faces:
# v2412's duplicate-face warnings, the AMI and coverage log of the topology
# and of the mesh, a "scale" table's written form; its cellZones file too).
#
# Every polyMesh file from its FoamFile line on must be identical (binary
# points to the bit), and so must the log from "Create time" on (v2412's
# verbose blockMesh log: topology statistics, merge passes, block cell
# sizes, mesh summary).
# Must-fail control: one vertex of "arcs" moved by about 2e-5 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/block_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "block_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: block_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/blockMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="arcs wedge transform project cylinder spheroid trisurf merge pipe couple periodic acmi"
FILES="points faces owner neighbour boundary"
files() { case "$1" in merge) echo "$FILES cellZones faceZones pointZones" ;; acmi) echo "$FILES cellZones" ;; *) echo "$FILES" ;; esac; }
rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_block_mesh2412_cases.py" "$WORK/cases"
python3 "$HERE/make_block_mesh2412_cases.py" "$WORK/control" 0.8839

body() { sed -n '/^FoamFile/,$p'; }

CMD=("$BUILD/vela" blockMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=(blockMesh)
run() { (cd "$1" && "${CMD[@]}" > log.blockMesh 2>&1); }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v blockMesh >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
        mkdir -p "$REF/$c"
        run "$d" || { echo "OpenFOAM failed for $c"; tail -5 "$d/log.blockMesh"; exit 1; }
        for f in $(files "$c"); do body < "$d/constant/polyMesh/$f" | gzip -9n > "$REF/$c/$f.gz"; done
        sed -n '/^Create time/,$p' "$d/log.blockMesh" | gzip -9n > "$REF/$c/log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the polyMesh files match
    local r=0 f
    for f in $(files "$1"); do
        if [ ! -f "$2/constant/polyMesh/$f" ]; then echo "  $f missing"; r=1; continue; fi
        if ! cmp -s <(gunzip -c "$REF/$1/$f.gz") <(body < "$2/constant/polyMesh/$f"); then
            echo "  $f differs"; r=1
        fi
    done
    if ! diff <(gunzip -c "$REF/$1/log.gz") <(sed -n '/^Create time/,$p' "$2/log.blockMesh") > "$2/log.diff"; then
        echo "  log differs"; head -10 "$2/log.diff"; r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -5 "$WORK/cases/$c/log.blockMesh"; fail=1
    fi
done

if run "$WORK/control/arcs" && compare arcs "$WORK/control/arcs" > /dev/null; then
    echo "control (moved vertex) unexpectedly PASSED"; fail=1
else
    echo "control (moved vertex) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "blockMesh2412 validation PASSED"; else echo "blockMesh2412 validation FAILED"; exit 1; fi

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13/14 refineMesh with hexRef8 (case from
# make_of14_refine_mesh_case.py, the way OpenFOAM 14's hotWire tutorial
# refines its solid region): blockMesh -region solid with `units [mm]`,
# then refineMesh -region solid refining three zones in turn (a box, a
# hemisphere, a smaller hemisphere), each extended to keep 2:1 refinement,
# so that cells of level 1 and 2 are split again. Against what OpenFOAM 14
# wrote for the same case, stored gzipped in tests/utilities/data/of14RefineMesh
# (CI has no OpenFOAM 14): the log from "Create time" on and every file of
# constant/solid/polyMesh (points, faces, owner, neighbour, boundary,
# cellLevel, pointLevel, level0Edge and the compacted refinementHistory,
# binary) must be identical. Must-fail control: the hemispheres' axis
# reversed must FAIL.
#
# Usage: tests/utilities/of14_refine_mesh_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of14_refine_mesh_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_refine_mesh_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14RefineMesh"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

run() {  # run <name> [flip]
    local c="$WORK/$1"
    rm -rf "${c:?}"
    python3 "$HERE/make_of14_refine_mesh_case.py" "$c" ${2:+flip}
    (cd "$c" && "$BUILD/vela" blockMesh -region solid > log.blockMesh 2>&1 &&
        "$BUILD/vela" refineMesh -region solid > log.refineMesh 2>&1)
}
same() {  # same <name>: 0 when the log and every mesh file match the reference
    local f g
    cmp -s <(gzip -dc "$REF/log.refineMesh.gz") <(sed -n '/^Create time/,$p' "$WORK/$1/log.refineMesh") ||
        { echo "  differs: log.refineMesh"; return 1; }
    for g in "$REF"/*.gz; do
        f=$(basename "$g" .gz)
        [ "$f" = log.refineMesh ] && continue
        cmp -s <(gzip -dc "$g" | sed -n '/^FoamFile/,$p') \
            <(sed -n '/^FoamFile/,$p' "$WORK/$1/constant/solid/polyMesh/$f") || { echo "  differs: $f"; return 1; }
    done
}

fail=0
run case
if same case; then echo "ok   refineMesh -region solid with hexRef8 zones"; else
    echo "FAIL refineMesh -region solid with hexRef8 zones"
    diff <(gzip -dc "$REF/log.refineMesh.gz") <(sed -n '/^Create time/,$p' "$WORK/case/log.refineMesh") | head -20 || true
    fail=1
fi
run control flip
if same control; then echo "FAIL control: reversed hemisphere axis still matches"; fail=1; else
    echo "ok   control: reversed hemisphere axis differs (must-fail)"
fi
exit $fail

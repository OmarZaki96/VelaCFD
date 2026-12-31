#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The OpenFOAM 13 mesh/refineMesh/sector workflow with only Vela, against
# what OpenFOAM 13 wrote (stored gzipped in tests/utilities/data/
# refineSector13; CI has no OpenFOAM 13). Case from
# make_refine_sector13_case.py, two steps, each:
#   foamPostProcess -func cylDirections  coded function object writing
#       vectorIOFields (tensor::I; cylZ is uniform, written "N{v}")
#   foamDictionary ... -output system/refineMeshDict
#       step 1: two '/'-scoped substitutions in one -set;
#       step 2: -entry zone/innerRadius -set, then an in-place -set
#       substitution of the output file
#   refineMesh  fieldBased directions on an annulus zone
# After each step the direction files, refineMeshDict, the mesh (from
# FoamFile on), the refineMesh log (from "Create time" on) and the
# foamDictionary output (none) must be identical. Must-fail control: the
# first inner radius 1.25 instead of 1.3 must FAIL. MAKE_REFERENCE=1 with
# OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/refine_sector13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "refine_sector13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: refine_sector13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/refineSector13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
MESH="points faces owner neighbour boundary"
DIRS="cylR cylT cylZ"
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }

# run <case dir> <first inner radius>: both steps, saving into <dir>/saved/<step>
run() {
    (
        cd "$1"
        "${CMD[@]}" blockMesh > log.blockMesh 2>&1
        mkdir -p 0
        for step in 1 2; do
            rm -f 0/cyl*
            "${CMD[@]}" foamPostProcess -func cylDirections > log.dirs.$step 2>&1
            if [ $step = 1 ]; then
                "${CMD[@]}" foamDictionary system/refineMeshDict.cyl \
                    -set "zone/innerRadius=$2, zone/outerRadius=1.95" \
                    -output system/refineMeshDict > log.fd.$step 2>&1
            else
                "${CMD[@]}" foamDictionary system/refineMeshDict.cyl -entry zone/innerRadius \
                    -set 1.15 -output system/refineMeshDict > log.fd.$step 2>&1
                "${CMD[@]}" foamDictionary system/refineMeshDict \
                    -set "coordinates/directions=(cylR)" >> log.fd.$step 2>&1
            fi
            "${CMD[@]}" refineMesh > log.refineMesh.$step 2>&1
            mkdir -p saved/$step
            for f in $DIRS; do body < 0/$f > saved/$step/$f; done
            body < system/refineMeshDict > saved/$step/refineMeshDict
            for f in $MESH; do body < constant/polyMesh/$f > saved/$step/$f; done
            logBody < log.refineMesh.$step > saved/$step/log
            cp log.fd.$step saved/$step/foamDictionary
        done
    )
}

rm -rf "$WORK/case"
python3 "$HERE/make_refine_sector13_case.py" "$WORK/case"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v refineMesh >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    run "$WORK/case" 1.3 || { echo "OpenFOAM failed"; exit 1; }
    rm -rf "${REF:?}"
    for step in 1 2; do
        mkdir -p "$REF/$step"
        for f in "$WORK/case/saved/$step"/*; do gzip -9n < "$f" > "$REF/$step/$(basename "$f").gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir -> 0 when every saved file matches
    local r=0 step f
    for step in 1 2; do
        for f in "$REF/$step"/*.gz; do
            f=$(basename "$f" .gz)
            cmp -s <(gunzip -c "$REF/$step/$f.gz") "$1/saved/$step/$f" 2>/dev/null ||
                { echo "  step $step: $f differs"; r=1; }
        done
    done
    return $r
}

fail=0
if run "$WORK/case" 1.3 && compare "$WORK/case"; then
    echo "PASS sector"
else
    echo "FAIL sector"; for l in "$WORK"/case/log.*; do tail -n 3 "$l"; done; fail=1
fi

rm -rf "$WORK/control"
python3 "$HERE/make_refine_sector13_case.py" "$WORK/control"
if run "$WORK/control" 1.25 && compare "$WORK/control" > /dev/null; then
    echo "control (inner radius 1.25) unexpectedly PASSED"; fail=1
else
    echo "control (inner radius 1.25) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "refineSector13 validation PASSED"; else echo "refineSector13 validation FAILED"; exit 1; fi

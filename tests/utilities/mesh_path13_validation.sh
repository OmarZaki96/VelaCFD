#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's -mesh option (meshes in constant/meshes/<name>) across the
# utilities of the engine2Valve2D mesh pipeline: blockMesh -dict, mirrorMesh,
# transformPoints, mergeMeshes -addMeshes, createBaffles (#calc on
# $<file>!<keyword>), splitBaffles, createPatch (face zones keep their
# labels) and createNonConformalCouples (not stitched under -mesh), on the
# synthetic case of make_mesh_path13_case.py, against the logs and meshes
# OpenFOAM 13 wrote, stored gzipped in tests/utilities/data/meshPath13 (CI
# has no OpenFOAM 13).
#
# Every step's log from "Create time" on must be identical, with the case
# directory written as CASE and OpenFOAM's #calc compilation lines
# (dynamicCode, wmake) left out of the reference; so must every file of
# constant/meshes/{main,valve}/polyMesh from its FoamFile line on.
# Must-fail control: the valve moved 0.8 instead of 0.75 must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/mesh_path13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "mesh_path13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: mesh_path13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/meshPath13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CMD=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=()
body() { sed -n '/^FoamFile/,$p'; }
logBody() {  # log, case dir
    sed -n '/^Create time/,$p' "$1" |
        grep -v -E 'dynamicCode|wmake|^    (ln|wmkdep|Ctoo|ld): ' |
        sed "s#$2/#CASE/#g; s#$2\"#CASE\"#g"
}
run() {  # case dir: every step, log.<n>
    local n=0 line a
    while IFS= read -r line; do
        n=$((n + 1))
        IFS=$'\t' read -r -a a <<< "$line"
        (cd "$1" && "${CMD[@]}" "${a[@]}" > "log.$n" 2>&1 < /dev/null) || { echo "  step $n (${a[0]}) failed"; return 1; }
    done < "$1/steps"
}
make() {  # case dir
    rm -rf "$1"
    python3 "$HERE/make_mesh_path13_case.py" "$1"
}
MESHES="main valve"

case="$WORK/case"
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v blockMesh >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    make "$case"
    run "$case" || { echo "OpenFOAM failed"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for l in "$case"/log.*; do logBody "$l" "$case" | gzip -9n > "$REF/$(basename "$l").gz"; done
    for m in $MESHES; do
        mkdir -p "$REF/$m"
        for f in "$case/constant/meshes/$m/polyMesh"/*; do body < "$f" | gzip -9n > "$REF/$m/$(basename "$f").gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir -> 0 when every log and mesh file matches
    local r=0 f n m
    for f in "$REF"/log.*.gz; do
        n=$(basename "$f" .gz)
        if ! cmp -s <(gunzip -c "$f") <(logBody "$1/$n" "$1"); then
            echo "  $n differs:"; diff <(gunzip -c "$f") <(logBody "$1/$n" "$1") | head -6 || true; r=1
        fi
    done
    for m in $MESHES; do
        for f in "$REF/$m"/*.gz; do
            n=$(basename "$f" .gz)
            if ! cmp -s <(gunzip -c "$f") <(body < "$1/constant/meshes/$m/polyMesh/$n"); then
                echo "  $m/$n differs"; r=1
            fi
        done
        for f in "$1/constant/meshes/$m/polyMesh"/*; do
            [ -f "$REF/$m/$(basename "$f").gz" ] || { echo "  extra file $m/$(basename "$f")"; r=1; }
        done
    done
    return $r
}

fail=0
make "$case"
if run "$case" && compare "$case"; then echo "PASS pipeline"; else echo "FAIL pipeline"; fail=1; fi

# Must-fail control: the valve moved further.
ctl="$WORK/control"
make "$ctl"
sed -i 's/translate=(0.75 0 0)/translate=(0.8 0 0)/' "$ctl/steps"
if run "$ctl" > /dev/null && compare "$ctl" > /dev/null; then
    echo "control (valve moved 0.8) unexpectedly PASSED"; fail=1
else
    echo "control (valve moved 0.8) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "meshPath13 validation PASSED"; else echo "meshPath13 validation FAILED"; exit 1; fi

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's foamMultiRun notchedRoller tutorial run
# decomposed (4 processors) against a stored OpenFOAM 13 run: a rotating
# solid region (roller) and a rotating part of the fluid region, coupled by
# non-conformal couples inside the fluid (nonConformalCyclic, also across
# processors) and between the regions (nonConformalMappedWall, every
# processor stitching the whole region and keeping its own faces), stitched
# again after the move, with kEpsilon wall functions on the stitched walls
# (their patch values carried over to the new stitch), and each
# processor's 0.01/<region>/fvMesh/polyFaces as OpenFOAM 13 writes it (its
# couples between regions in blocks by the neighbour cell's processor, with
# procOffsets). One step of 0.01 s
# (stored case: the tutorial's meshes after its Allrun mesh steps,
# decomposed by OpenFOAM 13). epsilon and nut are left out: OpenFOAM 13's
# own decomposed run differs from its serial run by 5e-4 there, and a 1e-15
# change of the points moves them by 6e-4.
# Must-fail control: roller and fluid speed 20 -> 22 rpm.
# Three steps (to 0.03 s) against OpenFOAM 13's decomposed run too: a
# processor whose part of a couple between regions has no faces at the
# start (processor 2 here) gains them with the move, and its wall
# functions must then read the distances of the new stitch's wall faces
# (before the fix they read past the end of the distances, so U was off by
# up to 0.14 from the second step, differently from run to run).
#
# Usage: tests/io/foundation_region_ncc_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_region_ncc_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_region_ncc_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationRegionNccParallel"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_REGION_NCC_PAR_TOL:-1e-5}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

ref() {  # dir [set]: the stored reference fields (ref or ref3), unpacked
    local set=${2:-ref}
    for g in "$DATA/$set"/processor*/*/*.gz; do
        local rel=${g#"$DATA/$set/"}
        mkdir -p "$1/$(dirname "$rel")"
        gunzip -c "$g" > "$1/${rel%.gz}"
    done
}

run() {  # dir [rpm] [endTime]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tgz" -C "$1"
    if [ -n "${3:-}" ]; then
        sed -i "s/^endTime .*/endTime         $3;/" "$1/system/controlDict"
        grep -q "^endTime         $3;" "$1/system/controlDict" || { echo "no endTime"; exit 1; }
    fi
    if [ -n "${2:-}" ]; then
        for r in fluid roller; do
            sed -i "s/omega         20 \[rpm\];/omega         $2 [rpm];/" "$1/constant/$r/dynamicMeshDict"
            grep -q "omega         $2 \[rpm\];" "$1/constant/$r/dynamicMeshDict" || { echo "no omega ($r)"; exit 1; }
        done
    fi
    (cd "$1" && OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -parallel > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; echo "FAIL: vela -parallel ($1)"; exit 1; }
    grep -q '^End' "$1/log.vela" || { echo "FAIL: no End ($1)"; exit 1; }
}

compare() {  # dir: 0 when every processor's fields match
    local ok=0
    for g in "$WORK"/ref/processor*/*/polyFaces; do
        local rel=${g#"$WORK/ref/"} p r
        p=${rel%%/*}
        r=$(basename "$(dirname "$rel")")
        cmp -s <(sed -n '/^dimensions/,$p' "$1/$p/0.01/$r/fvMesh/polyFaces" 2>/dev/null) <(sed -n '/^dimensions/,$p' "$g") ||
            { echo "  $p/0.01/$r/fvMesh/polyFaces differs from OpenFOAM 13's"; ok=1; }
    done
    for p in 0 1 2 3; do
        python3 "$FIELDS" "$1/processor$p/0.01/fluid" "$WORK/ref/processor$p/fluid" "$TOL" U p k T || ok=1
        for r in roller solid; do
            [ -d "$WORK/ref/processor$p/$r" ] || continue
            python3 "$FIELDS" "$1/processor$p/0.01/$r" "$WORK/ref/processor$p/$r" "$TOL" T || ok=1
        done
    done
    return $ok
}

ref "$WORK/ref"
run "$WORK/case"
compare "$WORK/case" || { echo "FAIL: decomposed notchedRoller differs from OpenFOAM 13"; exit 1; }
echo "PASS: decomposed notchedRoller (4 processors, moving couples between regions) matches OpenFOAM 13 (rtol $TOL)"

run "$WORK/control" 22
if compare "$WORK/control" > /dev/null; then
    echo "FAIL: control (22 rpm) matched the 20 rpm reference"
    exit 1
fi
echo "PASS: control (22 rpm) differs"

ref "$WORK/ref3" ref3
run "$WORK/case3" "" 0.03
ok=0
for p in 0 1 2 3; do
    python3 "$FIELDS" "$WORK/case3/processor$p/0.03/fluid" "$WORK/ref3/processor$p/fluid" "$TOL" U p k T || ok=1
    for r in roller solid; do
        [ -d "$WORK/ref3/processor$p/$r" ] || continue
        python3 "$FIELDS" "$WORK/case3/processor$p/0.03/$r" "$WORK/ref3/processor$p/$r" "$TOL" T || ok=1
    done
done
[ $ok = 0 ] || { echo "FAIL: decomposed notchedRoller after three steps differs from OpenFOAM 13"; exit 1; }
echo "PASS: decomposed notchedRoller after three steps (couple faces gained by processor 2) matches OpenFOAM 13 (rtol $TOL)"

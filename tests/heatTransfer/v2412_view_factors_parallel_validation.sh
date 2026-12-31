#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of `vela viewFactorsGen -parallel` against OpenFOAM v2412's
# and v2606's viewFactorsGen -parallel (and of the serial run on the same
# case), on a small room around a pillar: a block mesh of 8 blocks of 3x3x3
# cells around an empty middle block, every wall in one viewFactorWall
# patch, decomposed into 2 processors along x (simple (2 1 1)), so the cut
# runs through the pillar.
#
# What it checks against stored OpenFOAM results (bytes from the FoamFile
# header on):
# - serial: constant/F, globalFaceFaces, mapDist and 0/viewFactorField;
# - parallel: each processor's F (its own faces' rows), globalFaceFaces
#   (global face numbers: processor 0's faces first), mapDist (OpenFOAM's
#   mapDistribute of the faces each processor needs, in its hash-map order)
#   and viewFactorField. Rays go to every processor's faces, and every
#   processor's wall triangles block them. A few rays here pass exactly
#   through the pillar's corner edges; whether they count as blocked
#   depends on how OpenFOAM's (CGAL) search tree groups the triangles, which
#   differs between the serial and the parallel run.
# v2606 writes mapDist's maps without blank lines and its flags as words;
# the view factors are the same.
# Must-fail control: GaussQuadTol 0.1 instead of 0.01.
# Determinism: a second parallel run writes identical bytes.
#
# MAKE_REFERENCE=24 (or 26) with that OpenFOAM version sourced rewrites its
# stored files (blockMesh, viewFactorsGen, decomposePar, mpirun -np 2
# viewFactorsGen -parallel).
#
# Usage: tests/heatTransfer/v2412_view_factors_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_view_factors_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_view_factors_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412ViewFactorsParallel"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
VFFILES="F globalFaceFaces mapDist"

body() { sed -n '/^FoamFile/,$p' "$1"; }

# fresh dir version: a copy of the stored case with that version's banner
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
    if [ "$2" = 26 ]; then
        grep -rl "Version:  v2412" "$1" | xargs sed -i 's/Version:  v2412/Version:  v2606/'
    fi
}

# store dir version: the view factor files of a finished OpenFOAM case
store() {
    local part d
    for part in serial p0 p1; do
        case $part in
            serial) d=$1 ;;
            p0) d=$1/processor0 ;;
            p1) d=$1/processor1 ;;
        esac
        mkdir -p "$DATA/ref$2/$part"
        for f in $VFFILES; do body "$d/constant/$f" | gzip -9n > "$DATA/ref$2/$part/$f.gz"; done
        body "$d/0/viewFactorField" | gzip -9n > "$DATA/ref$2/$part/viewFactorField.gz"
    done
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    v=$MAKE_REFERENCE
    c="$WORK/reference$v"
    fresh "$c" "$v"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && viewFactorsGen > log.viewFactorsGen 2>&1 &&
        decomposePar > log.decomposePar 2>&1 &&
        mpirun --oversubscribe -np 2 viewFactorsGen -parallel > log.viewFactorsGen.parallel 2>&1)
    store "$c" "$v"
    echo "references of v$v written to $DATA"
    exit 0
fi

# same dir version part: Vela's files against the stored ones
same() {
    local ok=0 f
    for f in $VFFILES; do
        if ! cmp -s <(body "$1/constant/$f") <(gunzip -c "$DATA/ref$2/$3/$f.gz"); then
            echo "  $3 $f differs from v$2"
            ok=1
        fi
    done
    if ! cmp -s <(body "$1/0/viewFactorField") <(gunzip -c "$DATA/ref$2/$3/viewFactorField.gz"); then
        echo "  $3 viewFactorField differs from v$2"
        ok=1
    fi
    [ $ok = 0 ] && echo "  $3: F, globalFaceFaces, mapDist and viewFactorField identical to v$2"
    return $ok
}

# run dir: Vela's serial and parallel view factors of a fresh case
run() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" viewFactorsGen > log.viewFactorsGen 2>&1 &&
        "$VELA" decomposePar > log.decomposePar 2>&1 &&
        "$VELA" viewFactorsGen -parallel > log.viewFactorsGen.parallel 2>&1)
}

fail=0
for v in 24 26; do
    echo "== v$([ $v = 24 ] && echo 2412 || echo 2606): room around a pillar, serial and 2 processors"
    c="$WORK/case$v"
    fresh "$c" "$v"
    run "$c" || { echo "  Vela failed (logs in $c)"; fail=1; continue; }
    same "$c" "$v" serial || fail=1
    same "$c/processor0" "$v" p0 || fail=1
    same "$c/processor1" "$v" p1 || fail=1
done

echo "== determinism"
c="$WORK/case24"
mkdir -p "$WORK/first"
for p in 0 1; do for f in $VFFILES; do cp "$c/processor$p/constant/$f" "$WORK/first/$f.$p"; done; done
(cd "$c" && "$VELA" viewFactorsGen -parallel > log.viewFactorsGen.parallel2 2>&1)
det=0
for p in 0 1; do for f in $VFFILES; do cmp -s "$c/processor$p/constant/$f" "$WORK/first/$f.$p" || det=1; done; done
if [ $det = 0 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs"; fail=1; fi

echo "== must-fail control"
ctl="$WORK/control"
fresh "$ctl" 24
sed -i 's/^writeViewFactorMatrix .*/&\nGaussQuadTol 0.1;/' "$ctl/constant/viewFactorsDict"
if ! run "$ctl"; then
    echo "  must-fail control (GaussQuadTol 0.1): the run failed"
    fail=1
elif same "$ctl/processor0" 24 p0 > /dev/null && same "$ctl/processor1" 24 p1 > /dev/null; then
    echo "  must-fail control (GaussQuadTol 0.1) PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (GaussQuadTol 0.1): fails as required"
fi

if [ $fail = 0 ]; then
    echo "v2412 viewFactorsGen -parallel validation passed"
else
    echo "v2412 viewFactorsGen -parallel validation FAILED"
fi
exit $fail

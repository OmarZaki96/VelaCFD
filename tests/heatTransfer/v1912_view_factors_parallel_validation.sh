#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of `vela faceAgglomerate -parallel` and
# `vela viewFactorsGen -parallel` against OpenFOAM v1912's (and of the
# serial runs on the same case), on a small room around a pillar: a block
# mesh of 8 blocks of 3x3x3 cells around an empty middle block, every wall in
# one viewFactorWall patch.
#
# Runs:
# - serial;
# - 2 processors along x (simple (2 1 1)), nFacesInCoarsestLevel 12;
# - 3 processors along x (simple (3 1 1)), nFacesInCoarsestLevel 8.
# Compared with stored OpenFOAM v1912 results, bytes from the FoamFile
# header on: constant/finalAgglom, F, globalFaceFaces, visibleFaceFaces and
# mapDist; 0/viewFactorField and 0/facesAgglomeration by value (VelaCFD
# writes OpenFOAM's values in its own list layout there).
#
# v1912 rules this covers: each processor agglomerates its own patch faces,
# but the levels go on in lockstep while any processor is above
# nFacesInCoarsestLevel and the global count still changes; rays to other
# processors' faces are traced through v1912's distributed surface (each
# processor's bounding box decides which processors' triangles are tested);
# a ray's start face carries the target processor's offset (OpenFOAM's own
# numbering, kept); the mapDistribute lists are in OpenFOAM's hash-map order.
# OpenFOAM's octree tests a ray inside each leaf from the point where it
# enters the leaf, so a ray that grazes a wall edge can come out either way
# between decompositions; these runs have none.
# Must-fail control: nFacesInCoarsestLevel 5 on 2 processors.
# Determinism: a second parallel run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v1912 sourced rewrites the stored files.
#
# Usage: tests/heatTransfer/v1912_view_factors_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v1912_view_factors_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v1912_view_factors_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v1912ViewFactorsParallel"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
BYTES="finalAgglom F globalFaceFaces visibleFaceFaces mapDist"
FIELDS="viewFactorField facesAgglomeration"

body() { sed -n '/^FoamFile/,$p' "$1"; }

# fresh dir nProcs nFacesInCoarsestLevel: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
    sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $2;/; s/n           (2 1 1);/n           ($2 1 1);/" \
        "$1/system/decomposeParDict"
    sed -i "s/nFacesInCoarsestLevel .*/nFacesInCoarsestLevel     $3;/" "$1/constant/viewFactorsDict"
}

# store from-dir ref-dir
store() {
    mkdir -p "$2"
    for f in $BYTES; do body "$1/constant/$f" | gzip -9n > "$2/$f.gz"; done
    for f in $FIELDS; do body "$1/0/$f" | gzip -9n > "$2/$f.gz"; done
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    MPI="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPI="$MPI --allow-run-as-root"
    c="$WORK/reference2"
    fresh "$c" 2 12
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && faceAgglomerate > log.faceAgglomerate 2>&1 &&
        viewFactorsGen > log.viewFactorsGen 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        $MPI -np 2 faceAgglomerate -parallel > log.faceAgglomerate.parallel 2>&1 &&
        $MPI -np 2 viewFactorsGen -parallel > log.viewFactorsGen.parallel 2>&1)
    store "$c" "$DATA/ref/serial"
    for p in 0 1; do store "$c/processor$p" "$DATA/ref/p$p"; done
    c="$WORK/reference3"
    fresh "$c" 3 8
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        $MPI -np 3 faceAgglomerate -parallel > log.faceAgglomerate.parallel 2>&1 &&
        $MPI -np 3 viewFactorsGen -parallel > log.viewFactorsGen.parallel 2>&1)
    for p in 0 1 2; do store "$c/processor$p" "$DATA/ref3/p$p"; done
    echo "v1912 references written to $DATA"
    exit 0
fi

# same dir ref-dir label: Vela's files against the stored ones
same() {
    local ok=0 f
    for f in $BYTES; do
        if ! cmp -s <(body "$1/constant/$f") <(gunzip -c "$2/$f.gz"); then
            echo "  $3 $f differs from v1912"
            ok=1
        fi
    done
    for f in $FIELDS; do
        if ! python3 - "$1/0/$f" <(gunzip -c "$2/$f.gz") <<'PY'; then
import re, sys
def values(path):
    s = open(path).read()
    i = s.index("internalField")
    m = re.match(r"internalField\s+uniform\s+(\S+);", s[i:])
    if m:
        vals = [float(m.group(1))]
    else:
        j = s.index("(", i)
        vals = [float(x) for x in s[j + 1:s.index(")", j)].split()]
    # each patch's value, in order
    for b in re.finditer(r"value\s+(?:uniform\s+(\S+);|nonuniform\s+List<scalar>\s*\d*\s*\(([^)]*)\))",
                         s[s.index("boundaryField"):]):
        vals += [float(b.group(1))] if b.group(1) else [float(x) for x in b.group(2).split()]
    return vals
a, b = values(sys.argv[1]), values(sys.argv[2])
sys.exit(0 if a == b else 1)
PY
            echo "  $3 $f values differ from v1912"
            ok=1
        fi
    done
    [ $ok = 0 ] && echo "  $3: finalAgglom, F, globalFaceFaces, visibleFaceFaces, mapDist identical; viewFactorField and facesAgglomeration values identical"
    return $ok
}

# run dir nProcs [serial]: Vela's view factors of a fresh case
run() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 &&
        if [ -n "${3:-}" ]; then
            "$VELA" faceAgglomerate > log.faceAgglomerate 2>&1 && "$VELA" viewFactorsGen > log.viewFactorsGen 2>&1
        fi &&
        "$VELA" decomposePar > log.decomposePar 2>&1 &&
        "$VELA" faceAgglomerate -parallel > log.faceAgglomerate.parallel 2>&1 &&
        "$VELA" viewFactorsGen -parallel > log.viewFactorsGen.parallel 2>&1)
}

fail=0
echo "== v1912: room around a pillar, serial and 2 processors"
c="$WORK/case2"
fresh "$c" 2 12
if run "$c" 2 serial; then
    same "$c" "$DATA/ref/serial" serial || fail=1
    for p in 0 1; do same "$c/processor$p" "$DATA/ref/p$p" "p$p" || fail=1; done
else
    echo "  Vela failed (logs in $c)"
    fail=1
fi

echo "== v1912: 3 processors, nFacesInCoarsestLevel 8"
c3="$WORK/case3"
fresh "$c3" 3 8
if run "$c3" 3; then
    for p in 0 1 2; do same "$c3/processor$p" "$DATA/ref3/p$p" "3 processors p$p" || fail=1; done
else
    echo "  Vela failed (logs in $c3)"
    fail=1
fi

echo "== determinism"
mkdir -p "$WORK/first"
for p in 0 1; do for f in $BYTES; do cp "$c/processor$p/constant/$f" "$WORK/first/$f.$p"; done; done
(cd "$c" && "$VELA" faceAgglomerate -parallel > log.faceAgglomerate.parallel2 2>&1 &&
    "$VELA" viewFactorsGen -parallel > log.viewFactorsGen.parallel2 2>&1)
det=0
for p in 0 1; do for f in $BYTES; do cmp -s "$c/processor$p/constant/$f" "$WORK/first/$f.$p" || det=1; done; done
if [ $det = 0 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs"; fail=1; fi

echo "== must-fail control"
ctl="$WORK/control"
fresh "$ctl" 2 5
if ! run "$ctl" 2; then
    echo "  must-fail control (nFacesInCoarsestLevel 5): the run failed"
    fail=1
elif same "$ctl/processor0" "$DATA/ref/p0" p0 > /dev/null && same "$ctl/processor1" "$DATA/ref/p1" p1 > /dev/null; then
    echo "  must-fail control (nFacesInCoarsestLevel 5) PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (nFacesInCoarsestLevel 5): fails as required"
fi

if [ $fail = 0 ]; then
    echo "v1912 viewFactorsGen -parallel validation passed"
else
    echo "v1912 viewFactorsGen -parallel validation FAILED"
fi
exit $fail

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela blockMesh` on cases from the ESI releases between v1912 and v2412
# (v2212 and v2406), against the polyMesh those releases' blockMesh wrote,
# stored gzipped in tests/utilities/data/blockMeshEsi/<release>. The cases
# are those of make_block_mesh2412_cases.py with the release's banner, so
# each rule must start at the release that brought it (io::esiSince):
# arcs, projection onto spheres, spheroids, cylinders and triangulated
# surfaces, mergePatchPairs (v2212), #eval variables (fixed notation with
# the stream precision as decimals up to v2212, 16 digits from v2306), the
# AMI entries of the boundary file (v2006) and the zone files (v2106/v2112).
# Every polyMesh file from its FoamFile line on must be identical (binary
# points to the bit).
# Must-fail controls, against the v2212 reference:
#  - "merge" with a v2206 banner (v1912's mergePatchPairs) must FAIL;
#  - "spheroid" with a v2306 banner (#eval variables at 16 digits) must FAIL.
# MAKE_REFERENCE=1 writes the reference with OpenFOAM v2212 and v2406
# installed under /usr/lib/openfoam.
#
# Usage: tests/utilities/block_mesh_esi_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "block_mesh_esi_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: block_mesh_esi_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/blockMeshEsi"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

RELEASES="2212 2406"
CASES="arcs wedge transform project cylinder spheroid trisurf merge pipe couple periodic acmi"
FILES="points faces owner neighbour boundary cellZones faceZones pointZones"
body() { sed -n '/^FoamFile/,$p'; }

make_cases() {  # dir release
    rm -rf "$1"
    python3 "$HERE/make_block_mesh2412_cases.py" "$1" > /dev/null
    grep -rl "Version:  v2412" "$1" | xargs sed -i "s/Version:  v2412/Version:  v$2/"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for v in $RELEASES; do
        make_cases "$WORK/ref$v" "$v"
        for c in $CASES; do
            d="$WORK/ref$v/$c"
            (cd "$d" && bash -c "set --; source /usr/lib/openfoam/openfoam$v/etc/bashrc > /dev/null 2>&1; blockMesh > log.blockMesh 2>&1") ||
                { echo "OpenFOAM v$v failed for $c"; tail -5 "$d/log.blockMesh"; exit 1; }
            mkdir -p "$REF/$v/$c"
            for f in $FILES; do
                [ -f "$d/constant/polyMesh/$f" ] && body < "$d/constant/polyMesh/$f" | gzip -9n > "$REF/$v/$c/$f.gz"
            done
        done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # release case dir -> 0 when every stored polyMesh file matches
    local r=0 g f
    for g in "$REF/$1/$2"/*.gz; do
        f=$(basename "$g" .gz)
        if [ ! -f "$3/constant/polyMesh/$f" ]; then echo "  $f missing"; r=1; continue; fi
        cmp -s <(gunzip -c "$g") <(body < "$3/constant/polyMesh/$f") || { echo "  $f differs"; r=1; }
    done
    return $r
}
run() { (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1); }

fail=0
for v in $RELEASES; do
    make_cases "$WORK/v$v" "$v"
    for c in $CASES; do
        if run "$WORK/v$v/$c" && compare "$v" "$c" "$WORK/v$v/$c"; then
            echo "PASS v$v $c"
        else
            echo "FAIL v$v $c"; tail -5 "$WORK/v$v/$c/log.blockMesh"; fail=1
        fi
    done
done

control() {  # banner case
    make_cases "$WORK/control$1" "$1"
    if run "$WORK/control$1/$2" && compare 2212 "$2" "$WORK/control$1/$2" > /dev/null; then
        echo "control ($2 with a v$1 banner) unexpectedly PASSED"; fail=1
    else
        echo "control ($2 with a v$1 banner) FAILED as expected"
    fi
}
control 2206 merge
control 2306 spheroid

if [ $fail = 0 ]; then echo "blockMeshEsi validation PASSED"; else echo "blockMeshEsi validation FAILED"; exit 1; fi

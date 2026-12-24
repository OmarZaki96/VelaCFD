#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's createNonConformalCouples (the patch intersection log, the
# stitcher's openness and projected volume fraction lines, the boundary
# with the nonConformalCyclic and nonConformalError patches and
# constant/fvMesh/polyFaces) against the files and logs OpenFOAM 13 wrote
# for the same synthetic cases (stored gzipped in
# tests/utilities/data/createNonConformalCouples13; CI has no OpenFOAM 13).
# Cases from make_create_non_conformal_couples13_cases.py: a curved 3-D
# interface with uncovered parts (two-patch form), a 2-D binary case
# (-noOverwrite), two couples from createNonConformalCouplesDict and a
# sector with a plain and a rotational couple, `fields yes` with a fan
# couple, and three region meshes
# with a cyclic couple and nonConformalMappedWall couples between them.
# The curved case (with fields) and the dict case are then decomposed
# (decomposePar, hierarchical): processor meshes with their
# nonConformalProcessorCyclic patches, polyFaces and fields, and the log;
# the curved case then gets a time 1 in each processor directory (moved
# points, polyFaces, its fields and a flux phi) and is reconstructed
# (reconstructPar: the addressing merge, the neighbour side's flux flip).
# The rotational case runs setFields afterwards (the stitcher's log as
# OpenFOAM 13 loads the mesh, extrapolatePatches).
#
# After blockMesh and createNonConformalCouples the case's files (from
# their FoamFile line on) and the log from "Create time" on (the line with
# the intersection's cpu time cut to its count) must be identical.
# Must-fail control: the curved case with the right side shifted 0.15
# instead of 0.1 must FAIL. MAKE_REFERENCE=1 with OpenFOAM 13 sourced
# rewrites the reference.
#
# Usage: tests/utilities/create_non_conformal_couples13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "create_non_conformal_couples13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: create_non_conformal_couples13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/createNonConformalCouples13"
CASES="curved slab2d dict rotational fields regions cyclicSector"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

run() {  # case dir, out dir
    local c=$1 o=$2 args=()
    mkdir -p "$o"
    while IFS= read -r -d '' a; do args+=("$a"); done < "$c/args"
    if [ -f "$c/regions" ]; then
        while read -r r; do
            (cd "$c" && "${V[@]}" blockMesh -region "$r" > "log.blockMesh.$r" 2>&1 < /dev/null)
        done < "$c/regions"
    else
        (cd "$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    fi
    (cd "$c" && "${V[@]}" createNonConformalCouples "${args[@]}" > log.createNonConformalCouples 2>&1)
    [ -f "$c/decompose" ] && (cd "$c" && "${V[@]}" decomposePar > log.decomposePar 2>&1)
    [ -f "$c/system/setFieldsDict" ] && (cd "$c" && "${V[@]}" setFields > log.setFields 2>&1)
    if [ -f "$c/reconstruct" ]; then
        python3 "$HERE/make_create_non_conformal_couples13_cases.py" time1 "$c"
        (cd "$c" && "${V[@]}" reconstructPar > log.reconstructPar 2>&1)
    fi
    python3 "$HERE/case_bundle.py" "$c" "$o/files" constant $(cd "$c" && ls -d 0 0.* 1 processor* 2>/dev/null)
    sed -n '/^Create time/,$p' "$c/log.createNonConformalCouples" |
        sed 's/ couplings calculated in .*/ couplings calculated/' > "$o/log"
    if [ -f "$c/decompose" ]; then
        sed -n '/^Create time/,$p' "$c/log.decomposePar" | grep -v '^Finished decomposition in ' >> "$o/log"
    fi
    if [ -f "$c/reconstruct" ]; then
        sed -n '/^Create time/,$p' "$c/log.reconstructPar" >> "$o/log"
    fi
    if [ -f "$c/system/setFieldsDict" ]; then
        sed -n '/^Create time/,$p' "$c/log.setFields" | sed 's/ couplings calculated in .*/ couplings calculated/' >> "$o/log"
    fi
}

rm -rf "$WORK/cases"
python3 "$HERE/make_create_non_conformal_couples13_cases.py" "$WORK/cases"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v createNonConformalCouples >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for k in $CASES; do
        run "$WORK/cases/$k" "$WORK/out/$k"
        gzip -9n -c "$WORK/out/$k/files" > "$REF/$k.files.gz"
        gzip -9n -c "$WORK/out/$k/log" > "$REF/$k.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir, case -> 0 when files and log match
    local r=0 s
    for s in files log; do
        if cmp -s <(gunzip -c "$REF/$2.$s.gz") "$1/$s"; then
            echo "  $2 $s identical"
        else
            echo "  $2 $s differs from OpenFOAM 13's"; r=1
        fi
    done
    return $r
}

fail=0
for k in $CASES; do
    run "$WORK/cases/$k" "$WORK/out/$k" || { echo "vela failed on $k"; tail -n 5 "$WORK/cases/$k"/log.*; exit 1; }
    if compare "$WORK/out/$k" "$k"; then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
done

echo "== must-fail control (curved case, right side shifted 0.15)"
rm -rf "$WORK/control"
python3 "$HERE/make_create_non_conformal_couples13_cases.py" "$WORK/control" 0.15
run "$WORK/control/curved" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" curved > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the shift"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then
    echo "== createNonConformalCouples13 validation: PASS"
else
    echo "== createNonConformalCouples13 validation: FAIL"; exit 1
fi

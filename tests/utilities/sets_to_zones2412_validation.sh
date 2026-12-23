#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's setsToZones (sets taken by class in name order, the
# Searched/Found lines in hash order, flip maps from <set>SlaveCells)
# against the files and logs v2412 wrote for the same synthetic case
# (stored gzipped in tests/utilities/data/setsToZones2412; CI has no
# v2412). The case is make_decompose_par2412_cases.py's "cyclic", meshed by
# `vela blockMesh`, with point, face and cell sets (created out of name
# order) and an existing cellZone from `vela topoSet`:
#   flip     setsToZones (flip map from fMidSlaveCells)
#   noflip   setsToZones -noFlipMap
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: the case with one
# vertex of "cyclic" moved by 0.01 must FAIL. MAKE_REFERENCE=1 with v2412
# sourced rewrites the reference.
#
# Usage: tests/utilities/sets_to_zones2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "sets_to_zones2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: sets_to_zones2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/setsToZones2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TOOL=("$BUILD/vela" setsToZones)
[ "${MAKE_REFERENCE:-}" = 1 ] && TOOL=(setsToZones)

STEPS="flip noflip"

prepare() {  # generated cases dir, copy, step -> meshed copy with zones
    local c=$2
    rm -rf "$c" && cp -r "$1/cyclic" "$c"
    rm -rf "$c/0/finite-area" "$c/system/finite-area" "$c/args" "$c/faMesh" "$c/post.py"
    # (v2412 reads system/fvSchemes in full.)
    cat >> "$c/system/fvSchemes" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/topoSetDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name zLeft; type cellZoneSet; action new; source boxToCell; box (-1 -1 -1) (0.5 2 2); }
    { name cRight; type cellSet; action new; source boxToCell; box (2.5 -1 -1) (9 2 2); }
    { name cMid; type cellSet; action new; source boxToCell; box (1 -1 -1) (2 2 2); }
    { name aLow; type cellSet; action new; source boxToCell; box (-1 -1 -1) (9 0.3 2); }
    { name zLeft; type cellSet; action new; source boxToCell; box (-1 -1 -1) (1 2 2); }
    { name fMid; type faceSet; action new; source boxToFace; box (1.49 -1 -1) (1.51 2 2); }
    { name fMidSlaveCells; type cellSet; action new; source boxToCell; box (1.5 -1 -1) (9 2 2); }
    { name pTop; type pointSet; action new; source boxToPoint; box (-1 0.9 -1) (9 2 2); }
    { name bPts; type pointSet; action new; source boxToPoint; box (1.2 -1 -1) (1.6 0.5 2); }
);
EOF
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    rm -f "$c"/log.*
}

logBody() {  # log -> the log from "Create time" on
    sed -n '/^Create time/,$p' "$1"
}

run() {  # generated cases dir, out dir
    local g=$1 o=$2 s c
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c" "$s"
        local opt=""
        [ "$s" = noflip ] && opt=-noFlipMap
        # shellcheck disable=SC2086
        (cd "$c" && "${TOOL[@]}" $opt > log.setsToZones 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.setsToZones" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v setsToZones > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out"
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for s in $STEPS; do
        gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"
        gzip -9n -c "$WORK/out/$s.log" > "$REF/$s.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s x
    for s in $STEPS; do
        for x in "$s" "$s.log"; do
            if [ -f "$1/$x" ] && cmp -s <(gunzip -c "$REF/$x.gz") "$1/$x"; then
                echo "  $x identical"
            else
                echo "  $x differs from v2412's"; r=1
            fi
        done
    done
    return $r
}

fail=0
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.setsToZones; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== setsToZones2412 validation: PASS"; else echo "== setsToZones2412 validation: FAIL"; exit 1; fi

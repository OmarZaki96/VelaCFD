#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's splitMeshRegions (its full log: the interface patches
# added, the cellToRegion paths, the steps of every region with the fields
# mapped per class; new mappedWall patches with only the wall group;
# labelIOLists in v2412's layout; the dummy system/<region> files and the
# v2412 patch types in the fields) against the files and logs v2412 wrote
# for the same synthetic cases (stored gzipped in
# tests/utilities/data/splitMeshRegions2412; CI has no v2412). The case is
# make_decompose_par2412_cases.py's "cyclic" (cyclics, v2412 patch types),
# meshed by `vela blockMesh`, with cellZones from `vela topoSet`:
#   zones  -cellZones -overwrite: zones heater and solid, the rest a
#          region of its own (domain0)
#   only   -cellZonesOnly -overwrite: zones solid and fluid covering all
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on (the case path masked) must be identical. A zone
# splitting the cyclic patches' faces between two regions must be refused.
# Must-fail control: the cases with one vertex of "cyclic" moved by 0.01
# must FAIL. MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/split_mesh_regions2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "split_mesh_regions2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: split_mesh_regions2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/splitMeshRegions2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

SPLIT=("$BUILD/vela" splitMeshRegions)
[ "${MAKE_REFERENCE:-}" = 1 ] && SPLIT=(splitMeshRegions)

STEPS="zones only"

prepare() {  # generated cases dir, copy, zone actions -> meshed copy with cellZones
    local c=$2
    rm -rf "$c" && cp -r "$1/cyclic" "$c"
    rm -rf "$c/0/finite-area" "$c/system/finite-area" "$c/args" "$c/faMesh"
    # (v2412 reads system/fvSchemes in full.)
    cat >> "$c/system/fvSchemes" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\nactions\n(\n%s\n);\n' \
        "$3" > "$c/system/topoSetDict"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && python3 post.py &&
        rm -f constant/polyMesh/cellZones && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    rm -f "$c/post.py" "$c"/log.*
}

zoneActions() {  # step -> topoSet actions
    case $1 in
        zones) echo '{ name heater; type cellZoneSet; action new; source boxToCell; box (1 0.4 -10) (2 0.8 10); }
{ name solid; type cellZoneSet; action new; source boxToCell; box (-10 1 -10) (10 10 10); }' ;;
        only) echo '{ name solid; type cellZoneSet; action new; source boxToCell; box (-10 -10 -10) (10 0.5 10); }
{ name fluid; type cellZoneSet; action new; source boxToCell; box (-10 0.5 -10) (10 10 10); }' ;;
        cross) echo '{ name half; type cellZoneSet; action new; source boxToCell; box (-10 -10 -10) (1.7 10 10); }' ;;
    esac
}

logBody() {  # case dir, log -> the log from "Create time" on, case path masked
    sed -n '/^Create time/,$p' "$1/$2" | sed "s|$1|CASE|g"
}

run() {  # generated cases dir, out dir
    local g=$1 o=$2 s c args
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c" "$(zoneActions $s)"
        case $s in
            zones) args=(-cellZones -overwrite) ;;
            only) args=(-cellZonesOnly -overwrite) ;;
        esac
        (cd "$c" && "${SPLIT[@]}" "${args[@]}" > log.splitMeshRegions 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c" log.splitMeshRegions > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v splitMeshRegions > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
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
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.splitMeshRegions; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== a zone splitting the cyclic faces between regions must be refused"
prepare "$WORK/cases" "$WORK/refuse" "$(zoneActions cross)"
rc=0
(cd "$WORK/refuse" && "${SPLIT[@]}" -cellZones -overwrite > log.splitMeshRegions 2>&1) || rc=$?
if [ $rc = 2 ]; then echo "PASS refused: $(tail -n 1 "$WORK/refuse/log.splitMeshRegions")"; else echo "FAIL: exit $rc, not refused"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== splitMeshRegions2412 validation: PASS"; else echo "== splitMeshRegions2412 validation: FAIL"; exit 1; fi

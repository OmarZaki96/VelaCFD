#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela checkMesh` with -allRegions and -region on an OpenFOAM v2412 case in
# three regions (make_check_mesh_regions2412_case.py), against what v2412's
# checkMesh wrote for it (tests/utilities/data/checkMeshRegions2412; CI has
# no v2412). The regions' touching faces are mappedWall patches sampled with
# nearestPatchFaceAMI, so -allGeometry logs v2412's AMI weight sums and
# writes them as postProcessing/<region>/checkMesh/*.vtp. The case is meshed
# by `vela blockMesh -region <r>`; its boundary files (the AMI entries v2412's
# mappedPatchBase writes) are compared too.
#   allRegions  -allRegions -allGeometry
#   default     -allRegions
#   region      -region upper (the default checks: with -allGeometry v2412
#               stops, its mapped patches' sample meshes not being read)
# The log from "Create time" on, the vtp files and the sets must be
# identical. Must-fail control: one vertex of "upper" moved by 0.02 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/check_mesh_regions2412_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: check_mesh_regions2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/checkMeshRegions2412"
MAKE="$HERE/make_check_mesh_regions2412_case.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
STEPS="allRegions default region"
CHECK=("$BUILD/vela" checkMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && CHECK=(checkMesh)

opts() {
    case $1 in
        allRegions) echo "-allRegions -allGeometry" ;;
        default) echo "-allRegions" ;;
        region) echo "-region upper" ;;
    esac
}

# run <case dir> <out dir>: every step's log body, sets and vtp files, one
# text file per step (files in sorted order, each after a "== name" line).
run() {
    local c=$1 o=$2 s f r
    rm -rf "$c" "$o" && mkdir -p "$o"
    python3 "$MAKE" "$c" ${3:+control}
    for r in lower upper side; do
        (cd "$c" && "$BUILD/vela" blockMesh -region "$r" > "log.blockMesh.$r" 2>&1) || return 1
    done
    for s in $STEPS; do
        rm -rf "$c/postProcessing" "$c"/constant/*/polyMesh/sets
        # shellcheck disable=SC2046
        (cd "$c" && "${CHECK[@]}" $(opts "$s") > "log.$s" 2>&1) || return 1
        {
            echo "== log"
            sed -n '/^Create time/,$p' "$c/log.$s"
            (cd "$c" && { find constant postProcessing -type f \( -path '*/sets/*' -o -name '*.vtp' \) 2>/dev/null ||
                true; } | sort) | while read -r f; do
                echo "== $f"
                sed -n '/^FoamFile/,$p;/^<?xml/,$p' "$c/$f"
            done
        } > "$o/$s"
    done
    {
        for r in lower upper side; do
            echo "== constant/$r/polyMesh/boundary"
            sed -n '/^FoamFile/,$p' "$c/constant/$r/polyMesh/boundary"
        done
    } > "$o/boundary"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v checkMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/case" "$WORK/out"
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for s in $STEPS boundary; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS boundary; do
        if [ -f "$1/$s" ] && cmp -s <(gunzip -c "$REF/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from v2412's"; r=1
        fi
    done
    return $r
}

fail=0
run "$WORK/case" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/case/log.*; exit 1; }
if compare "$WORK/out"; then echo "PASS case"; else echo "FAIL case"; fail=1; fi
echo "== must-fail control (one vertex of \"upper\" moved by 0.02)"
run "$WORK/control" "$WORK/out-control" control > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi
if [ "$fail" = 0 ]; then echo "== checkMeshRegions2412 validation: PASS"; else echo "== checkMeshRegions2412 validation: FAIL"; exit 1; fi

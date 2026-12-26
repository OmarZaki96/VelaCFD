#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela checkMesh` on OpenFOAM v2412 cases against the logs and sets v2412's
# checkMesh wrote for them, stored in tests/utilities/data/checkMesh2412 (CI
# has no v2412). The cases come from make_check_mesh2412_cases.py: "zones"
# (overlapping cell, face and point zones, gzipped sets, an old-style
# fvSolution solver entry), "broken" (negative volumes and the errors that
# follow), "plane" (a 2-D mesh with edges out of plane) and "ami" (a partly
# covering cyclicAMI couple: -allGeometry logs and writes its weight sums,
# postProcessing/checkMesh/*.vtp, compared byte for byte; a mesh in several
# regions writes constant/cellToRegion, compared from its FoamFile line). Each runs with
# -allGeometry -allTopology, with the default checks and (but "ami") with
# -writeAllFields (every field written, compared without its banner);
# "zones" also with -latestTime on a time 2 holding moved points only, and
# with -constant on constant plus that time 2 (geometry checks only there).
#
# The log must match from "Create mesh" on (compare_check_mesh.py: numbers to
# 1e-5, round-off-sized ones below 1e-10), the sets must hold the same labels
# in the same order, and the gzipped ones must be gzipped. Must-fail control:
# "zones" with one corner moved from z = 0.6 to 0.61 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/check_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "check_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: check_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REFS="$HERE/data/checkMesh2412"
CASES="zones broken plane ami"
MAKE="$HERE/make_check_mesh2412_cases.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

rm -rf "$WORK/cases" "$WORK/control"
python3 "$MAKE" "$WORK/cases"
python3 "$MAKE" "$WORK/control" control

# The modes each case runs in ("ami": -writeFields on cyclicAMI patches is
# refused for now).
modes() {
    case $1 in
        ami) echo "all default" ;;
        zones) echo "all default fields latest motion" ;;
        *) echo "all default fields" ;;
    esac
}

# The fields -writeAllFields may write.
FIELDS="nonOrthoAngle faceWeight skewness cellDeterminant aspectRatio cellAspectRatio cellShapes cellVolume
cellVolumeRatio minTetVolume minPyrVolume cellRegion wallDistance cellZone faceZone"

opts() {
    case $1 in
        all) echo "-constant -allGeometry -allTopology" ;;
        default) echo "-constant" ;;
        fields) echo "-constant -writeAllFields" ;;
        latest) echo "-latestTime -writeAllFields -allGeometry -allTopology" ;;
        motion) echo "-constant -allGeometry" ;;
    esac
}
# Where mode <m> reads the mesh and writes fields and sets ("latest": the
# moved points of time 2).
tdir() { if [ "$1" = latest ]; then echo 2; else echo constant; fi; }

# Runs checkMesh (OpenFOAM's or VelaCFD's) on <case> in mode <m>; the log
# goes to <case>/log.<m>, the sets (gunzipped, ".gz" kept out of the name)
# to <case>/sets.<m> and their file names to <case>/list.<m>.
check() {  # command case mode
    local d=$2 m=$3 f n t
    t=$(tdir "$m")
    # "latest": time 2 exists for this mode only (with it, the other modes
    # would check two times).
    # "motion": constant, then time 2 whose points alone moved (geometry
    # checks only).
    if [ "$m" = latest ] || [ "$m" = motion ]; then python3 "$MAKE" "$d" moved; fi
    rm -rf "$d/$t/polyMesh/sets" "$d/sets.$m" "$d/list.$m" "$d/postProcessing" "$d/pp.$m" "$d/field.$m"
    rm -f "$d/constant/cellToRegion" "$d/ctr.$m"
    for n in $FIELDS; do rm -f "$d/$t/$n" "$d/$t/$n.gz"; done
    # shellcheck disable=SC2046
    (cd "$d" && $1 $(opts "$m") > "log.$m" 2>&1)
    if [ -d "$d/postProcessing/checkMesh" ]; then mv "$d/postProcessing/checkMesh" "$d/pp.$m"; fi
    # (A mesh in several regions: constant/cellToRegion, from its FoamFile line.)
    if [ -f "$d/constant/cellToRegion" ]; then sed -n '/^FoamFile/,$p' "$d/constant/cellToRegion" > "$d/ctr.$m"; fi
    # -writeAllFields: the fields without their banner (up to the line
    # starting \*-).
    for n in $FIELDS; do
        for f in "$d/$t/$n" "$d/$t/$n.gz"; do
            [ -e "$f" ] || continue
            mkdir -p "$d/field.$m"
            case $f in *.gz) gunzip -c "$f" ;; *) cat "$f" ;; esac | sed '1,/^\\\*-/d' > "$d/field.$m/$n"
            rm -f "$f"
        done
    done
    mkdir -p "$d/sets.$m"
    : > "$d/list.$m"
    for f in "$d/$t"/polyMesh/sets/*; do
        [ -e "$f" ] || continue
        basename "$f" >> "$d/list.$m"
        case $f in
            *.gz) gunzip -c "$f" > "$d/sets.$m/$(basename "$f" .gz)" ;;
            *) cp "$f" "$d/sets.$m/" ;;
        esac
    done
    if [ "$m" = latest ] || [ "$m" = motion ]; then rm -rf "$d/2"; fi
}

mesh() {  # blockMesh command, case
    (cd "$2" && $1 > log.blockMesh 2>&1)
    [ "$(basename "$2")" = zones ] && python3 "$MAKE" "$2" zones
    return 0
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v checkMesh >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REFS:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
        mesh blockMesh "$d"
        for m in $(modes "$c"); do
            check checkMesh "$d" "$m"
            mkdir -p "$REFS/$c/$m"
            sed -n '/^Create mesh/,$p' "$d/log.$m" > "$REFS/$c/$m/log"
            cp "$d/list.$m" "$REFS/$c/$m/list"
            cp "$d/sets.$m"/* "$REFS/$c/$m/" 2>/dev/null || true
            if [ -d "$d/pp.$m" ]; then cp -r "$d/pp.$m" "$REFS/$c/$m/pp"; fi
            if [ -f "$d/ctr.$m" ]; then mkdir -p "$REFS/$c/$m/region" && cp "$d/ctr.$m" "$REFS/$c/$m/region/cellToRegion"; fi
            if [ -d "$d/field.$m" ]; then cp -r "$d/field.$m" "$REFS/$c/$m/field"; fi
        done
    done
    echo "reference written to $REFS"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when every mode matches
    local r=0 m ref
    for m in $(modes "$1"); do
        ref="$REFS/$1/$m"
        check "$BUILD/vela checkMesh" "$2" "$m"
        cmp -s "$ref/list" "$2/list.$m" || { echo "  $m: set files differ"; r=1; }
        if [ -f "$ref/region/cellToRegion" ]; then
            cmp -s "$ref/region/cellToRegion" "$2/ctr.$m" 2>/dev/null || { echo "  $m: cellToRegion differs"; r=1; }
        fi
        rm -rf "$2/ref.$m" && mkdir -p "$2/ref.$m"
        find "$ref" -maxdepth 1 -type f ! -name log ! -name list -exec cp {} "$2/ref.$m/" \;
        python3 "$HERE/compare_check_mesh.py" "$ref/log" "$2/log.$m" "$2/ref.$m" "$2/sets.$m" > "$2/cmp.$m" ||
            { echo "  $m: report or sets differ:"; head -6 "$2/cmp.$m"; r=1; }
        if [ -d "$ref/pp" ] || [ -d "$2/pp.$m" ]; then
            diff -r "$ref/pp" "$2/pp.$m" > /dev/null 2>&1 || { echo "  $m: AMI weight files differ"; r=1; }
        fi
        if [ -d "$ref/field" ] || [ -d "$2/field.$m" ]; then
            diff -r "$ref/field" "$2/field.$m" > /dev/null 2>&1 || { echo "  $m: written fields differ"; r=1; }
        fi
    done
    return $r
}

fail=0
for c in $CASES; do
    mesh "$BUILD/vela blockMesh" "$WORK/cases/$c"
    if compare "$c" "$WORK/cases/$c"; then echo "ok   checkMesh2412_$c"; else echo "FAIL checkMesh2412_$c"; fail=1; fi
done
mesh "$BUILD/vela blockMesh" "$WORK/control/zones"
if compare zones "$WORK/control/zones" > /dev/null; then
    echo "FAIL checkMesh2412_control: must-fail control passed"
    fail=1
else
    echo "ok   checkMesh2412_control (must-fail control failed as it should)"
fi
exit $fail

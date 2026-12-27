#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela surfaceFeatures` (OpenFOAM 13's surfaceFeatures,
# system/surfaceFeaturesDict) against the output OpenFOAM 13 wrote for the
# same synthetic surfaces, stored gzipped in tests/utilities/data/surfaceFeatures
# (CI installs OpenFOAM v1912, which has no surfaceFeatures). The cases come
# from make_feature_surfaces.py --of13: STL solids and OBJ groups (faces
# kept in file order), open, non-manifold, merged and degenerate geometry,
# binary output, writeObj, trimFeatures on flat grids, and strips folded
# around the flat-edge tolerance and the feature angle.
#
# Every extendedFeatureEdgeMesh, eMesh and edge-mesh OBJ file must be
# identical after its header (the OBJ date line dropped), and the log from
# "Create time" on (ExecutionTime line dropped).
#
# Must-fail control: the trim2 case run with minElem 9 instead of 8 must
# FAIL against the trim2 reference. MAKE_REFERENCE=1 with OpenFOAM 13
# sourced rewrites the reference.
#
# Usage: tests/utilities/surface_features_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "surface_features_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: surface_features_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/surfaceFeatures"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

rm -rf "$WORK/cases"
python3 "$HERE/make_feature_surfaces.py" "$WORK/cases" --of13
CASES=$(cd "$WORK/cases" && for c in *; do grep -q surfaces "$c/system/surfaceFeaturesDict" && echo "$c"; done)

outputs() {  # case dir -> output files, relative
    (cd "$1" && { [ -d constant/extendedFeatureEdgeMesh ] && find constant/extendedFeatureEdgeMesh -type f \
        \( -name '*.extendedFeatureEdgeMesh' -o -name '*.obj' -o -name '*.vtk' \)
        find constant/geometry -type f \( -name '*.eMesh' -o -name '*_edgeMesh.obj' -o -name '*PointCloseness' \
            -o -name '*.vtk' \); } | sort)
}
body() {  # file -> data after the header (OBJ: without the date line)
    case $1 in
        *.obj) grep -av '^# Wavefront OBJ file written' "$1" || true ;;
        *.vtk) cat "$1" ;;
        *) sed '1,/^}/d' "$1" ;;
    esac
}
logBody() {  # case dir < log -> log from "Create time" on, the case path as CASE
    sed -n '/^Create time/,$p' | grep -av '^ExecutionTime' | sed "s|$1/|CASE/|g"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v surfaceFeatures >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        (cd "$WORK/cases/$c" && surfaceFeatures > log.surfaceFeatures 2>&1) || { echo "OpenFOAM failed for $c"; exit 1; }
        mkdir -p "$REF/$c"
        for f in $(outputs "$WORK/cases/$c"); do
            mkdir -p "$REF/$c/$(dirname "$f")"
            body "$WORK/cases/$c/$f" | gzip -9 > "$REF/$c/$f.gz"
        done
        logBody "$WORK/cases/$c" < "$WORK/cases/$c/log.surfaceFeatures" | gzip -9 > "$REF/$c/log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case name, case dir -> 0 when every output matches
    local r=0 f
    for f in $( (cd "$REF/$1" && find constant -name '*.gz' | sed 's/\.gz$//'; outputs "$2") | sort -u); do
        if [ ! -f "$REF/$1/$f.gz" ]; then echo "  $f written (OpenFOAM 13 writes none)"; r=1; continue; fi
        if [ ! -f "$2/$f" ]; then echo "  $f missing"; r=1; continue; fi
        if ! cmp -s <(gunzip -c "$REF/$1/$f.gz") <(body "$2/$f"); then echo "  $f differs"; r=1; fi
    done
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody "$2" < "$2/log.surfaceFeatures"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody "$2" < "$2/log.surfaceFeatures") | head -6 || true
        r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    (cd "$WORK/cases/$c" && "$BUILD/vela" surfaceFeatures > log.surfaceFeatures 2>&1) ||
        { echo "FAIL $c: vela surfaceFeatures failed"; tail -3 "$WORK/cases/$c/log.surfaceFeatures"; fail=1; continue; }
    if compare "$c" "$WORK/cases/$c"; then echo "PASS $c"; else echo "FAIL $c"; fail=1; fi
done

echo "== must-fail control (trim2 with minElem 9)"
rm -rf "$WORK/control" && cp -r "$WORK/cases/trim2" "$WORK/control"
rm -rf "$WORK/control/constant/extendedFeatureEdgeMesh" "$WORK/control/constant/geometry/"*.eMesh
sed -i 's/minElem 8;/minElem 9;/' "$WORK/control/system/surfaceFeaturesDict"
(cd "$WORK/control" && "$BUILD/vela" surfaceFeatures > log.surfaceFeatures 2>&1) || { echo "vela failed for the control"; exit 1; }
if compare trim2 "$WORK/control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the trimmed edges"; fail=1
else
    echo "PASS must-fail control"
fi

[ "$fail" = 0 ] && echo "== surfaceFeatures validation: PASS" || { echo "== surfaceFeatures validation: FAIL"; exit 1; }

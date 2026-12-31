#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's snappyHexMesh castellation and snapping (overwrite by default, triSurface
# geometry in constant/geometry, insidePoint(s), refinementRegions `level`,
# extendedRefinementSpan surface levels, collection coordsys log, the
# #includeEtc mesh-generation defaults, OpenFOAM 13's baffle/split steps and
# meshSearch cell lookup) against the files and logs OpenFOAM 13 wrote for
# the same synthetic cases (stored gzipped in
# tests/utilities/data/snappyHexMesh13; CI has no OpenFOAM 13). Cases from
# make_snappy13_cases.py: "surface" (two-region STL body, features, sphere
# and box regions, scalarLevels fields) and "analytic" (sphere, cylinder,
# collection, two insidePoints), and snapped: surfaceSnap (explicit
# multi-region feature snapping), surfaceImplicit (implicit feature snapping
# with near-surface gaps), sideZoneLayers (layers whose side faces join
# the oriented internal faceZone that meets the patch), symmetrySnap (surfaceImplicit with symmetry
# ends, whose points keep their smoothed displacement between morph
# iterations), distance (the sphere region in distance bands),
# analyticSnap, and ballZoneLayers (wall layers next to a sphere's internal
# faceZone: OpenFOAM 13's zone baffle pairs in the layer shrinker and its
# layer thickness reordering after the merge), minVolScaled (analyticSnap
# with minVol 1e-4: OpenFOAM 13 scales it by the cube of the mesh's
# smallest bounding-box span; with VELA_QUALITY_ABSOLUTE_MINVOL=1 it must
# FAIL). restore14 is an OpenFOAM 14
# case referenced with OpenFOAM 14 (MAKE_REFERENCE=14).
#
# After blockMesh and snappyHexMesh the mesh (constant/polyMesh) and 0/
# files from their FoamFile line on, and the log from "Create time" on with
# timings blanked, must be identical. Must-fail control: the surface case
# with its sphere at level 3 must FAIL. MAKE_REFERENCE=1 with OpenFOAM 13
# sourced rewrites the reference.
#
# Usage: tests/utilities/snappy_hex_mesh13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "snappy_hex_mesh13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: snappy_hex_mesh13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/snappyHexMesh13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

logBody() {  # log -> the log from "Create time" on, timings and the work dir blanked
    sed -n '/^Create time/,$p' "$1" | sed -E 's/= [0-9.e+-]+ s/= T s/' | sed "s|$WORK/|WORK/|g"
}

CASES="surface analytic surfaceSnap surfaceImplicit symmetrySnap distance analyticSnap surfaceLayers analyticLayers span tangent zones baffles boundaryPlate zonedLayers sideZoneLayers polyBackground ballZoneLayers minVolScaled"
steps() {  # cases dir, out dir
    local d=$1 o=$2 c
    mkdir -p "$o"
    for c in $CASES; do
        (cd "$d/$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1 &&
            { [ ! -f addZones.py ] || python3 addZones.py; } &&
            { [ ! -f system/refineMeshDict ] || "${V[@]}" refineMesh > log.refineMesh 2>&1; } && "${V[@]}" snappyHexMesh > log.snappyHexMesh 2>&1)
        python3 "$HERE/case_bundle.py" "$d/$c" "$o/$c" constant/polyMesh $( [ -d "$d/$c/0" ] && echo 0)
        logBody "$d/$c/log.snappyHexMesh" > "$o/$c.log"
    done
}
STEPS="surface surface.log analytic analytic.log surfaceSnap surfaceSnap.log surfaceImplicit surfaceImplicit.log symmetrySnap symmetrySnap.log distance distance.log\
    analyticSnap analyticSnap.log surfaceLayers surfaceLayers.log analyticLayers analyticLayers.log span span.log tangent tangent.log zones zones.log baffles baffles.log boundaryPlate boundaryPlate.log\
    zonedLayers zonedLayers.log sideZoneLayers sideZoneLayers.log polyBackground polyBackground.log ballZoneLayers ballZoneLayers.log\
    minVolScaled minVolScaled.log"

rm -rf "$WORK/cases"
python3 "$HERE/make_snappy13_cases.py" "$WORK/cases"

# OpenFOAM 14 cases (banner Version 14), referenced with OpenFOAM 14:
# restore14 (snapping restores merged patch faces; OpenFOAM 14 gives the
# restored points point level -1).
CASES14="restore14"
STEPS14="restore14 restore14.log"
if [ "${MAKE_REFERENCE:-}" = 14 ]; then
    V=()
    command -v snappyHexMesh >/dev/null || { echo "OpenFOAM 14 is not sourced"; exit 1; }
    CASES=$CASES14
    steps "$WORK/cases" "$WORK/out"
    mkdir -p "$REF"
    for s in $STEPS14; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    echo "OpenFOAM 14 reference written to $REF"
    exit 0
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v snappyHexMesh >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    # (the OpenFOAM 14 references stay)
    steps "$WORK/cases" "$WORK/out"
    mkdir -p "$REF"
    for s in $STEPS; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS; do
        if cmp -s <(gunzip -c "$REF/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from OpenFOAM 13's"; r=1
        fi
    done
    return $r
}

fail=0
CASES="$CASES $CASES14"
STEPS="$STEPS $STEPS14"
steps "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK/cases"/*/log.*; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (sphere region at level 3)"
rm -rf "$WORK/control"
python3 "$HERE/make_snappy13_cases.py" "$WORK/control" control
CASES="surface analytic"  # the control writes only the castellated cases
STEPS="surface surface.log analytic analytic.log"
steps "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the refinement level"; fail=1
else
    echo "PASS must-fail control"
fi

echo "== must-fail control (minVol not scaled)"
CASES="minVolScaled"
STEPS="minVolScaled minVolScaled.log"
rm -rf "$WORK/out-mvcontrol"
VELA_QUALITY_ABSOLUTE_MINVOL=1 steps "$WORK/cases" "$WORK/out-mvcontrol" > /dev/null 2>&1 || true
if compare "$WORK/out-mvcontrol" > "$WORK/mvcontrol.log"; then
    echo "must-fail control PASSED: minVol unscaled matched"; fail=1
else
    echo "PASS must-fail control (minVol)"
fi

if [ "$fail" = 0 ]; then echo "== snappyHexMesh13 validation: PASS"; else echo "== snappyHexMesh13 validation: FAIL"; exit 1; fi

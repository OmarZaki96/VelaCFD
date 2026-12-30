#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of utility settings found by the utility settings sweep,
# against stored v2412 and OpenFOAM 13 results (cavity and damBreak):
#   OpenFOAM 13: topoSet's deprecation warning, `Reading "<dict>"` and the
#   topoSetSources wording (sphere, zone sets, setToFaceZone `set`);
#   setFields -dict log, cylinderToCell point1/point2, boxToFace's warning for
#   internal faces of the deprecated entries; multiLevel decomposition and its
#   log; blockMesh -blockTopology (unscaled obj files); mapFields log.
#   v2412: setFields/topoSet -dict log; multiLevel decomposition and log;
#   decomposePar -fields; blockMesh -write-obj and -blockTopology (scaled,
#   with the old-name warnings for the option and convertToMeters, in
#   v2412's order); mapFields log.
#   Also: OpenFOAM 13 renumberMesh leaves p.orig alone when p is there;
#   OpenFOAM 13 checkMesh (no zone or openness checks, patch boxes under
#   "Checking geometry", the full cell determinant, no sets without
#   -writeSets); OpenFOAM 13 foamDictionary -set/-add output; OpenFOAM 13
#   mergeMeshes -addCases path as given; OpenFOAM 13 createBaffles keeps
#   polyMesh/sets; v2412 checkMesh empty cellZone box; v2412 foamToVTK
#   memory log lines, "Including fields" and 9 items per ascii line.
#   snappyHexMesh (v2412 castellation with its nearestFace warning, v2412
#   and OpenFOAM 13 layers, OpenFOAM 13 zones): warning headers on stdout
#   where OpenFOAM writes them.
#   OpenFOAM 14: setFields leaves the v1912 defaultFieldValues/regions
#   entries unread; topoSet keeps OpenFOAM 13's warning and wording;
#   snappyHexMesh "Warning:" head and distance levels without a unit;
#   extrudeMesh plane sides in no group. OpenFOAM 13 extrudeMesh from two
#   patches (long word list in the log); createBaffles patchFields (OpenFOAM
#   13) and cyclic baffles (v2412).
#   checkMesh -meshQuality (v2412, OpenFOAM 13): the meshQualityDict
#   report and the meshQualityFaces set (OpenFOAM 13/14 write it too).
#   OpenFOAM 13 transformPoints -rotateFields (fields per class in
#   IOobjectList order).
#   v2412 foamToVTK -legacy (binary, ascii, patches only) and its
#   -no-point-data/-patches log lines.
# Every file OpenFOAM wrote must match (numbers within 1e-9 of the column
# scale), VelaCFD must write no other file, and the logs must have the same
# lines, spacing included, after dropping banners, timings and paths.
# Must-fail control: OpenFOAM 13 topoSet sphere with radius 0.03 -> 0.031.
#
# The stored cases come from the settings sweep harness (one directory per
# case with base/, of/, of.log and steps):
#   python3 tests/utilities/utility_settings.py pack <run-dir> <data-dir> <case>...
#
# Usage: tests/utilities/utility_settings_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "utility_settings_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: utility_settings_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/utilitySettings"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

status=0
if python3 "$HERE/utility_settings.py" check "$BUILD/vela" "$DATA" "$WORK/run"; then
    echo "PASS: utility settings match v2412, OpenFOAM 13 and 14"
else
    echo "FAIL: utility settings differ"; status=1
fi

# Must-fail control: a different sphere radius must change the cell set.
c=13-topoSet-sphere
rm -rf "${WORK:?}/control"; mkdir -p "$WORK/control/data" "$WORK/control/x"
tar -C "$WORK/control/x" -xzf "$DATA/$c.tar.gz"
sed -i 's/radius 0.03;/radius 0.031;/' "$WORK/control/x/base/system/topoSetDict"
grep -q 'radius 0.031;' "$WORK/control/x/base/system/topoSetDict" || { echo "FAIL: control edit"; exit 1; }
tar -C "$WORK/control/x" -czf "$WORK/control/data/$c.tar.gz" .
if python3 "$HERE/utility_settings.py" check "$BUILD/vela" "$WORK/control/data" "$WORK/control/run" > "$WORK/control.log" 2>&1; then
    echo "FAILED: must-fail control (sphere radius 0.031) passed"; status=1
else
    echo "PASS: must-fail control (sphere radius 0.031) fails"
fi
exit $status

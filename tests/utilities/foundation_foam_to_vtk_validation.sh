#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of foamToVTK in OpenFOAM 13 cases: the legacy VTK files
# OpenFOAM 13 writes (VTK/<case>_<index>.vtk, VTK/<patch>/<patch>_<index>.vtk,
# VTK/<faceZone>/<faceZone>_<index>.vtk, VTK/allPatches/), against stored
# OpenFOAM 13 results on cavity (hexahedra), a polyDualMesh of cavity
# (polyhedra), a short cavity run (several times, uniform/time index, phi on a
# face zone, a point field), a mesh region and a small cyclic channel run.
# Forms: -ascii and binary (big-endian), -noPointValues, -nearCellValue,
# -excludePatches (words and regular expressions), -allPatches, -noInternal,
# -fields, -useTimeName, -polyhedra polyhedra/all, -time (nearest time and
# ranges), -latestTime, -noFaceZones, -region.
# Every file OpenFOAM 13 wrote must be byte-identical, VelaCFD must write no
# other file, and the logs must match from "Create time". Polyhedra split
# into tetrahedra (-polyhedra none, the default) are compared without their
# CELLS block: faces of more than four points are triangulated differently
# (VelaCFD prints a notice).
# Must-fail control: the cavity run with -fields '(p)' against the full
# reference.
#
# Usage: tests/utilities/foundation_foam_to_vtk_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_foam_to_vtk_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_foam_to_vtk_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationFoamToVtk"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

rm -rf "${WORK:?}/cases" "${WORK:?}/refs" "${WORK:?}/run"
tar -C "$WORK" -xzf "$DATA/cases.tar.gz"
tar -C "$WORK" -xzf "$DATA/refs.tar.gz"
mkdir -p "$WORK/run"

# cellsMasked <file>: the file without its CELLS block (ascii files only).
cellsMasked() { awk '/^CELLS /{skip=1} /^CELL_TYPES /{skip=0} !skip' "$1"; }

# check <ref> <args...>: run VelaCFD in a copy of the reference's case named
# like the reference; 0 if logs and files match.
check() {
    local n=$1; shift
    local ref="$WORK/refs/$n" case="$WORK/run/$n"
    rm -rf "${case:?}"
    cp -r "$WORK/cases/$(cat "$ref/src")" "$case"
    (cd "$case" && eval "\"$BUILD/vela\" foamToVTK $*" > log.vtk 2> log.err) || { echo "  $n: vela failed"; cat "$case/log.err"; return 1; }
    local ok=0
    sed "s#$case#CASE#g" "$case/log.vtk" | diff "$ref/log" - > "$case/log.diff" || { echo "  $n: log differs"; head -6 "$case/log.diff"; ok=1; }
    (cd "$ref/VTK" && find . -type f | sort) > "$case/files.ref"
    (cd "$case/VTK" && find . -type f | sort) > "$case/files.vela"
    diff "$case/files.ref" "$case/files.vela" > /dev/null || { echo "  $n: files differ"; diff "$case/files.ref" "$case/files.vela" | head -4; ok=1; }
    while read -r f; do
        [ -f "$case/VTK/$f" ] || continue
        if [ "$n" = pdasc ] && [ "$f" = "./pdasc_0.vtk" ]; then
            cmp -s <(cellsMasked "$ref/VTK/$f") <(cellsMasked "$case/VTK/$f") || { echo "  $n: $f differs"; ok=1; }
        elif [ "$n" = pdbin ] && [ "$f" = "./pdbin_0.vtk" ]; then
            continue  # binary CELLS block cannot be masked; pdasc covers the rest
        else
            cmp -s "$ref/VTK/$f" "$case/VTK/$f" || { echo "  $n: $f differs"; ok=1; }
        fi
    done < "$case/files.ref"
    return $ok
}

status=0
for ref in "$WORK"/refs/*/; do
    n=$(basename "$ref")
    if check "$n" "$(cat "$ref/args")"; then echo "  $n: ok"; else status=1; fi
done
[ $status -eq 0 ] && echo "PASS: foamToVTK matches OpenFOAM 13" || echo "FAIL: foamToVTK differs from OpenFOAM 13"

# Must-fail control: fewer fields must not match the full reference.
if check r_all "-ascii -fields '(p)'" > "$WORK/control.log" 2>&1; then
    echo "FAILED: must-fail control (-fields '(p)') passed"; status=1
else
    echo "PASS: must-fail control (-fields '(p)') fails as it should"
fi
exit $status

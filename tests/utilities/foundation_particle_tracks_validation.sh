#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# particleTracks in an OpenFOAM 13 case (verticalChannel's Allrun step):
# system/particleTracksDict (cloudName, sampleFrequency, maxPositions,
# setFormat raw), clouds stored as OpenFOAM 13 writes them (barycentric
# positions of class IOPosition) at three times, parcels from two origin
# processors leaving and injected later. VTK/tracks.xy must be identical to
# OpenFOAM 13's (stored gzipped in tests/utilities/data/
# foundationParticleTracks; CI has no OpenFOAM 13). steadyParticleTracks:
# system/steadyParticleTracksDict (cloudName, fields, one of them missing)
# on a cloudTracks cloud with several samples per parcel, ages out of
# order; VTK/0.3/particleTracks.vtk must be identical too.
# Must-fail control: the parcels of the last time moved must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation_particle_tracks_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_particle_tracks_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_particle_tracks_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REFDIR="$HERE/data/foundationParticleTracks"
FILES="tracks.xy 0.3/particleTracks.vtk"
MAKE="$HERE/make_foundation_particle_tracks_case.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

mkcase() {  # dir shift
    rm -rf "$1"
    python3 "$MAKE" "$1" mesh
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    python3 "$MAKE" "$1" clouds "$2"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v particleTracks >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    mkcase "$WORK/ref" 0
    (cd "$WORK/ref" && particleTracks > log.particleTracks 2>&1 && steadyParticleTracks > log.steady 2>&1)
    rm -rf "${REFDIR:?}"; mkdir -p "$REFDIR/0.3"
    for f in $FILES; do gzip -9n -c "$WORK/ref/VTK/$f" > "$REFDIR/$f.gz"; done
    echo "reference written to $REFDIR"
    exit 0
fi

run() {  # case
    (cd "$1" && "$BUILD/vela" particleTracks > log.particleTracks 2>&1 &&
        "$BUILD/vela" steadyParticleTracks > log.steady 2>&1)
}
compare() {  # case -> 0 when every file matches
    local r=0 f
    for f in $FILES; do
        if cmp -s <(gunzip -c "$REFDIR/$f.gz") "$1/VTK/$f"; then
            echo "  $f identical to OpenFOAM 13's"
        else
            echo "  $f differs from OpenFOAM 13's"; r=1
        fi
    done
    return $r
}

fail=0
mkcase "$WORK/case" 0
run "$WORK/case" || { echo "vela failed"; tail -5 "$WORK/case"/log.*; exit 1; }
if compare "$WORK/case"; then echo "PASS"; else echo "FAIL"; fail=1; fi

echo "== must-fail control (parcels of the last time moved)"
mkcase "$WORK/control" 0.3
run "$WORK/control" || true
if compare "$WORK/control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the positions"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== foundationParticleTracks validation: PASS"; else echo "== foundationParticleTracks validation: FAIL"; exit 1; fi

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's VoFClouds fvModel (a thermoCloud in a
# compressibleVoF region of a foamMultiRun case, on the air phase's thermo)
# with the film taking both the cloud's parcels (cloudFilmTransfer absorb,
# filmCloudTransfer) and giving liquid back to the VoF region
# (filmVoFTransfer, VoFFilmTransfer), against stored OpenFOAM 13 results.
# The case is a small 3-D box after multiRegion/film/cylinderVoF: the film
# on the floor (extruded by extrudeToRegionMesh, stored with the
# reference), 3 mm thick from the start so that it transfers to the VoF
# region from the first step, and parcels from a thermoLookupTableInjection
# (randomise, cellPoint U) falling onto it from step 9 on.
# 20 fixed steps of 2 ms, tight solvers: VoF and film fields agree to 1e-13
# and the parcels to 1e-14. Tolerances 1e-9.
# Must-fail controls: the injected mass flow 0.02 -> 0.021 kg/s, and cell
# instead of cellPoint interpolation of the carrier velocity.
# Restart: a run from OpenFOAM 13's written state at 0.02 s (its barycentric
# `positions`, the cloud's particleCount and injection state in uniform/)
# against OpenFOAM 13's own restarted run to 0.04 s.
#
# The tutorial's own injectors sit on an internal face plane (x = 0), where
# which cell's tetrahedron a parcel is tracked in is decided by round-off;
# the positions here are inside cells.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_vof_clouds_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_vof_clouds_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_vof_clouds_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationVoFClouds"
FIELDS="$HERE/../solvers/compare_fields.py"
CLOUD="$HERE/../lagrangian/compare_cloud.py"
TOL=${VELA_VOF_CLOUDS_TOL:-1e-9}
END=0.04
MID=0.02
FILM_NAMES="delta alpha U T"
VOF_NAMES="alpha.liquid U p_rgh T"
CLOUD_NAMES="U d T age nParticle origId origProcId"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

setUp() {  # dir [mDot] [U interpolation]
    local c=$1 mdot=${2:-0.02} ui=${3:-cellPoint}
    rm -rf "$c"
    cp -r "$REF/case" "$c"
    for r in VoF film; do
        mkdir -p "$c/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$c/constant/$r/polyMesh/$f"; done
    done
    sed -i "s/ 1000 0\.02 300 4200/ 1000 $mdot 300 4200/" "$c/constant/VoF/parcelInjectionProperties"
    sed -i "s/^\(\s*U\s\+\)cellPoint;/\1$ui;/" "$c/constant/VoF/cloudProperties"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref"
    (cd "$WORK/ref" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK/ref/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
    rm -rf "${REF:?}/VoF" "${REF:?}/film" "${REF:?}/cloud"
    mkdir -p "$REF/VoF" "$REF/film" "$REF/cloud"
    for f in $FILM_NAMES; do gzip -9 -n -c "$WORK/ref/$END/film/$f" > "$REF/film/$f.gz"; done
    for f in $VOF_NAMES; do gzip -9 -n -c "$WORK/ref/$END/VoF/$f" > "$REF/VoF/$f.gz"; done
    for f in $CLOUD_NAMES; do
        gzip -9 -n -c "$WORK/ref/$END/VoF/lagrangian/cloud/$f" > "$REF/cloud/$f.gz"
    done
    # The restart: OpenFOAM 13 from its own 0.02 state.
    setUp "$WORK/refRestart"
    cp -r "$WORK/ref/$MID" "$WORK/refRestart/"
    sed -i 's/^startFrom .*/startFrom latestTime;/' "$WORK/refRestart/system/controlDict"
    (cd "$WORK/refRestart" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK/refRestart/log.foamMultiRun"; echo "OpenFOAM restart failed"; exit 1; }
    rm -rf "${REF:?}/restart"
    mkdir -p "$REF/restart/VoF" "$REF/restart/film" "$REF/restart/cloud"
    tar -C "$WORK/ref" -czf "$REF/restart/start.tar.gz" --owner=0 --group=0 --numeric-owner --mtime=@0 "$MID"
    for f in $FILM_NAMES; do gzip -9 -n -c "$WORK/refRestart/$END/film/$f" > "$REF/restart/film/$f.gz"; done
    for f in $VOF_NAMES; do gzip -9 -n -c "$WORK/refRestart/$END/VoF/$f" > "$REF/restart/VoF/$f.gz"; done
    for f in $CLOUD_NAMES; do
        gzip -9 -n -c "$WORK/refRestart/$END/VoF/lagrangian/cloud/$f" > "$REF/restart/cloud/$f.gz"
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && VELA_SOLVER_SELECTION=exact "$BUILD/vela" > log.vela 2>&1) ||
        { tail -n 20 "$1/log.vela"; exit 1; }
}

compare() {  # dir [reference]
    local r=${2:-$WORK/reference}
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/film" "$r/film" "$TOL" $FILM_NAMES &&
        python3 "$FIELDS" "$1/$END/VoF" "$r/VoF" "$TOL" $VOF_NAMES &&
        python3 "$CLOUD" "$r/cloud" "$1/$END/VoF/lagrangian/cloud" "$TOL" U,d,T,age,nParticle
}

unpackReference() {  # stored dir, work dir
    rm -rf "$2"
    for r in VoF film cloud; do mkdir -p "$2/$r"; done
    for f in $FILM_NAMES; do gunzip -c "$1/film/$f.gz" > "$2/film/$f"; done
    for f in $VOF_NAMES; do gunzip -c "$1/VoF/$f.gz" > "$2/VoF/$f"; done
    for f in $CLOUD_NAMES; do gunzip -c "$1/cloud/$f.gz" > "$2/cloud/$f"; done
}

unpackReference "$REF" "$WORK/reference"
unpackReference "$REF/restart" "$WORK/referenceRestart"
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS VoF clouds"; else echo "FAIL VoF clouds"; fail=1; fi
setUp "$WORK/restart"
tar -C "$WORK/restart" -xzf "$REF/restart/start.tar.gz"
sed -i 's/^startFrom .*/startFrom latestTime;/' "$WORK/restart/system/controlDict"
runVela "$WORK/restart"
if compare "$WORK/restart" "$WORK/referenceRestart"; then
    echo "PASS VoF clouds restart from OpenFOAM 13's state"
else
    echo "FAIL VoF clouds restart from OpenFOAM 13's state"; fail=1
fi
for ctl in "0.021 cellPoint injected mass flow 0.021" "0.02 cell cell interpolation of U"; do
    set -- $ctl
    setUp "$WORK/control" "$1" "$2"
    runVela "$WORK/control"
    if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
        cat "$WORK/control/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the change (${*:3})"; fail=1
    else
        echo "PASS must-fail control (${*:3})"
    fi
done
[ "$fail" = 0 ] && echo "== foundation VoF clouds validation: PASS" ||
    { echo "== foundation VoF clouds validation: FAIL"; exit 1; }

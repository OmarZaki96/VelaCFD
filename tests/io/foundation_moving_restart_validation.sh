#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 13 user's moving mesh with backward time
# stepping, decomposed, stopped, restarted and reconstructed
# (data/foundationMovingRestart/case): a closed 2-D box whose whole mesh
# oscillates in rotation (solidBody oscillatingRotatingMotion, cellZone all),
# movingWallVelocity walls, laminar incompressibleFluid, correctPhi, backward
# ddt. Vela runs blockMesh, decomposePar (2), the solver to 0.2 s on 2
# processes, endTime raised to 0.4 with foamDictionary, the restart and
# reconstructPar; the result is compared with OpenFOAM 13's serial run
# stopped and restarted at 0.2 s (its decomposed run agrees with it to 2e-13).
# Two things are checked:
#  - OpenFOAM 13 runs backward from the first step of a moving mesh, before
#    the face velocity Uf has an old-old level: Vela read past the end of an
#    empty array there and crashed.
#  - OpenFOAM 13 keeps no old level of the mesh flux across a restart, so the
#    first restarted step takes the moved mesh's own flux as the old one in
#    the backward mesh flux (movingWallVelocity, makeRelative). Vela used the
#    written flux of the step before and carried on as if never stopped: 2%
#    off near the walls after one step, 2e-4 by 0.4 s, silently.
# Vela and OpenFOAM 13 agree to about 4e-13 in U and 1e-10 in p; tolerance
# 1e-9. Must-fail control: amplitude 30 -> 30.01 degrees.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_moving_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_moving_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_moving_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationMovingRestart"
REF="$DATA/reference"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_MOVING_RESTART_TOL:-1e-9}
MID=0.2
END=0.4
NAMES="U p"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS
export OMP_NUM_THREADS=1

setUp() {  # dir amplitude
    rm -rf "$1"; cp -r "$DATA/case" "$1"
    sed -i "s/amplitude (0 0 30);/amplitude (0 0 $2);/" "$1/constant/dynamicMeshDict"
    grep -q "amplitude (0 0 $2);" "$1/constant/dynamicMeshDict" || { echo "cannot set amplitude"; exit 1; }
    sed -i "s/endTime $END;/endTime $MID;/" "$1/system/controlDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 30
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.run1 2>&1 &&
        foamDictionary -entry endTime -set $END system/controlDict > /dev/null &&
        foamRun > log.run2 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

command -v mpirun > /dev/null || { echo "SKIP: no mpirun"; exit 0; }
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"

runVela() {  # dir
    (cd "$1" &&
        "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 "$BUILD/vela" -parallel > log.run1 2>&1 &&
        "$BUILD/vela" foamDictionary -entry endTime -set $END system/controlDict > /dev/null &&
        $MPIRUN -np 2 "$BUILD/vela" -parallel > log.run2 2>&1 &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
fail=0
setUp "$WORK/case" 30
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS decomposed rotating box, restarted and reconstructed"
else
    echo "FAIL decomposed rotating box, restarted and reconstructed"; fail=1
fi
setUp "$WORK/control" 30.01
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the amplitude"; fail=1
else
    echo "PASS must-fail control (amplitude 30 -> 30.01)"
fi
[ "$fail" = 0 ] && echo "== foundation moving restart validation: PASS" ||
    { echo "== foundation moving restart validation: FAIL"; exit 1; }

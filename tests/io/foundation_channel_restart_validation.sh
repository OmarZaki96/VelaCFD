#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a decomposed restart with start-time files read from
# each processor's own time directory, on an OpenFOAM 13 user's periodic
# channel (data/foundationChannelRestart/case): cyclic in x and z, walls in
# y, kOmegaSST, a meanVelocityForce fvConstraint, backward ddt, adjustable
# time step, fieldAverage and wallShearStress. Vela runs blockMesh,
# decomposePar (2), the solver to 0.15 s on 2 processes, endTime raised to
# 0.3 with foamDictionary, the restart and reconstructPar; the result is
# compared with OpenFOAM 13 run the same way (decomposed on 2, restarted at
# 0.15, reconstructed). (OpenFOAM 13's decomposed run differs from its
# serial run by 5e-5 here; it reads the processor values of U from the
# restart files, and Vela does the same.)
# The restart must read the pressure gradient from
# processorN/<time>/uniform/<name>Properties, as OpenFOAM does: Vela read it
# from <case>/<time>, which a decomposed run does not have, and restarted
# from a zero gradient (U 5e-9 off by 0.5 s, silently). (p is zero to round-off here: not compared.)
# Vela and OpenFOAM 13 agree to about 1e-12; tolerance 1e-10.
# Must-fail control: Ubar 1 -> 1.0001.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_channel_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_channel_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_channel_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationChannelRestart"
REF="$DATA/reference"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_CHANNEL_RESTART_TOL:-1e-10}
MID=0.15
END=0.3
NAMES="U k omega nut UMean"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS
export OMP_NUM_THREADS=1

setUp() {  # dir Ubar
    rm -rf "$1"; cp -r "$DATA/case" "$1"
    sed -i "s/Ubar (1 0 0);/Ubar ($2 0 0);/" "$1/system/fvConstraints"
    grep -q "Ubar ($2 0 0);" "$1/system/fvConstraints" || { echo "cannot set Ubar"; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 1
    (cd "$WORK/ref" && sed -i "s/endTime $END;/endTime $MID;/" system/controlDict &&
        blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        mpirun --oversubscribe -np 2 foamRun -parallel > log.run1 2>&1 &&
        foamDictionary -entry endTime -set $END system/controlDict > /dev/null &&
        mpirun --oversubscribe -np 2 foamRun -parallel > log.run2 2>&1 &&
        reconstructPar > log.reconstructPar 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

command -v mpirun > /dev/null || { echo "SKIP: no mpirun"; exit 0; }
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"

runVela() {  # dir
    (cd "$1" && sed -i "s/endTime $END;/endTime $MID;/" system/controlDict &&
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
setUp "$WORK/case" 1
runVela "$WORK/case"
if grep -q "Initial pressure gradient" "$WORK/case/log.run2"; then
    echo "PASS the restart read the pressure gradient"
else
    echo "FAIL the restart did not read the pressure gradient"; fail=1
fi
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS decomposed channel, restarted and reconstructed"
else
    echo "FAIL decomposed channel, restarted and reconstructed"; fail=1
fi
setUp "$WORK/control" 1.0001
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see Ubar"; fail=1
else
    echo "PASS must-fail control (Ubar 1 -> 1.0001)"
fi
[ "$fail" = 0 ] && echo "== foundation channel restart validation: PASS" ||
    { echo "== foundation channel restart validation: FAIL"; exit 1; }

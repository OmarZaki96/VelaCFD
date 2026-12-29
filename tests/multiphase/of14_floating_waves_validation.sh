#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14 incompressibleVoF/floatingObjectWaves on a
# coarse mesh (blockMesh 20 x 20 x 15, then the tutorial's refineMesh and
# subsetMesh, OpenFOAM 14's, stored): a rigidBodyMotion floating body with
# the exterior point motion, waves forced by a waveForcing fvModel, start
# fields from the waveAlpha and waveVelocity field functions. 2 steps of
# 0.01 s, solvers to 1e-14 with no relTol, against stored OpenFOAM 14 results.
# OpenFOAM finds a mesh's tet decomposition (polyMesh::tetBasePtIs) once,
# here for the start field functions on the mesh as read, and keeps it
# while the points move: the wave forcing's cut cells at the surface use it
# after every move. Taking it from the moved mesh instead put U 1.3e-4
# (relative to the largest velocity) off; matched: 6e-10. Tolerance 1e-8
# relative to the largest value.
# Must-fail control: the forcing's lambdaCoeff 5 -> 5.5.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference
# (from the stored case).
#
# Usage: tests/multiphase/of14_floating_waves_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_floating_waves_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_floating_waves_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14FloatingWaves"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_FLOATING_WAVES_TOL:-1e-8}
END=0.02
NAMES="U p_rgh alpha.water"
# OpenFOAM's natural-order DILU/DIC and its solvers as written.
export VELA_NATURAL_DIC=1 VELA_SOLVER_SELECTION=exact
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

setUp() {  # dir [lambdaCoeff]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tar.gz" -C "$1"
    if [ -n "${2:-}" ]; then
        sed -i "s/lambdaCoeff         5;/lambdaCoeff         $2;/" "$1/constant/fvModels"
        grep -q "lambdaCoeff         $2;" "$1/constant/fvModels" || { echo "setUp: no lambdaCoeff"; exit 1; }
    fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref"
    (cd "$WORK/ref" && foamRun > log.foamRun 2>&1) || { tail -n 20 "$WORK/ref/log.foamRun"; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$DATA/$f.gz"; done
    echo "reference written to $DATA (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
rm -rf "$WORK/reference"
mkdir -p "$WORK/reference"
for f in $NAMES; do gunzip -c "$DATA/$f.gz" > "$WORK/reference/$f"; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
    if grep -q "unsupported \[" "$1/log.vela"; then grep "unsupported \[" "$1/log.vela"; exit 1; fi
    # Every setting is read: the body's rho too, which only the #calc of its
    # mass uses (the OpenFOAM 14 mover is read again in its OpenFOAM 13 form).
    if grep -q "notice \[unread\]" "$1/log.vela"; then grep "notice \[unread\]" "$1/log.vela"; exit 1; fi
}

fail=0
setUp "$WORK/case"
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$WORK/reference" "$TOL" $NAMES; then
    echo "PASS floatingObjectWaves (coarse), 2 steps"
else
    echo "FAIL floatingObjectWaves (coarse), 2 steps"; fail=1
fi
setUp "$WORK/control" 5.5
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$WORK/reference" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (lambdaCoeff 5 -> 5.5)"
fi
[ "$fail" = 0 ] && echo "== OpenFOAM 14 floating object waves validation: PASS" ||
    { echo "== OpenFOAM 14 floating object waves validation: FAIL"; exit 1; }

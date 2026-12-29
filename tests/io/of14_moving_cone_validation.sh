#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's incompressibleFluid movingCone tutorial
# (its blockMesh mesh, stored, without the meshToMesh topology changer, which
# first acts at 1.5 ms) against stored OpenFOAM 14 results: a cone pushed
# through a wedge (axisymmetric) mesh by velocityComponentLaplacian, two steps
# with tight solver tolerances.
# The motion moves the wedge points out of their planes by about 1e-11 m.
# OpenFOAM computes a wedge's transforms when the mesh is built
# (wedgePolyPatch::calcGeometry) and keeps them while the points move; working
# them out again after each move changes U's wedge coefficients and p by 1e-7.
# Must-fail control: nu 1e-5 -> 1.0001e-5.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference
# (from the stored case).
#
# Usage: tests/io/of14_moving_cone_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_moving_cone_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_moving_cone_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14MovingCone"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_MOVING_CONE_TOL:-1e-10}
END=1e-05
NAMES="U p phi Uf"
# OpenFOAM's natural-order DILU/DIC and its solvers as written.
export VELA_NATURAL_DIC=1 VELA_SOLVER_SELECTION=exact
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

setUp() {  # dir [nu]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tar.gz" -C "$1"
    if [ -n "${2:-}" ]; then
        sed -i "s/^nu .*/nu      $2;/" "$1/constant/physicalProperties"
        grep -q "^nu      $2;" "$1/constant/physicalProperties" || { echo "setUp: no nu"; exit 1; }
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
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

fail=0
setUp "$WORK/case"
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$WORK/reference" "$TOL" $NAMES; then
    echo "PASS movingCone, 2 steps"
else
    echo "FAIL movingCone, 2 steps"; fail=1
fi
setUp "$WORK/control" 1.0001e-05
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$WORK/reference" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (nu 1e-5 -> 1.0001e-5)"
fi
[ "$fail" = 0 ] && echo "== OpenFOAM 14 moving cone validation: PASS" ||
    { echo "== OpenFOAM 14 moving cone validation: FAIL"; exit 1; }

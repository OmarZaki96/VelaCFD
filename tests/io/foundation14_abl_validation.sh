#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's atmospheric boundary layer conditions:
# the atmosphericBoundaryLayerVelocity, ...TurbulentKineticEnergy and
# ...TurbulentEpsilon patch conditions (inletOutlet towards the layer's
# log-law profile on the patch faces, constant/atmosphericBoundaryLayer-
# Properties) and nutAtmosphericBoundaryLayerWallFunction (the rough-wall
# law with the layer's z0, Cmu and kappa), against stored OpenFOAM 14
# results.
# The case is incompressibleFluid/turbineSiting on its blockMesh mesh (no
# snappyHexMesh terrain or turbines; the bottom patch renamed terrain), 3
# simpleFoam iterations with the linear solvers converged to 1e-14,
# serial and decomposed on 2 processors (Vela's decomposePar, so the
# processor fields go through the same conditions). Tolerance 1e-9 (each
# field relative to its largest value; p relative to its range).
# Must-fail control: Uref 10 -> 10.5 m/s.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation14_abl_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation14_abl_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation14_abl_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundation14Abl"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_ABL_TOL:-1e-9}
END=3
NAMES="U k epsilon nut p"
unset VELA_V1912_FORMS
export VELA_NATURAL_DIC=1
export VELA_SOLVER_SELECTION=exact
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

setUp() {  # dir [Uref]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tar.gz" -C "$1"
    if [ -n "${2:-}" ]; then
        sed -i "s/^Uref            10.0;/Uref            $2;/" "$1/constant/atmosphericBoundaryLayerProperties"
        grep -q "^Uref            $2;" "$1/constant/atmosphericBoundaryLayerProperties" || { echo "setUp: no Uref"; exit 1; }
    fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK/ref/log.foamRun"; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$DATA/$f.gz"; done
    echo "reference written to $DATA (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
rm -rf "$WORK/reference"
mkdir -p "$WORK/reference"
for f in $NAMES; do gunzip -c "$DATA/$f.gz" > "$WORK/reference/$f"; done

run() {  # dir [np]
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$1/log.blockMesh"; exit 1; }
    if [ -n "${2:-}" ]; then
        (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { tail -n 20 "$1/log.decomposePar"; exit 1; }
        (cd "$1" && mpirun --allow-run-as-root --oversubscribe -np "$2" "$BUILD/vela" -parallel > log.vela 2>&1) ||
            { tail -n 20 "$1/log.vela"; exit 1; }
        (cd "$1" && "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { tail -n 20 "$1/log.reconstructPar"; exit 1; }
    else
        (cd "$1" && "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
    fi
    if grep -q "unsupported \[" "$1/log.vela"; then grep "unsupported \[" "$1/log.vela"; exit 1; fi
}

compare() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END" "$WORK/reference" "$TOL" $NAMES
}

fail=0
setUp "$WORK/case"
run "$WORK/case"
if compare "$WORK/case"; then echo "PASS turbineSiting boundary layer, serial"; else
    echo "FAIL turbineSiting boundary layer, serial"; fail=1; fi
if command -v mpirun > /dev/null; then
    setUp "$WORK/par"
    run "$WORK/par" 2
    if compare "$WORK/par"; then echo "PASS turbineSiting boundary layer, 2 processors"; else
        echo "FAIL turbineSiting boundary layer, 2 processors"; fail=1; fi
fi
setUp "$WORK/control" 10.5
run "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (Uref 10 -> 10.5)"
fi
[ "$fail" = 0 ] && echo "== foundation14 ABL validation: PASS" ||
    { echo "== foundation14 ABL validation: FAIL"; exit 1; }

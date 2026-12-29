#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's incompressibleVoF sloshingTank2D3DoF
# tutorial (stored, tight solver tolerances) against stored OpenFOAM 14
# results: a tank moved by multiMotion, three alpha sub-cycles, two steps.
# OpenFOAM 13/14 keep the time-weighted sum of the sub-cycles' alpha fluxes as
# alphaPhi.water (v1912 interFoam keeps the last sub-cycle's), so the written
# alphaPhi.water and the next step's old alpha flux are that sum.
# Must-fail control: 2 alpha sub-cycles instead of 3.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference
# (from the stored case).
#
# Usage: tests/io/of14_sloshing_tank_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_sloshing_tank_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_sloshing_tank_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14SloshingTank"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_SLOSHING_TANK_TOL:-1e-10}
END=0.02
NAMES="U p_rgh alpha.water alphaPhi.water"
# OpenFOAM's natural-order DILU/DIC and its solvers as written.
export VELA_NATURAL_DIC=1 VELA_SOLVER_SELECTION=exact
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

setUp() {  # dir [nSubCycles]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tar.gz" -C "$1"
    if [ -n "${2:-}" ]; then
        sed -i "s/^\( *nSubCycles *\)3;/\1$2;/" "$1/system/fvSolution"
        grep -q "nSubCycles *$2;" "$1/system/fvSolution" || { echo "setUp: no nSubCycles"; exit 1; }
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
    echo "PASS sloshingTank2D3DoF, 2 steps"
else
    echo "FAIL sloshingTank2D3DoF, 2 steps"; fail=1
fi
setUp "$WORK/control" 2
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$WORK/reference" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (2 alpha sub-cycles instead of 3)"
fi
[ "$fail" = 0 ] && echo "== OpenFOAM 14 sloshing tank validation: PASS" ||
    { echo "== OpenFOAM 14 sloshing tank validation: FAIL"; exit 1; }

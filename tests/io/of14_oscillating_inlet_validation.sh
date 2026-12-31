#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's oscillatingInlet tutorial on a coarse mesh
# (blockMesh 20 x 10 and 20 x 24, then createNonConformalCouples nonCouple1
# nonCouple2, both stored from OpenFOAM 14) against stored OpenFOAM 14
# results: the inlet channel slides on an oscillatingLinearMotion solidBody
# mover across a non-conformal couple, realizableKE turbulence, one step with
# tight solver tolerances.
# realizableKE's Cmu divides by |S| S2 + SMALL, and OpenFOAM 13 and 14 use
# SMALL = DBL_EPSILON (v1912: 1e-15). Where the strain is weak, as in the
# outlet cells here (sqrt(6) W near -1), v1912's SMALL moves nut by 1.5e-7.
# Must-fail control: realizableKE A0 4 -> 4.0001.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference
# (from the stored case).
#
# Usage: tests/io/of14_oscillating_inlet_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_oscillating_inlet_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_oscillating_inlet_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14OscillatingInlet"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_OSCILLATING_INLET_TOL:-1e-10}
END=0.005
NAMES="U p k epsilon nut"
# OpenFOAM's natural-order DILU/DIC and its solvers as written.
export VELA_NATURAL_DIC=1 VELA_SOLVER_SELECTION=exact
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

setUp() {  # dir [A0]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tar.gz" -C "$1"
    if [ -n "${2:-}" ]; then
        sed -i "s/^    turbulence      on;/    turbulence      on;\n    realizableKECoeffs { A0 $2; }/" "$1/constant/momentumTransport"
        grep -q "A0 $2;" "$1/constant/momentumTransport" || { echo "setUp: no A0"; exit 1; }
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
    echo "PASS oscillatingInlet (coarse), 1 step"
else
    echo "FAIL oscillatingInlet (coarse), 1 step"; fail=1
fi
setUp "$WORK/control" 4.0001
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$WORK/reference" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (A0 4 -> 4.0001)"
fi
[ "$fail" = 0 ] && echo "== OpenFOAM 14 oscillating inlet validation: PASS" ||
    { echo "== OpenFOAM 14 oscillating inlet validation: FAIL"; exit 1; }

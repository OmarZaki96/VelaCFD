#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the ISAT chemistry table (tabulation method ISAT) of
# OpenFOAM 13 and 14 cases, against stored OpenFOAM 13 and OpenFOAM 14
# results. The table is VelaCFD's own, written from S.B. Pope, Combust. Theory
# Modelling 1 (1997) 41-63, with the record keeping measured by running
# OpenFOAM on cases like these. OpenFOAM writes what the table did in every
# cell (TabulationResults: added a record, grew one, retrieved), so the gate
# compares the decisions one by one, every step, and then the fields.
# Runs (rows of cells, each with its own state; foundation_isat_case.py), each
# as an OpenFOAM 13 and as an OpenFOAM 14 case:
#   grow: a burning hydrogen/carbon monoxide mixture; growth, its limit, the
#     error test and the cutting planes.
#   turnover: unreactive mixtures that diffuse; records that expire or wear
#     out, a table that fills up, and balancing of the tree.
#   reduced: with DAC mechanism reduction; records that take up new species.
#   localstep: local time stepping; ellipsoids tilted towards deltaT.
# Every decision must be the same, and the fields agree to the ODE solver's
# reach, 1e-4 of their largest value (seulex's step choices can turn on
# round-off).
# Must-fail control: one more growth allowed per record.
#
# MAKE_REFERENCE=13 (or 14) with that OpenFOAM sourced rewrites its stored
# results.
#
# Usage: tests/io/foundation_isat_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_isat_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_isat_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationIsat"
CASE="$HERE/foundation_isat_case.py"
TOL=${VELA_ISAT_TOL:-1e-4}
RUNS="grow turnover reduced localstep"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    mkdir -p "$DATA"
    for run in $RUNS; do
        c="$WORK/ref-$run$MAKE_REFERENCE"
        python3 "$CASE" make "$run" "$MAKE_REFERENCE" "$c"
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
        python3 "$CASE" store "$c" "$DATA/$run$MAKE_REFERENCE.json.gz"
    done
    echo "references of OpenFOAM $MAKE_REFERENCE written to $DATA"
    exit 0
fi
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
for version in 13 14; do
    for run in $RUNS; do
        c="$WORK/$run$version"
        python3 "$CASE" make "$run" "$version" "$c"
        runVela "$c"
        if python3 "$CASE" compare "$c" "$DATA/$run$version.json.gz" "$TOL"; then
            echo "PASS $run (OpenFOAM $version)"
        else
            echo "FAIL $run (OpenFOAM $version)"; fail=1
        fi
    done
done

c="$WORK/control"
python3 "$CASE" make grow 13 "$c" control
runVela "$c"
if python3 "$CASE" compare "$c" "$DATA/grow13.json.gz" "$TOL" > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"
    echo "must-fail control PASSED: the comparison cannot see one more growth per record"; fail=1
else
    echo "PASS must-fail control (one more growth per record)"
fi

[ "$fail" = 0 ] && echo "== foundation ISAT (OpenFOAM 13 and 14 chemistry table) validation: PASS" ||
    { echo "== foundation ISAT (OpenFOAM 13 and 14 chemistry table) validation: FAIL"; exit 1; }

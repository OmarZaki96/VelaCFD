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
#   reduced<method>: the same with DRG, DRGEP, PFA, EFA and DAC's automaticSIS.
#   looseode: a loose ODE tolerance, where OpenFOAM 14's seulex takes other
#     steps than OpenFOAM 13's (0.2% apart at relTol 1e-2).
#   localstep: local time stepping; ellipsoids tilted towards deltaT.
# Every decision must be the same, and the fields agree to 1e-7 of their
# largest value.
# Must-fail control: one more growth allowed per record.
#
# MAKE_REFERENCE=13 (or 14) with that OpenFOAM sourced rewrites its stored
# results.
#
# VELA_ISAT_SPEED=1 also times the table against direct chemistry on a methane
# flame (foundation_isat_speed.py; VELA_CHEMKIN_DIR holds the mechanism, else
# it is taken from Ubuntu's openfoam-examples package). It judges nothing.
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
TOL=${VELA_ISAT_TOL:-1e-7}
RUNS="grow turnover reduced reducedDRG reducedDRGEP reducedPFA reducedEFA reducedautomaticSIS looseode localstep"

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

if [ "${VELA_ISAT_SPEED:-0}" = 1 ]; then
    if [ -z "${VELA_CHEMKIN_DIR:-}" ]; then
        mkdir -p "$WORK/examples"
        (cd "$WORK/examples" && apt-get download openfoam-examples > log.apt 2>&1 && dpkg-deb -x openfoam-examples*.deb .) ||
            { cat "$WORK/examples/log.apt"; exit 1; }
        VELA_CHEMKIN_DIR=$(dirname "$(find "$WORK/examples" -path '*DLR_A_LTS/chemkin/grimech30.dat*' | head -n 1)")
        if [ -f "$VELA_CHEMKIN_DIR/grimech30.dat.gz" ]; then gunzip "$VELA_CHEMKIN_DIR"/*.gz; fi
    fi
    MODES="ISAT-serial ISAT ISAT+DAC-serial ISAT+DAC"
    python3 "$HERE/foundation_isat_speed.py" "$BUILD/vela" "$VELA_CHEMKIN_DIR" "$WORK" 64 40 $MODES
    python3 "$HERE/foundation_isat_speed.py" "$BUILD/vela" "$VELA_CHEMKIN_DIR" "$WORK" 200 60 direct $MODES
    python3 "$HERE/foundation_isat_speed.py" "$BUILD/vela" "$VELA_CHEMKIN_DIR" "$WORK" 400 8 ISAT-serial ISAT
fi

[ "$fail" = 0 ] && echo "== foundation ISAT (OpenFOAM 13 and 14 chemistry table) validation: PASS" ||
    { echo "== foundation ISAT (OpenFOAM 13 and 14 chemistry table) validation: FAIL"; exit 1; }

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# interCondensatingEvaporatingFoam across a restart, against OpenFOAM
# v2412's own restart of condensatingVessel (5 steps from 5e-05 to 1e-04,
# adjustable time step). v2412 includes initCorrectPhi.H: at the start it
# runs CorrectPhi (rAUf 1, divU 0) on the read flux, whose divergence is the
# phase-change source, so a restart departs from the uninterrupted run by
# about 2.5e-2 in alpha and U (v1912 has no such step).
# Checks: Vela restarted from OpenFOAM's 5e-05 state vs OpenFOAM's restart
# (1e-8); the same restart on 2 processors (vela decomposePar of 5e-05,
# reconstructPar; the read rho must keep the ghost cells, a decomposed
# restart crashed before) vs OpenFOAM's serial restart (1e-7); must-fail
# control: the serial result against OpenFOAM's uninterrupted run (the
# correction must show).
# Reference: OpenFOAM v2412 output in tests/solvers/data/condensatingVesselRestart.
#
# Usage: tests/solvers/condensating_vessel_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "condensating_vessel_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: condensating_vessel_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/condensatingVesselRestart"
COMPARE="$HERE/compare_fields.py"
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact

rm -rf "${WORK:?}/ref" "$WORK/straight" "$WORK/case"
mkdir -p "$WORK/ref" "$WORK/straight"
tar -xzf "$REF/restart-0.0001.tar.gz" -C "$WORK/ref"
tar -xzf "$REF/straight-0.0001.tar.gz" -C "$WORK/straight"
tar -xzf "$REF/case.tar.gz" -C "$WORK"
(cd "$WORK/case" && "$VELA" > log.vela 2>&1) || { echo "vela failed"; tail -20 "$WORK/case/log.vela"; exit 1; }
grep -q "Solving for pcorr" "$WORK/case/log.vela" || { echo "no start-up pcorr solve in the log"; exit 1; }

fail=0
echo "== restart from OpenFOAM's state vs OpenFOAM's restart"
python3 "$COMPARE" "$WORK/ref" "$WORK/case/0.0001" 1e-8 alpha.liquid U T p_rgh phi || fail=1
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
if command -v mpirun > /dev/null; then
    echo "== the same restart on 2 processors vs OpenFOAM's serial restart"
    rm -rf "${WORK:?}/par"
    mkdir -p "$WORK/par"
    tar -xzf "$REF/case.tar.gz" -C "$WORK/par"
    c=$WORK/par/case
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); }' > "$c/system/decomposeParDict"
    if (cd "$c" && "$VELA" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 "$VELA" -parallel > log.vela 2>&1 < /dev/null &&
        "$VELA" reconstructPar > log.reconstructPar 2>&1); then
        python3 "$COMPARE" "$WORK/ref" "$c/0.0001" 1e-7 alpha.liquid U T p_rgh phi || fail=1
    else
        echo "decomposed restart failed"
        tail -5 "$c/log.vela"
        fail=1
    fi
fi
echo "== must-fail control: against OpenFOAM's uninterrupted run"
if python3 "$COMPARE" "$WORK/straight" "$WORK/case/0.0001" 1e-3 alpha.liquid U phi > "$WORK/straight.txt" 2>&1; then
    cat "$WORK/straight.txt"
    echo "must-fail control PASSED: the restart shows no start-up flux correction"
    fail=1
else
    echo "PASS must-fail control"
fi
[ $fail = 0 ] && echo "PASS interCondensatingEvaporatingFoam restart"
exit $fail

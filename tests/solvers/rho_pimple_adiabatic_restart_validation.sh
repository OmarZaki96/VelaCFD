#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# rhoPimpleAdiabaticFoam across a restart, against OpenFOAM v2412's own
# restart: rutlandVortex2D on a 45x20 mesh, backward ddt, 5 steps of 3.2e-5
# from 0.00016 to 0.00032. OpenFOAM reads T_0 (psi's old levels are
# 1/((Cp - Cv) T_0)) and phiByRho_0 (the old flux of ddtCorr(U, phiByRho)).
# Checks:
#  1. Vela restarted from OpenFOAM's 0.00016 state vs OpenFOAM's restart.
#  2. Vela straight to 0.00016, then restarted from its own state (so its
#     written T_0 and phiByRho_0), vs OpenFOAM's restart.
# Must-fail control: the restart without T_0 and phiByRho_0 (about 3e-4).
# Reference: OpenFOAM v2412 output in tests/solvers/data/rhoPimpleAdiabaticRestart.
#
# Usage: tests/solvers/rho_pimple_adiabatic_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "rho_pimple_adiabatic_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: rho_pimple_adiabatic_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/rhoPimpleAdiabaticRestart"
COMPARE="$HERE/compare_fields.py"
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact
FIELDS="U phi phiByRho rho T"
TOL=1e-11

rm -rf "${WORK:?}/ref"
mkdir -p "$WORK/ref"
tar -xzf "$REF/restart-0.00032.tar.gz" -C "$WORK/ref"

# setup <dir>: the case with OpenFOAM's 0 and 0.00016 directories
setup() {
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$REF/case.tar.gz" -C "$1"
}
run() { (cd "$1" && "$VELA" > "log.${2:-vela}" 2>&1) || { echo "vela failed in $1"; tail -20 "$1/log.${2:-vela}"; exit 1; }; }

fail=0
echo "== restart from OpenFOAM's state"
setup "$WORK/of"
run "$WORK/of/case"
python3 "$COMPARE" "$WORK/ref" "$WORK/of/case/0.00032" $TOL $FIELDS || fail=1

echo "== Vela straight to 0.00016, restarted from its own state"
setup "$WORK/self"
c=$WORK/self/case
rm -rf "${c:?}/0.00016"
sed -i 's/^startFrom .*/startFrom       startTime;/; s/^endTime .*/endTime         0.00016;/' "$c/system/controlDict"
run "$c" vela1
for f in T_0 phiByRho_0; do [ -f "$c/0.00016/$f" ] || { echo "Vela wrote no 0.00016/$f"; fail=1; }; done
sed -i 's/^startFrom .*/startFrom       latestTime;/; s/^endTime .*/endTime         0.00032;/' "$c/system/controlDict"
run "$c"
python3 "$COMPARE" "$WORK/ref" "$c/0.00032" 1e-9 $FIELDS || fail=1

echo "== must-fail control: restart without T_0 and phiByRho_0"
setup "$WORK/nostate"
rm -f "$WORK/nostate/case/0.00016/T_0" "$WORK/nostate/case/0.00016/phiByRho_0"
run "$WORK/nostate/case"
if python3 "$COMPARE" "$WORK/ref" "$WORK/nostate/case/0.00032" $TOL $FIELDS > "$WORK/nostate.txt" 2>&1; then
    cat "$WORK/nostate.txt"
    echo "must-fail control PASSED: the old levels make no difference"
    fail=1
else
    echo "PASS must-fail control"
fi
[ $fail = 0 ] && echo "PASS rhoPimpleAdiabaticFoam restart"
exit $fail

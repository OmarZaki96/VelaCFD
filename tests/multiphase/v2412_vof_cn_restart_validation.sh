#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a restart with a Crank-Nicolson ddt(rho,U) in the VOF
# solvers built on interFoam's momentum equation that keep their own field
# output: multiphaseInterFoam (damBreak4phase) and interIsoFoam (damBreak).
# OpenFOAM writes the Crank-Nicolson state of the momentum equation,
# ddt0(rho,U), at every write time and reads it back on a restart; these
# solvers used to neither write nor read it, so a restart started the
# Crank-Nicolson scheme again with a different result (p 23% off after two
# steps) and no warning.
#
# Each case is run 2 steps of 1e-3 s, then restarted from the written time
# for 2 more, ddtSchemes "default CrankNicolson 0.9", every linear solver
# converged to 1e-12 (the settings-sweep base cases). OpenFOAM v2412, which
# CI does not install, ran the same way; its fields at 0.004 are stored
# gzipped in tests/multiphase/data/v2412VofCnRestart with the cases (made by
# the v2412 VOF settings sweep, OpenFOAM v2412 restarting at 0.002).
# Checks: the written ddt0(rho,U) at 0.002, the restarted fields against
# OpenFOAM's; must-fail control: the restart without ddt0(rho,U) must differ.
#
# Usage: tests/multiphase/v2412_vof_cn_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_vof_cn_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_vof_cn_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412VofCnRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

declare -A CMP=([damBreak4phaseCN]="U p_rgh alpha.water alpha.oil alpha.mercury alpha.air"
    [interIsoDamBreakCN]="U p_rgh alpha.water")
CASES="damBreak4phaseCN interIsoDamBreakCN"

setc() {  # <case dir> <key> <value>
    sed -i -E "s/^( *$2 +)[^;]+;/\1$3;/" "$1/system/controlDict"
}

# runCase <name> <dir> <drop ddt0>: 2 steps, then a restart for 2 more.
runCase() {
    local n=$1 c=$2
    rm -rf "${c:?}"
    mkdir -p "$c"
    tar -xzf "$REF/$n.tar.gz" -C "$c" --strip-components=1
    setc "$c" endTime 0.002
    (cd "$c" && "$BUILD/vela" -strict > log.vela1 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela1"; exit 1; }
    if [ "$3" = drop ]; then
        rm -f "${c:?}/0.002/ddt0(rho,U)"
    fi
    setc "$c" endTime 0.004
    setc "$c" startFrom latestTime
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
}

fail=0
for n in $CASES; do
    ref="$WORK/$n.ref"
    rm -rf "${ref:?}"
    mkdir -p "$ref"
    for f in ${CMP[$n]}; do gunzip -c "$REF/$n.$f.gz" > "$ref/$f"; done
    c="$WORK/$n"
    runCase "$n" "$c" keep
    echo "== $n: restarted fields at 0.004 against OpenFOAM v2412"
    if [ -f "$c/0.002/ddt0(rho,U)" ]; then
        echo "  ddt0(rho,U) written at 0.002"
    else
        echo "  ddt0(rho,U) not written at 0.002  FAILED"
        fail=1
    fi
    python3 "$FIELDS" "$c/0.004" "$ref" $TOL ${CMP[$n]} || fail=1
    c="$WORK/$n.control"
    runCase "$n" "$c" drop
    if python3 "$FIELDS" "$c/0.004" "$ref" $TOL ${CMP[$n]} > /dev/null; then
        echo "  must-fail control (restart without ddt0(rho,U)) matches  FAILED"
        fail=1
    else
        echo "  PASS must-fail control (restart without ddt0(rho,U))"
    fi
done

[ $fail -eq 0 ] && echo "v2412 VOF Crank-Nicolson restarts: match OpenFOAM v2412" || {
    echo "v2412 VOF Crank-Nicolson restarts: FAILED"
    exit 1
}

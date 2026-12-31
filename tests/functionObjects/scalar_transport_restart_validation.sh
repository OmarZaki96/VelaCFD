#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# scalarTransport in a user's own periodic channel (pimpleFoam, kOmegaSST,
# meanVelocityForce, Crank-Nicolson 0.9), against OpenFOAM's results:
#   - ddt(s) Euler with schemesField U: the time scheme is ddt(s), not the
#     schemesField's ddt(U) (s was 6e-4 off),
#   - a v2412 run stopped at 0.2 and restarted to 0.4: OpenFOAM writes and
#     reads ddt0(s) (written before the object executes at a write time),
#   - the same decomposed on 2 processes (when mpirun is there),
#   - the same as a v1912 case, which also writes and reads s_0.
# Vela neither wrote nor read ddt0(s) (or s_0 for Crank-Nicolson in v1912):
# its restarts were 5e-3 away from OpenFOAM's. References were made with
# OpenFOAM v2412 and v1912 on this case.
#
# Usage: tests/functionObjects/scalar_transport_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "scalar_transport_restart_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: scalar_transport_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
VELA="$BUILD/vela"
HERE=$(cd "$(dirname "$0")" && pwd)
DATA="$HERE/data/scalarTransportRestart"
CMP="$HERE/../solvers/compare_fields.py"
export OMP_NUM_THREADS=1
[ "$(id -u)" = 0 ] && export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

fails=0
prep() {  # name
    rm -rf "${WORK:?}/$1"
    cp -r "$DATA/case" "$WORK/$1"
    (cd "$WORK/$1" && "$VELA" blockMesh > log.blockMesh 2>&1)
}
restart() {  # name [mpirun prefix...]
    local c="$WORK/$1"; shift
    sed -i 's/endTime 0.4;/endTime 0.2;/' "$c/system/controlDict"
    (cd "$c" && "$@" > log.run1 2>&1)
    sed -i 's/endTime 0.2;/endTime 0.4;/' "$c/system/controlDict"
    (cd "$c" && "$@" > log.run2 2>&1)
}
check() {  # name reference-file
    mkdir -p "$WORK/ref-$1"
    cp "$DATA/reference/$2" "$WORK/ref-$1/s"
    if python3 "$CMP" "$WORK/$1/0.4" "$WORK/ref-$1" 1e-10 s; then
        echo "ok   $1"
    else
        echo "FAIL $1"; fails=$((fails + 1))
    fi
}

prep euler
sed -i 's/ddtSchemes { default CrankNicolson 0.9; }/ddtSchemes { default CrankNicolson 0.9; ddt(s) Euler; }/' \
    "$WORK/euler/system/fvSchemes"
(cd "$WORK/euler" && "$VELA" > log.run 2>&1)
check euler v2412-ddtEuler-s

prep restart
restart restart "$VELA"
[ -f "$WORK/restart/0.2/ddt0(s)" ] || { echo "FAIL restart: no 0.2/ddt0(s) written"; fails=$((fails + 1)); }
check restart v2412-restart-s

prep v1912
sed -i 's/Version:  v2412/Version:  v1912/' $(find "$WORK/v1912/0" "$WORK/v1912/constant" "$WORK/v1912/system" -type f)
restart v1912 "$VELA"
[ -f "$WORK/v1912/0.2/s_0" ] || { echo "FAIL v1912: no 0.2/s_0 written"; fails=$((fails + 1)); }
check v1912 v1912-restart-s

if command -v mpirun > /dev/null && [ "$("$VELA" -help 2>&1 | grep -c -- "-parallel")" -gt 0 ]; then
    prep parallel
    (cd "$WORK/parallel" && "$VELA" decomposePar > log.decomposePar 2>&1)
    restart parallel mpirun --oversubscribe -np 2 "$VELA" -parallel
    (cd "$WORK/parallel" && "$VELA" reconstructPar -latestTime > log.reconstructPar 2>&1)
    check parallel v2412-decomposed-restart-s
fi

if [ $fails -ne 0 ]; then echo "FAIL: $fails check(s)"; exit 1; fi
echo "PASS: scalarTransport schemes and Crank-Nicolson restarts match OpenFOAM"

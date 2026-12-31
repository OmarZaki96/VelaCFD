#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# A decomposed run where one processor is joined to the others only through
# cyclicAMI patches (it has no processor patch), against stored output of
# OpenFOAM v2412 (tests/solvers/data/amiIsolatedProcessor: v2412's
# basic/laplacianFoam/implicitAMI-nonblocking decomposed by v2412's scotch on
# 4 processors, and v2412's reconstructed T, gradTy and flux after 5 steps).
# Writing the fields exchanges cell values across processor and cyclicAMI
# patches; a process without processor patches skipped that collective
# exchange, so the others received the wrong messages (here MPI_ERR_TRUNCATE
# at the first write).
# Must-fail control: DT 1.001 times larger must FAIL.
#
# Usage: tests/solvers/ami_isolated_processor_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "ami_isolated_processor_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: ami_isolated_processor_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/amiIsolatedProcessor"
FIELDS="$HERE/compare_fields.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if ! command -v mpirun > /dev/null; then
    echo "== amiIsolatedProcessor: SKIPPED (no mpirun)"
    exit 0
fi
mkdir -p "$WORK/none"
if "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== amiIsolatedProcessor: SKIPPED (not an MPI build)"
    exit 0
fi
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=1

run() {  # <dir> [DT scale]
    local d=$1
    rm -rf "${d:?}"
    mkdir -p "$d"
    tar -xJf "$REF/case.tar.xz" -C "$d"
    if [ -n "${2:-}" ]; then
        sed -i "s/^DT[[:space:]].*/DT $2;/" "$d/case/constant/transportProperties"
    fi
    (cd "$d/case" && $MPIRUN -np 4 "$BUILD/vela" -parallel > log.vela 2>&1 < /dev/null) || { tail -n 20 "$d/case/log.vela"; return 1; }
    (cd "$d/case" && "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) || { tail -n 20 "$d/case/log.reconstructPar"; return 1; }
}

echo "== amiIsolatedProcessor (laplacianFoam, 4 processors, one joined only through cyclicAMI)"
run "$WORK/run" || { echo "FAIL: amiIsolatedProcessor: vela -parallel failed"; exit 1; }
python3 "$FIELDS" "$WORK/run/case/5" "$REF/ref" 1e-9 T gradTy flux ||
    { echo "FAIL: amiIsolatedProcessor"; exit 1; }
DT=$(sed -n 's/^DT[[:space:]]*\([0-9.eE+-]*\);.*/\1/p' "$WORK/run/case/constant/transportProperties")
CDT=$(python3 -c "print(repr(float('$DT') * 1.001))")
run "$WORK/control" "$CDT" || { echo "FAIL: control run failed"; exit 1; }
if python3 "$FIELDS" "$WORK/control/case/5" "$REF/ref" 1e-9 T gradTy flux > /dev/null; then
    echo "FAIL: must-fail control (DT x 1.001) passed"; exit 1
fi
echo "  must-fail control (DT x 1.001): detected (as required)"
echo "amiIsolatedProcessor: all cases passed"

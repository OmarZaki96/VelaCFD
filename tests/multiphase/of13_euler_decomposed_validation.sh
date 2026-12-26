#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13 multiphaseEuler decomposed on 2 processors, against OpenFOAM
# 13's own decomposed run (case: the Grossetete tutorial, wedge pipe of
# 20 x 40 cells, tight solvers and upwind convection, split in two along the
# axis; 2 steps of 1 ms). What a decomposed run must do as OpenFOAM does:
#   - mappedValue `samePatch` (T.gas on the walls), which decomposePar
#     writes as neighbourRegion region0 / neighbourPatch <the patch itself>;
#   - the mapped inlet sampling the outlet on the other processor: the
#     auto-computed translation between the two patches' centroids is
#     summed over all processors;
#   - wallDamped lift with zeroInNearWallCells: OpenFOAM zeroes only the
#     internal values of the damping, so on a processor face the force
#     keeps the neighbour's undamped value (OpenFOAM's decomposed run
#     differs from its serial one by 3e-7 in U.gas at the two wall cells
#     beside the processor boundary).
# OpenFOAM 13 is not in CI, so the reconstructed fields of its run are
# stored gzipped in tests/multiphase/data/of13EulerDecomposed with the case
# and its mesh.
# Tolerance 1e-9 (Vela matches to 1e-12). Must-fail control: the same case
# run serially must FAIL against the decomposed reference.
#
# Usage: tests/multiphase/of13_euler_decomposed_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of13_euler_decomposed_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_decomposed_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerDecomposed"
FIELDS="$HERE/../solvers/compare_fields.py"
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
STORE="U.gas U.liquid alpha.gas p_rgh k.liquid omega.liquid"
TOL=1e-9
MPIRUN="mpirun --oversubscribe"
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
if ! command -v mpirun > /dev/null || "$VELA" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "SKIPPED (mpirun or an MPI build not found)"
    exit 0
fi

refDir=$WORK/ref
rm -rf "${refDir:?}"; mkdir -p "$refDir"
for f in $STORE; do gunzip -c "$REF/$f.gz" > "$refDir/$f"; done
mk() {  # mk <dir>: the case, with the mesh OpenFOAM 13 ran on (blockMesh +
    # extrudeMesh written at 6 digits)
    rm -rf "${1:?}"; mkdir -p "$1"
    tar -xzf "$REF/case.tar.gz" -C "$1"
}

fail=0
par=$WORK/parallel
mk "$par"
(cd "$par" && "$VELA" decomposePar > log.decomposePar 2>&1 &&
    OMP_NUM_THREADS=1 $MPIRUN -np 2 "$VELA" -parallel -strict > log.vela 2>&1 < /dev/null &&
    "$VELA" reconstructPar > log.reconstructPar 2>&1) || { echo "vela failed (decomposed)"; tail -20 "$par/log.vela"; exit 1; }
if python3 "$FIELDS" "$par/0.002" "$refDir" "$TOL" $STORE; then echo "PASS decomposed run"; else
    echo "FAIL decomposed run"; fail=1
fi
ser=$WORK/serial
mk "$ser"
(cd "$ser" && "$VELA" -strict > log.vela 2>&1) || { echo "vela failed (serial)"; tail -20 "$ser/log.vela"; exit 1; }
if python3 "$FIELDS" "$ser/0.002" "$refDir" "$TOL" $STORE > "$ser/compare.log" 2>&1; then
    cat "$ser/compare.log"
    echo "must-fail control PASSED: the serial run matches the decomposed reference"; fail=1
else
    echo "PASS must-fail control (serial run against the decomposed reference)"
fi
exit $fail

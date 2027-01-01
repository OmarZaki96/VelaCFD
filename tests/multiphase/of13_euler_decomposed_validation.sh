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
# Second case, mixerVessel2DMRF (4 incompressible phases in a closed vessel,
# MRF rotor) restarted from OpenFOAM 13's own state at 0.5 s for 2 steps of
# 0.1 ms on 2 processors, against OpenFOAM 13's decomposed run: the pressure
# reference (PIMPLE pRefCell, a cell of processor 0, as in OpenFOAM) fixes
# one cell of the whole domain, and the static-pressure shift
# pRefValue - p[pRefCell] is that processor's value on every processor.
# (Before: every processor fixed its own cell 0 and shifted by its own
# value; p_rgh 4e-3 off from the first step.) Run again with pRefPoint at
# cell 0's centre instead (one processor keeps the nearest cell). Data in
# data/of13EulerDecomposed/mixerVessel2DMRF. Must-fail control: the MRF
# rotor 1% faster.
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

# mixerVessel2DMRF on 2 processors from OpenFOAM 13's state at 0.5 s.
MREF="$HERE/data/of13EulerDecomposed/mixerVessel2DMRF"
MSTORE="U.water U.air alpha.water alpha.air p_rgh"
mref=$WORK/mref
rm -rf "${mref:?}"; mkdir -p "$mref"
for f in $MSTORE; do gunzip -c "$MREF/$f.gz" > "$mref/$f"; done
mixer() {  # mixer <dir> <label> [python edit run in the case]: 2 processors, compared at 0.5002
    rm -rf "${1:?}"; mkdir -p "$1"
    tar -xzf "$MREF/case.tar.gz" -C "$1"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
        > "$1/system/decomposeParDict"
    [ -z "$3" ] || (cd "$1" && python3 -c "$3")
    (cd "$1" && "$VELA" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$VELA" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$VELA" reconstructPar > log.reconstructPar 2>&1) || { echo "vela failed ($2)"; tail -20 "$1/log.vela"; exit 1; }
}
mixer "$WORK/mixerRefCell" "mixerVessel2DMRF, pRefCell"
if python3 "$FIELDS" "$WORK/mixerRefCell/0.5002" "$mref" "$TOL" $MSTORE; then echo "PASS mixerVessel2DMRF decomposed (pRefCell)"; else
    echo "FAIL mixerVessel2DMRF decomposed (pRefCell)"; fail=1
fi
mixer "$WORK/mixerRefPoint" "mixerVessel2DMRF, pRefPoint" \
    "import re;p='system/fvSolution';s=open(p).read();open(p,'w').write(re.sub(r'pRefCell\s+0;', 'pRefPoint (-0.0986 -0.0032 0);', s))"
if python3 "$FIELDS" "$WORK/mixerRefPoint/0.5002" "$mref" "$TOL" $MSTORE; then echo "PASS mixerVessel2DMRF decomposed (pRefPoint)"; else
    echo "FAIL mixerVessel2DMRF decomposed (pRefPoint)"; fail=1
fi
mixer "$WORK/mixerControl" "mixerVessel2DMRF control" \
    "import re;p='constant/MRFProperties';s=open(p).read();open(p,'w').write(re.sub(r'(omega\s+)([-0-9.eE+]+)', lambda m: m.group(1)+repr(float(m.group(2))*1.01), s, count=1))"
if python3 "$FIELDS" "$WORK/mixerControl/0.5002" "$mref" "$TOL" $MSTORE > "$WORK/mixerControl/compare.log" 2>&1; then
    cat "$WORK/mixerControl/compare.log"
    echo "must-fail control PASSED: the faster rotor matches"; fail=1
else
    echo "PASS must-fail control (mixerVessel2DMRF rotor 1% faster)"
fi
exit $fail

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# energySpectrum in a decomposed OpenFOAM v2412 run (decayIsoTurb runs it on
# 8 processors): every processor numbers its cells' IJK slots and the
# master scatters their U to them (a serial run gathers), the extents global.
# `vela pimpleFoam -postProcess` on the 0/U of a synthetic cyclic 16^3 box
# (make_energy_spectrum2412_case.py), serial and decomposed on 4 (simple
# (2 2 1), `vela decomposePar`), against the spectra and the "Mesh extents"
# / "Number of cells" log lines v2412 wrote for the same case, stored in
# tests/functionObjects/data/v2412EnergySpectrumParallel. The tables must
# be identical. Must-fail control: U changed by 1e-3 in one cell must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/functionObjects/v2412_energy_spectrum_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_energy_spectrum_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_energy_spectrum_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412EnergySpectrumParallel"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v mpirun >/dev/null || { echo "mpirun not found"; exit 1; }
MPIRUN=${MPIRUN:-mpirun --oversubscribe}

# <case> <serial|parallel>: the spectrum of time 0 and the log's lines.
run() {
    local c=$1 mode=$2
    rm -rf "$c/postProcessing"
    if [ "$mode" = parallel ]; then
        (cd "$c" && $DP -force > log.decomposePar 2>&1)
        (cd "$c" && $MPIRUN -np 4 $PF -postProcess -parallel -time 0 > log.$mode 2>&1)
    else
        (cd "$c" && $PF -postProcess -time 0 > log.$mode 2>&1)
    fi
    {
        grep -E "^(Mesh extents|Number of cells \()" "$c/log.$mode"
        cat "$c/postProcessing/energySpectrum1/0/energySpectrum1.dat"
    }
}

rm -rf "$WORK/case" "$WORK/control"
python3 "$HERE/make_energy_spectrum2412_case.py" "$WORK/case"
python3 "$HERE/make_energy_spectrum2412_case.py" "$WORK/control" control
for c in case control; do (cd "$WORK/$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1); done

if [ -n "$MAKE_REFERENCE" ]; then
    DP=decomposePar PF=pimpleFoam
    mkdir -p "$REF"
    for m in serial parallel; do run "$WORK/case" $m > "$REF/$m.txt"; done
    echo "reference written to $REF"
    exit 0
fi

DP="$BUILD/vela decomposePar" PF="$BUILD/vela"
status=0
for m in serial parallel; do
    if cmp -s <(run "$WORK/case" $m) "$REF/$m.txt"; then
        echo "  $m: identical"
    else
        echo "  $m: DIFFERS"
        diff <(run "$WORK/case" $m) "$REF/$m.txt" | head -10
        status=1
    fi
done
if cmp -s <(run "$WORK/control" parallel) "$REF/parallel.txt"; then
    echo "  control: identical (should differ)"
    status=1
else
    echo "  control: differs as it should"
fi
if [ $status -eq 0 ]; then
    echo "== v2412 decomposed energySpectrum validation: PASS"
else
    echo "== v2412 decomposed energySpectrum validation: FAIL"
fi
exit $status

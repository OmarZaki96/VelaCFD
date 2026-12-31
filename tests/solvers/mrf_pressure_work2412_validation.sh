#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the MRF pressure-work term in v2412/v2606
# rhoSimpleFoam, rhoPimpleFoam, sonicFoam and the reactingFoam family:
# EEqn += fvc::div(MRF.phi(), p), scheme div(phiMRF,p) (v1912 and OpenFOAM
# 13/14 have no such term). A user's own case: steady compressible 2-D duct
# with heated walls, an MRF rotor zone, a DarcyForchheimer filter and
# kOmegaSST (data/mrfPressureWork2412/case.tar.gz, 20 SIMPLE iterations,
# tight PCG pressure). VelaCFD used to leave the term out: T up to 100 K
# off after 200 iterations, with no warning.
# Compared with OpenFOAM v2412's serial run (reference/{U,p,T}.gz) to 1e-7
# relative (the two codes agree to about 1e-9; the linear solvers stop at
# slightly different residuals), serial and on 2 processes.
# Second check: without a div(phiMRF,p) entry the run must stop, as
# OpenFOAM v2412 does.
# Must-fail control: omega 60 -> 60.5 rad/s must FAIL the comparison.
#
# Usage: tests/solvers/mrf_pressure_work2412_validation.sh <build-dir> [work-dir]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: $0 <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/mrfPressureWork2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-7
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact
FAILED=""

unpack() { rm -rf "${1:?}"; mkdir -p "$1"; tar -xzf "$DATA/case.tar.gz" -C "$1"; }
pre() { (cd "$1" && "$BUILD/vela" blockMesh > log.bm 2>&1 && "$BUILD/vela" topoSet > log.ts 2>&1); }

ref="$WORK/reference/20"
rm -rf "$WORK/reference"; mkdir -p "$ref"
for f in U p T; do gunzip -c "$DATA/reference/$f.gz" > "$ref/$f"; done

echo "== serial"
unpack "$WORK/serial"
if pre "$WORK/serial" && (cd "$WORK/serial" && "$BUILD/vela" > log.run 2>&1); then
    python3 "$FIELDS" "$WORK/serial/20" "$ref" "$TOL" U p T || FAILED="$FAILED serial"
else
    tail -n 5 "$WORK/serial"/log.*; FAILED="$FAILED serial-run"
fi

if command -v mpirun > /dev/null; then
    echo "== 2 processes"
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
    unpack "$WORK/par"
    if pre "$WORK/par" && (cd "$WORK/par" && "$BUILD/vela" decomposePar > log.dp 2>&1 &&
        $MPIRUN -np 2 "$BUILD/vela" -parallel > log.run 2>&1 && "$BUILD/vela" reconstructPar > log.rp 2>&1); then
        python3 "$FIELDS" "$WORK/par/20" "$ref" "$TOL" U p T || FAILED="$FAILED parallel"
    else
        tail -n 5 "$WORK/par"/log.*; FAILED="$FAILED parallel-run"
    fi
fi

echo "== no div(phiMRF,p) entry: must stop"
unpack "$WORK/noscheme"
sed -i 's/ div(phiMRF,p) Gauss linear;//' "$WORK/noscheme/system/fvSchemes"
if grep -q phiMRF "$WORK/noscheme/system/fvSchemes"; then FAILED="$FAILED noscheme-setup"; fi
pre "$WORK/noscheme"
if (cd "$WORK/noscheme" && "$BUILD/vela" > log.run 2>&1); then
    echo "   ran without div(phiMRF,p)"; FAILED="$FAILED noscheme"
elif grep -q "div(phiMRF,p)" "$WORK/noscheme/log.run"; then
    echo "   stopped: $(grep -m1 "div(phiMRF,p)" "$WORK/noscheme/log.run")"
else
    tail -n 3 "$WORK/noscheme/log.run"; FAILED="$FAILED noscheme-message"
fi

echo "== must-fail control: omega 60 -> 60.5"
unpack "$WORK/control"
sed -i 's/omega 60;/omega 60.5;/' "$WORK/control/constant/MRFProperties"
grep -q "omega 60.5;" "$WORK/control/constant/MRFProperties" || FAILED="$FAILED control-setup"
if pre "$WORK/control" && (cd "$WORK/control" && "$BUILD/vela" > log.run 2>&1) &&
    python3 "$FIELDS" "$WORK/control/20" "$ref" "$TOL" U p T > /dev/null; then
    echo "   control passed: the comparison cannot see the change"; FAILED="$FAILED control"
else
    echo "   must-fail control: detected (as required)"
fi

if [ -n "$FAILED" ]; then echo "FAIL:$FAILED"; exit 1; fi
echo "PASS"

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the MRF pressure-work term in v2406 and later
# rhoSimpleFoam, rhoPimpleFoam, sonicFoam and reactingFoam (with
# rhoReactingFoam and rhoReactingBuoyantFoam):
# EEqn += fvc::div(MRF.phi(), p), scheme div(phiMRF,p) (v1912-v2312, OpenFOAM
# 13/14, fireFoam and the parcel solvers have no such term). A user's own case: steady compressible 2-D duct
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
# Third check: the same duct as a v2312 user (banner v2312, div(phiMRF,p)
# entry kept): no term, against OpenFOAM v2212's run (reference2212; v2306
# and v2312 binaries are not packaged, and their EEqn is v2212's) to 1e-6.
# VelaCFD used to add the term from v2306 on: T 98 K off after 20 iterations.
# Fourth check: a user's reactingParcelFoam sector with an MRF zone and no
# div(phiMRF,p) entry (data/mrfPressureWork2412/parcel) must run and match
# OpenFOAM v2412 (gas U, T and the parcels at 0.15 s). VelaCFD used to stop
# there on the missing entry, or add the term when the entry was there.
# Fifth check: a user's rhoReactingBuoyantFoam case with an MRF zone
# (data/mrfPressureWork2412/buoyant, 4 steps) must match OpenFOAM v2412 to
# 1e-10. VelaCFD used to leave the term out there: U 1.6e-4 off after 4 steps.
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

echo "== v2312 case: no pressure-work term"
unpack "$WORK/v2312"
grep -rl "Version:  v2412" "$WORK/v2312" | xargs sed -i 's/Version:  v2412/Version:  v2312/'
grep -q "Version:  v2312" "$WORK/v2312/constant/MRFProperties" || FAILED="$FAILED v2312-setup"
ref22="$WORK/reference2212/20"
rm -rf "$WORK/reference2212"; mkdir -p "$ref22"
for f in U p T; do gunzip -c "$DATA/reference2212/$f.gz" > "$ref22/$f"; done
if pre "$WORK/v2312" && (cd "$WORK/v2312" && "$BUILD/vela" > log.run 2>&1); then
    python3 "$FIELDS" "$WORK/v2312/20" "$ref22" 1e-6 U p T || FAILED="$FAILED v2312"
else
    tail -n 5 "$WORK/v2312"/log.*; FAILED="$FAILED v2312-run"
fi

echo "== reactingParcelFoam with MRF: no pressure-work term, no entry needed"
rm -rf "$WORK/parcel"; mkdir -p "$WORK/parcel"; tar -xzf "$DATA/parcel/case.tar.gz" -C "$WORK/parcel"
pc="$WORK/parcel/case"
if ! grep -q "div(phiMRF" "$pc/system/fvSchemes" &&
    (cd "$pc" && "$BUILD/vela" blockMesh > log.bm 2>&1 && "$BUILD/vela" > log.run 2>&1); then
    pref="$WORK/parcelRef/0.15"; rm -rf "$WORK/parcelRef"; mkdir -p "$pref/cloud"
    for f in U T; do gunzip -c "$DATA/parcel/reference/$f.gz" > "$pref/$f"; done
    for f in positions U d; do gunzip -c "$DATA/parcel/reference/cloud/$f.gz" > "$pref/cloud/$f"; done
    python3 "$FIELDS" "$pc/0.15" "$pref" 1e-9 U T || FAILED="$FAILED parcel-fields"
    python3 - "$pc/0.15/lagrangian/reactingCloud1" "$pref/cloud" << 'PY' || FAILED="$FAILED parcel-cloud"
import re, sys
def items(path):
    s = open(path).read()
    s = s[s.index('FoamFile'):]
    s = s[s.index('}') + 1:]
    return [list(map(float, m.group(1).split())) for m in re.finditer(r'\(([^()]*)\)', s)]
def scalars(path):
    s = open(path).read()
    s = s[s.index('FoamFile'):]
    s = s[s.index('}') + 1:]
    body = s[s.index('(') + 1:s.rindex(')')]
    return [[float(x)] for x in body.split()]
worst = 0.0
for f, rd, tol in (("positions", items, 1e-10), ("U", items, 1e-9), ("d", scalars, 1e-12)):
    a, b = rd(sys.argv[1] + "/" + f), rd(sys.argv[2] + "/" + f)
    if len(a) != len(b):
        print("   cloud %s: %d vs %d parcels" % (f, len(a), len(b))); sys.exit(1)
    d = max((abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q)), default=0.0)
    print("   cloud %s: %d parcels, max |diff| %.3e" % (f, len(a), d))
    if d > tol: sys.exit(1)
PY
else
    tail -n 5 "$pc"/log.*; FAILED="$FAILED parcel-run"
fi

echo "== rhoReactingBuoyantFoam with MRF: the term from v2406 (reactingFoam's EEqn)"
# A user's own case (counterFlowFlame2D-based, heRhoThermo, gravity, an MRF zone over
# the whole mesh, chemistry off, upwind h): 4 steps against OpenFOAM v2412's run.
# Without the term VelaCFD was 1.6e-4 off in U.
rm -rf "$WORK/buoyant"; mkdir -p "$WORK/buoyant"; tar -xzf "$DATA/buoyant/case.tar.gz" -C "$WORK/buoyant"
bc="$WORK/buoyant/case"
if (cd "$bc" && "$BUILD/vela" blockMesh > log.bm 2>&1 && "$BUILD/vela" -solver rhoReactingBuoyantFoam > log.run 2>&1); then
    bref="$WORK/buoyantRef/4e-06"; rm -rf "$WORK/buoyantRef"; mkdir -p "$bref"
    for f in U T p; do gunzip -c "$DATA/buoyant/reference/$f.gz" > "$bref/$f"; done
    python3 "$FIELDS" "$bc/4e-06" "$bref" 1e-10 U T p || FAILED="$FAILED buoyant-fields"
else
    tail -n 5 "$bc"/log.*; FAILED="$FAILED buoyant-run"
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

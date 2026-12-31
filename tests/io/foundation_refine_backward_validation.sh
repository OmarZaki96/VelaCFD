#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's refiner topology changer with a backward
# ddt: an own OpenFOAM 13 incompressibleFluid periodic channel (cyclic
# inlet/outlet, walls, a DarcyForchheimer porosityForce block, pRefCell),
# driven to Ubar 1 by a meanVelocityForce fvConstraint, refined on p and
# unrefined. OpenFOAM's refiner remakes Uf_0 from U_0 on the faces it
# touches before the fields store their old levels, so the step's old-old
# face velocity (backward ddtCorr) is that remade one; VelaCFD mapped it
# plainly (U 2e-2 off from the first refinement). The forcing gradient must
# also live on through each mesh change. Compared with stored OpenFOAM 13
# results at 0.03 (first refinement) and 0.06 (after an unrefinement) to
# 1e-10, and restarted at 0.03 against OpenFOAM 13's own restart (which
# differs from its straight run by 4e-6).
# The same case with CrankNicolson 0.9: on OpenFOAM 13 a new face inside a
# refined cell takes the plain mapped value of its master face (face 0
# when it has no internal one), which VelaCFD averaged; the old Uf
# derivative (ddtCorrDdt0(Uf)) went wrong at the second refinement (0.08,
# U 1e-3 off). Compared at 0.09 and 0.1, and restarted at 0.05 against
# OpenFOAM 13's own restart.
# The same channel with an MRF zone (MRFnoSlip walls), backward: on a
# changing mesh OpenFOAM 13 corrects Uf from MRF.absolute(phi), its
# refinement flux correction takes the walls' Omega x r, and the refined
# mesh splits the cyclic faces at hexRef8's synced mid points, ordered by
# polyTopoChange's walk, with Uf there remade from the cells either side.
# VelaCFD missed all of these (U 4e-3 off from step 2, 22% at the first
# refinement) and stopped at the refinement (MRF patch scan of a missing
# time directory). Compared at 0.03 and 0.1 (U, p, and the refined mesh
# points/faces/owner byte for byte), restarted at 0.05 against OpenFOAM
# 13's own restart. The same MRF channel on a mesh in solid-body motion
# (no refiner): the motion's flux correction lacked the walls' Omega x r
# and the relative flux (U 22% off from step 1); at 0.05, and restarted
# at 0.02 against OpenFOAM 13's own restart (1e-3 off its straight run).
# Must-fail control: the stored U at 0.03 with one value changed.
#
# Usage: tests/io/foundation_refine_backward_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BUILD=$(cd "${1:?usage: foundation_refine_backward_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationRefineBackward13"
COMPARE="$HERE/../solvers/compare_fields.py"
PY=${PYTHON:-python3}
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact
rm -rf "${WORK:?}/gcase" "${WORK:?}/rcase" "${WORK:?}/ref" "${WORK:?}/rref" "${WORK:?}/bad" "${WORK:?}/cn"
tar -xzf "$DATA/case.tar.gz" -C "$WORK"
tar -xzf "$DATA/ref.tar.gz" -C "$WORK"
(cd "$WORK/gcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" createZones > log.createZones 2>&1 &&
    "$BUILD/vela" > log.run 2>&1) ||
    { echo "FAIL: run stopped"; tail -n 5 "$WORK"/gcase/log.*; exit 1; }
fail=0
for t in 0.03 0.06; do
    if "$PY" "$COMPARE" "$WORK/ref/$t" "$WORK/gcase/$t" 1e-10 U p; then echo "PASS: $t"; else echo "FAIL: $t"; fail=1; fi
done
setEnd() { sed -i "s/^endTime .*/endTime         $2;/" "$1/system/controlDict"; }
tar -xzf "$DATA/case.tar.gz" -C "$WORK" --transform 's,^gcase,rcase,'
setEnd "$WORK/rcase" 0.03
if (cd "$WORK/rcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" createZones > log.createZones 2>&1 &&
    "$BUILD/vela" > log.run1 2>&1 && setEnd . 0.06 && "$BUILD/vela" > log.run2 2>&1); then
    if "$PY" "$COMPARE" "$WORK/rref/0.06" "$WORK/rcase/0.06" 1e-10 U p; then echo "PASS: restarted 0.06"
    else echo "FAIL: restarted 0.06"; fail=1; fi
else echo "FAIL: restarted run stopped"; tail -n 5 "$WORK"/rcase/log.run*; fail=1; fi
# CrankNicolson.
mkdir -p "$WORK/cn"
tar -xzf "$DATA/cn-ref.tar.gz" -C "$WORK/cn"
cnCase() {
    tar -xzf "$DATA/case.tar.gz" -C "$WORK/cn" --transform "s,^gcase,$1,"
    sed -i 's/default backward;/default CrankNicolson 0.9;/' "$WORK/cn/$1/system/fvSchemes"
    setEnd "$WORK/cn/$1" "$2"
}
cnCase straight 0.1
if (cd "$WORK/cn/straight" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" createZones > log.createZones 2>&1 && "$BUILD/vela" > log.run 2>&1); then
    for t in 0.09 0.1; do
        if "$PY" "$COMPARE" "$WORK/cn/ref/$t" "$WORK/cn/straight/$t" 1e-10 U p; then echo "PASS: CrankNicolson $t"
        else echo "FAIL: CrankNicolson $t"; fail=1; fi
    done
else echo "FAIL: CrankNicolson run stopped"; tail -n 5 "$WORK"/cn/straight/log.run; fail=1; fi
cnCase restart 0.05
if (cd "$WORK/cn/restart" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" createZones > log.createZones 2>&1 && "$BUILD/vela" > log.run1 2>&1 && setEnd . 0.1 &&
    "$BUILD/vela" > log.run2 2>&1); then
    if "$PY" "$COMPARE" "$WORK/cn/rref/0.1" "$WORK/cn/restart/0.1" 1e-10 U p; then echo "PASS: CrankNicolson restarted 0.1"
    else echo "FAIL: CrankNicolson restarted 0.1"; fail=1; fi
else echo "FAIL: CrankNicolson restarted run stopped"; tail -n 5 "$WORK"/cn/restart/log.run*; fail=1; fi
# MRF zone.
rm -rf "${WORK:?}/mrf"
mkdir -p "$WORK/mrf"
tar -xzf "$DATA/mrf-ref.tar.gz" -C "$WORK/mrf"
mrfCase() {
    tar -xzf "$DATA/mrf-case.tar.gz" -C "$WORK/mrf" --transform "s,^mcase,$1,"
    setEnd "$WORK/mrf/$1" "$2"
}
mrfCase straight 0.1
if (cd "$WORK/mrf/straight" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" createZones > log.createZones 2>&1 && "$BUILD/vela" > log.run 2>&1); then
    for t in 0.03 0.1; do
        if "$PY" "$COMPARE" "$WORK/mrf/ref/$t" "$WORK/mrf/straight/$t" 1e-10 U p; then echo "PASS: MRF $t"
        else echo "FAIL: MRF $t"; fail=1; fi
    done
    for f in points faces owner; do
        if cmp -s <(sed '1,/^(/d' "$WORK/mrf/ref/0.03/polyMesh/$f") <(sed '1,/^(/d' "$WORK/mrf/straight/0.03/polyMesh/$f"); then
            echo "PASS: MRF refined mesh $f"
        else echo "FAIL: MRF refined mesh $f differs from OpenFOAM 13's"; fail=1; fi
    done
else echo "FAIL: MRF run stopped"; tail -n 5 "$WORK"/mrf/straight/log.run; fail=1; fi
mrfCase restart 0.05
if (cd "$WORK/mrf/restart" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" createZones > log.createZones 2>&1 && "$BUILD/vela" > log.run1 2>&1 && setEnd . 0.1 &&
    "$BUILD/vela" > log.run2 2>&1); then
    if "$PY" "$COMPARE" "$WORK/mrf/rref/0.1" "$WORK/mrf/restart/0.1" 1e-10 U p; then echo "PASS: MRF restarted 0.1"
    else echo "FAIL: MRF restarted 0.1"; fail=1; fi
else echo "FAIL: MRF restarted run stopped"; tail -n 5 "$WORK"/mrf/restart/log.run*; fail=1; fi
# The MRF channel on a mesh in oscillating solid-body motion instead.
movCase() {
    mrfCase "$1" "$2"
    cat > "$WORK/mrf/$1/constant/dynamicMeshDict" <<'DICT'
FoamFile { format ascii; class dictionary; object dynamicMeshDict; }
mover
{
    type            motionSolver;
    libs            ("libfvMotionSolvers.so");
    motionSolver    solidBody;
    cellZone        all;
    solidBodyMotionFunction oscillatingLinearMotion;
    amplitude       (0.02 0.01 0);
    omega           20;
}
DICT
}
movCase moving 0.05
if (cd "$WORK/mrf/moving" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" createZones > log.createZones 2>&1 && "$BUILD/vela" > log.run 2>&1); then
    if "$PY" "$COMPARE" "$WORK/mrf/mov/0.05" "$WORK/mrf/moving/0.05" 1e-10 U p; then echo "PASS: MRF moving 0.05"
    else echo "FAIL: MRF moving 0.05"; fail=1; fi
else echo "FAIL: MRF moving run stopped"; tail -n 5 "$WORK"/mrf/moving/log.run; fail=1; fi
movCase movingRestart 0.02
if (cd "$WORK/mrf/movingRestart" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" createZones > log.createZones 2>&1 && "$BUILD/vela" > log.run1 2>&1 && setEnd . 0.05 &&
    "$BUILD/vela" > log.run2 2>&1); then
    if "$PY" "$COMPARE" "$WORK/mrf/movr/0.05" "$WORK/mrf/movingRestart/0.05" 1e-10 U p; then echo "PASS: MRF moving restarted 0.05"
    else echo "FAIL: MRF moving restarted 0.05"; fail=1; fi
else echo "FAIL: MRF moving restarted run stopped"; tail -n 5 "$WORK"/mrf/movingRestart/log.run*; fail=1; fi
mkdir -p "$WORK/bad" && cp "$WORK/ref/0.03/"* "$WORK/bad/"
"$PY" - "$WORK/bad/U" <<'PYEOF'
import sys
p = sys.argv[1]; s = open(p).read()
i = s.index('internalField')
j = s.index('\n(', i) + 3
s = s[:j] + '9' + s[j:]
open(p, 'w').write(s)
PYEOF
if "$PY" "$COMPARE" "$WORK/bad" "$WORK/gcase/0.03" 1e-10 U > /dev/null 2>&1; then
    echo "FAIL: control (changed U) passed"; fail=1
else echo "PASS: control fails as it should"; fi
[ $fail = 0 ] && echo "foundationRefineBackward13: all checks passed"
exit $fail

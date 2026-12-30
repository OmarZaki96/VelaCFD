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
rm -rf "${WORK:?}/gcase" "${WORK:?}/rcase" "${WORK:?}/ref" "${WORK:?}/rref" "${WORK:?}/bad"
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

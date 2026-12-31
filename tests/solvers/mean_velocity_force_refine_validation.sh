#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of adaptive refinement (dynamicRefineFvMesh) with a
# meanVelocityForce fvOption: an own v2412 pimpleFoam periodic channel
# (cyclic inlet/outlet, walls, a DarcyForchheimer porous block, backward
# ddt), driven to Ubar 1 by meanVelocityForce, refined on p. OpenFOAM's
# option keeps its pressure gradient through a mesh change; VelaCFD's
# rebuilt solver read the gradient again from the start files, so each
# refinement restarted the driving force (U 5e-3, p 3e-2 off). Compared
# with stored OpenFOAM v2412 results at 0.02 (first refinement) and 0.06
# to 1e-10, straight through and restarted at 0.03 (the restart reads the
# gradient from uniform/momentumSourceProperties, then refines at 0.04).
# Must-fail control: the stored U at 0.02 with one value changed.
#
# Usage: tests/solvers/mean_velocity_force_refine_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BUILD=$(cd "${1:?usage: mean_velocity_force_refine_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/meanVelocityForceRefine2412"
COMPARE="$HERE/compare_fields.py"
PY=${PYTHON:-python3}
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact
rm -rf "${WORK:?}/gcase" "${WORK:?}/rcase" "${WORK:?}/ref" "${WORK:?}/bad"
tar -xzf "$DATA/case.tar.gz" -C "$WORK"
tar -xzf "$DATA/ref.tar.gz" -C "$WORK"
(cd "$WORK/gcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1 &&
    "$BUILD/vela" > log.run 2>&1) ||
    { echo "FAIL: run stopped"; tail -n 5 "$WORK"/gcase/log.*; exit 1; }
fail=0
for t in 0.02 0.06; do
    if "$PY" "$COMPARE" "$WORK/ref/$t" "$WORK/gcase/$t" 1e-10 U p; then echo "PASS: $t"; else echo "FAIL: $t"; fail=1; fi
done
setEnd() { sed -i "s/^endTime .*/endTime         $2;/" "$1/system/controlDict"; }
tar -xzf "$DATA/case.tar.gz" -C "$WORK" --transform 's,^gcase,rcase,'
setEnd "$WORK/rcase" 0.03
if (cd "$WORK/rcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1 &&
    "$BUILD/vela" > log.run1 2>&1 && setEnd . 0.06 && "$BUILD/vela" > log.run2 2>&1); then
    if "$PY" "$COMPARE" "$WORK/ref/0.06" "$WORK/rcase/0.06" 1e-10 U p; then echo "PASS: restarted 0.06"
    else echo "FAIL: restarted 0.06"; fail=1; fi
else echo "FAIL: restarted run stopped"; tail -n 5 "$WORK"/rcase/log.run*; fail=1; fi
mkdir -p "$WORK/bad" && cp "$WORK/ref/0.02/"* "$WORK/bad/"
"$PY" - "$WORK/bad/U" <<'PYEOF'
import sys
p = sys.argv[1]; s = open(p).read()
i = s.index('internalField')
j = s.index('\n(', i) + 3
s = s[:j] + '9' + s[j:]
open(p, 'w').write(s)
PYEOF
if "$PY" "$COMPARE" "$WORK/bad" "$WORK/gcase/0.02" 1e-10 U > /dev/null 2>&1; then
    echo "FAIL: control (changed U) passed"; fail=1
else echo "PASS: control fails as it should"; fi
[ $fail = 0 ] && echo "meanVelocityForceRefine2412: all checks passed"
exit $fail

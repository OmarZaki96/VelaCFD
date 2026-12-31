#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of adaptive refinement (dynamicRefineFvMesh) with a
# backward ddt and kEpsilon: the v2412 pimpleFoam box of backwardRefine2412
# with a kEpsilon model (wall functions, backward k and epsilon). OpenFOAM
# maps the old levels of every field at a mesh change; VelaCFD's rebuilt
# solver kept only U's, so k and epsilon ran a first-order step where the
# mesh changed (k 4e-2 off at 0.02). Compared with stored OpenFOAM v2412
# results: at 0.02 (first refinement) to 1e-10, and at 0.1 to 1e-7 (from
# the second refinement on, a few outlet corner cells differ by 1e-9 in
# both Euler and backward runs; a separate small gap). Also restarted at
# 0.05, whose first step refines (the restart's pending old levels of k and
# epsilon must reach the rebuilt solver; k was 7e-2 off), serial (OpenFOAM's
# restart equals its straight run) and decomposed on 2 processors and
# reconstructed (OpenFOAM's own decomposed run, which refines other cells).
# Must-fail control: the stored k at 0.02 with one value changed.
#
# Usage: tests/solvers/kepsilon_backward_refine_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BUILD=$(cd "${1:?usage: kepsilon_backward_refine_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/kEpsilonBackwardRefine2412"
COMPARE="$HERE/compare_fields.py"
PY=${PYTHON:-python3}
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact
rm -rf "${WORK:?}/gcase" "${WORK:?}/rcase" "${WORK:?}/pcase" "${WORK:?}/ref" "${WORK:?}/pref" "${WORK:?}/bad"
tar -xzf "$DATA/case.tar.gz" -C "$WORK"
tar -xzf "$DATA/ref.tar.gz" -C "$WORK"
(cd "$WORK/gcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.run 2>&1) ||
    { echo "FAIL: run stopped"; tail -n 5 "$WORK/gcase/log.run"; exit 1; }
fail=0
if "$PY" "$COMPARE" "$WORK/ref/0.02" "$WORK/gcase/0.02" 1e-10 U p k epsilon; then echo "PASS: 0.02"; else echo "FAIL: 0.02"; fail=1; fi
if "$PY" "$COMPARE" "$WORK/ref/0.1" "$WORK/gcase/0.1" 1e-7 U p k epsilon; then echo "PASS: 0.1"; else echo "FAIL: 0.1"; fail=1; fi
setEnd() { sed -i "s/^endTime .*/endTime         $2;/; s/^writeInterval .*/writeInterval   1;/" "$1/system/controlDict"; }
tar -xzf "$DATA/case.tar.gz" -C "$WORK" --transform 's,^gcase,rcase,'
setEnd "$WORK/rcase" 0.05
if (cd "$WORK/rcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.run1 2>&1 &&
    setEnd . 0.1 && "$BUILD/vela" > log.run2 2>&1); then
    if "$PY" "$COMPARE" "$WORK/ref/0.1" "$WORK/rcase/0.1" 1e-7 U p k epsilon; then echo "PASS: restarted 0.1"
    else echo "FAIL: restarted 0.1"; fail=1; fi
else echo "FAIL: restarted run stopped"; tail -n 5 "$WORK"/rcase/log.run*; fail=1; fi
tar -xzf "$DATA/case.tar.gz" -C "$WORK" --transform 's,^gcase,pcase,'
setEnd "$WORK/pcase" 0.05
MPIRUN=(mpirun -np 2)
[ "$(id -u)" = 0 ] && MPIRUN=(mpirun --allow-run-as-root --oversubscribe -np 2)
if (cd "$WORK/pcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    "${MPIRUN[@]}" "$BUILD/vela" -parallel > log.run1 2>&1 && setEnd . 0.1 &&
    "${MPIRUN[@]}" "$BUILD/vela" -parallel > log.run2 2>&1 &&
    "$BUILD/vela" reconstructParMesh -latestTime > log.reconstructParMesh 2>&1 &&
    "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1); then
    if "$PY" "$COMPARE" "$WORK/pref/0.1" "$WORK/pcase/0.1" 1e-7 U p k epsilon; then echo "PASS: decomposed restarted 0.1"
    else echo "FAIL: decomposed restarted 0.1"; fail=1; fi
else echo "FAIL: decomposed run stopped"; tail -n 5 "$WORK"/pcase/log.* | tail -n 8; fail=1; fi
mkdir -p "$WORK/bad" && cp "$WORK/ref/0.02/"* "$WORK/bad/"
"$PY" - "$WORK/bad/k" <<'PYEOF'
import sys
p = sys.argv[1]; s = open(p).read()
i = s.index('internalField')
j = s.index('(', i)
k = s.index('\n', j + 2)
s = s[:j + 2] + repr(float(s[j + 2:k]) + 1e-4) + s[k:]
open(p, 'w').write(s)
PYEOF
if "$PY" "$COMPARE" "$WORK/bad" "$WORK/gcase/0.02" 1e-10 k > /dev/null 2>&1; then
    echo "FAIL: control (changed k) passed"; fail=1
else echo "PASS: control fails as it should"; fi
[ $fail = 0 ] && echo "kEpsilonBackwardRefine2412: all checks passed"
exit $fail

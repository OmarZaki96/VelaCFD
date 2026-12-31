#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of adaptive refinement (dynamicRefineFvMesh) with a
# backward ddt(U): a v2412 pimpleFoam box (inlet jet, 20x10x2 cells,
# symmetry sides), refined on p every 2 steps (refine and unrefine),
# linearUpwind, tight solvers. OpenFOAM maps both old levels of U, Uf and
# phi at a mesh change; VelaCFD's rebuilt solver used to have one old level
# on the step that refines, so that step ran as a restart's first step (U
# 5e-2, p 50 off; different cells refined later). Compared with stored
# OpenFOAM v2412 results (v1912 gives the same), serial and decomposed on 2
# processors, at 0.02 (first refinement)
# and 0.04 (second refinement and unrefinement) to 1e-10 (both codes number
# the refined cells alike).
# Must-fail control: the stored U at 0.04 with one value changed.
#
# Usage: tests/solvers/backward_refine_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BUILD=$(cd "${1:?usage: backward_refine_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/backwardRefine2412"
COMPARE="$HERE/compare_fields.py"
PY=${PYTHON:-python3}
rm -rf "${WORK:?}/gcase" "${WORK:?}/ref" "${WORK:?}/bad"
tar -xzf "$DATA/case.tar.gz" -C "$WORK"
tar -xzf "$DATA/ref.tar.gz" -C "$WORK"
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact
(cd "$WORK/gcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.run 2>&1) ||
    { echo "FAIL: run stopped"; tail -n 5 "$WORK/gcase/log.run"; exit 1; }
fail=0
for t in 0.02 0.04; do
    if "$PY" "$COMPARE" "$WORK/ref/$t" "$WORK/gcase/$t" 1e-10 U p phi; then echo "PASS: $t"; else echo "FAIL: $t"; fail=1; fi
done
# Decomposed (2 processors, simple 2 1 1): each processor refines its own
# mesh; the old level keeps its own mapped processor-patch values.
rm -rf "${WORK:?}/pcase" "${WORK:?}/pref"
tar -xzf "$DATA/case.tar.gz" -C "$WORK" --transform 's,^gcase,pcase,'
tar -xzf "$DATA/ref_decomposed.tar.gz" -C "$WORK"
MPIRUN=(mpirun -np 2)
[ "$(id -u)" = 0 ] && MPIRUN=(mpirun --allow-run-as-root --oversubscribe -np 2)
if (cd "$WORK/pcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    "${MPIRUN[@]}" "$BUILD/vela" -parallel > log.run 2>&1); then
    for t in 0.02 0.04; do
        for p in 0 1; do
            if "$PY" "$COMPARE" "$WORK/pref/processor$p/$t" "$WORK/pcase/processor$p/$t" 1e-10 U p phi; then
                echo "PASS: decomposed processor$p $t"
            else echo "FAIL: decomposed processor$p $t"; fail=1; fi
        done
    done
else
    echo "FAIL: decomposed run stopped"; tail -n 5 "$WORK/pcase/log.run"; fail=1
fi
mkdir -p "$WORK/bad" && cp "$WORK/ref/0.04/"* "$WORK/bad/"
"$PY" - "$WORK/bad/U" <<'PYEOF'
import re, sys
p = sys.argv[1]; s = open(p).read()
i = s.index('internalField')
j = s.index('(', s.index('(', i) + 1)
k = s.index(' ', j)
s = s[:j + 1] + repr(float(s[j + 1:k]) + 0.01) + s[k:]
open(p, 'w').write(s)
PYEOF
if "$PY" "$COMPARE" "$WORK/bad" "$WORK/gcase/0.04" 1e-10 U > /dev/null 2>&1; then
    echo "FAIL: control (changed U) passed"; fail=1
else echo "PASS: control fails as it should"; fi
[ $fail = 0 ] && echo "backwardRefine2412: all checks passed"
exit $fail

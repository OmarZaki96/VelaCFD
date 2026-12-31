#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of adaptive refinement (dynamicRefineFvMesh) with a
# CrankNicolson 0.9 ddt(U): the v2412 pimpleFoam box of backwardRefine2412
# (inlet jet, refined on p every 2 steps) with fieldAverage, probes and
# surfaceFieldValue. OpenFOAM maps the Crank-Nicolson ddt0 fields and keeps
# their time indices at a mesh change; VelaCFD's rebuilt solver used to
# restart them, so the step that refines ran as an Euler step (U 0.4, p 10
# off). Also: a run restarted at a time whose first step refines (the
# restart's own old levels must reach the rebuilt solver), and a restart
# from a refined mesh, which used to stop at the next refinement because
# fieldAverage reread the start time's field against the refined mesh.
# Compared with stored OpenFOAM v2412 results to 1e-10: straight at 0.05
# and 0.1; restarted at 0.05 (OpenFOAM's restart equals its straight run);
# decomposed on 2 processors, restarted at 0.05 and reconstructed at 0.1
# (OpenFOAM's own decomposed run; it refines other cells than its serial
# one).
# "coarsen": an own v2606 laminar box (same mesh, refined and coarsened on
# p) on 2 processors, CrankNicolson 0.9 to 0.2 and backward to 0.15, each
# processor compared with OpenFOAM v2606's own decomposed run (1e-10). Cells
# next to the processor boundary are coarsened there: OpenFOAM's mapped old
# levels (U_0 of the restart-old level, ddtCorrDdt0(U)) keep the merged
# cell's children's values on the processor faces; VelaCFD's rebuilt solver
# took the merged cell's (p 3e-2 off with backward, 1e-2 with CN).
# Must-fail control: the stored U at 0.1 with one value changed.
#
# Usage: tests/solvers/crank_nicolson_refine_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BUILD=$(cd "${1:?usage: crank_nicolson_refine_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/crankNicolsonRefine2412"
COMPARE="$HERE/compare_fields.py"
PY=${PYTHON:-python3}
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact
rm -rf "${WORK:?}/gcase" "${WORK:?}/rcase" "${WORK:?}/pcase" "${WORK:?}/ref" "${WORK:?}/pref" "${WORK:?}/bad"
tar -xzf "$DATA/ref.tar.gz" -C "$WORK"
fail=0
check() {  # check <label> <ref-dir> <dir>
    if "$PY" "$COMPARE" "$2" "$3" 1e-10 U p phi; then echo "PASS: $1"; else echo "FAIL: $1"; fail=1; fi
}
setEnd() { sed -i "s/^endTime .*/endTime         $2;/" "$1/system/controlDict"; }
# Straight run.
tar -xzf "$DATA/case.tar.gz" -C "$WORK"
if (cd "$WORK/gcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.run 2>&1); then
    check "straight 0.05" "$WORK/ref/0.05" "$WORK/gcase/0.05"
    check "straight 0.1" "$WORK/ref/0.1" "$WORK/gcase/0.1"
else
    echo "FAIL: straight run stopped"; tail -n 5 "$WORK/gcase/log.run"; fail=1
fi
# Restarted at 0.05: the first step after it refines.
tar -xzf "$DATA/case.tar.gz" -C "$WORK" --transform 's,^gcase,rcase,'
setEnd "$WORK/rcase" 0.05
if (cd "$WORK/rcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.run1 2>&1); then
    setEnd "$WORK/rcase" 0.1
    if (cd "$WORK/rcase" && "$BUILD/vela" > log.run2 2>&1); then
        check "restarted 0.1" "$WORK/ref/0.1" "$WORK/rcase/0.1"
    else echo "FAIL: restarted run stopped"; tail -n 3 "$WORK/rcase/log.run2"; fail=1; fi
else
    echo "FAIL: first run stopped"; tail -n 3 "$WORK/rcase/log.run1"; fail=1
fi
# Decomposed (2 processors), restarted at 0.05, reconstructed.
tar -xzf "$DATA/case.tar.gz" -C "$WORK" --transform 's,^gcase,pcase,'
setEnd "$WORK/pcase" 0.05
MPIRUN=(mpirun -np 2)
[ "$(id -u)" = 0 ] && MPIRUN=(mpirun --allow-run-as-root --oversubscribe -np 2)
if (cd "$WORK/pcase" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    "${MPIRUN[@]}" "$BUILD/vela" -parallel > log.run1 2>&1 && setEnd . 0.1 &&
    "${MPIRUN[@]}" "$BUILD/vela" -parallel > log.run2 2>&1 &&
    "$BUILD/vela" reconstructParMesh -latestTime > log.reconstructParMesh 2>&1 &&
    "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1); then
    check "decomposed restarted 0.1" "$WORK/pref/0.1" "$WORK/pcase/0.1"
else
    echo "FAIL: decomposed run stopped"; tail -n 5 "$WORK"/pcase/log.* | tail -n 8; fail=1
fi
# Coarsening next to the processor boundary, decomposed.
rm -rf "${WORK:?}/coarsen" "${WORK:?}/coarsenRef"
tar -xzf "$DATA/coarsen.tar.gz" -C "$WORK"
for scheme in cn backward; do
    d="$WORK/coarsen-$scheme"
    rm -rf "${d:?}" && cp -r "$WORK/coarsen" "$d"
    if [ $scheme = backward ]; then
        sed -i 's/default CrankNicolson 0.9;/default backward;/' "$d/system/fvSchemes"
        setEnd "$d" 0.15
        t=0.15
    else
        t=0.2
    fi
    if (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        "${MPIRUN[@]}" "$BUILD/vela" -parallel > log.run 2>&1); then
        for p in 0 1; do
            check "coarsen $scheme processor$p $t" "$WORK/coarsenRef/$scheme/processor$p" "$d/processor$p/$t"
        done
    else
        echo "FAIL: coarsen $scheme run stopped"; tail -n 5 "$d/log.run"; fail=1
    fi
done
mkdir -p "$WORK/bad" && cp "$WORK/ref/0.1/"* "$WORK/bad/"
"$PY" - "$WORK/bad/U" <<'PYEOF'
import sys
p = sys.argv[1]; s = open(p).read()
i = s.index('internalField')
j = s.index('(', s.index('(', i) + 1)
k = s.index(' ', j)
s = s[:j + 1] + repr(float(s[j + 1:k]) + 0.01) + s[k:]
open(p, 'w').write(s)
PYEOF
if "$PY" "$COMPARE" "$WORK/bad" "$WORK/gcase/0.1" 1e-10 U > /dev/null 2>&1; then
    echo "FAIL: control (changed U) passed"; fail=1
else echo "PASS: control fails as it should"; fi
[ $fail = 0 ] && echo "crankNicolsonRefine2412: all checks passed"
exit $fail

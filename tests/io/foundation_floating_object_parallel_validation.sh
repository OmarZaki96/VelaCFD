#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's incompressibleVoF/floatingObject tutorial
# (a rigidBodyMotion mover with the refiner topology changer) decomposed
# over 2 processors, on a coarse copy of the tutorial mesh (10 x 10 x 15
# blocks, 1417 cells after subsetMesh, refined up to 3195) with tight
# solvers and a fixed time step, 20 steps (0.2 s; 15 refinements, 6
# unrefinements). It checks what a decomposed run of a moving, refining
# mesh needs:
# - the refiner works on the whole mesh at its moved points, and the
#   mover's initial points, weights and held displacements of the new
#   points follow it, each processor taking its part;
# - the face velocity Uf that OpenFOAM 13 interpolates on the faces a
#   change touched takes the cell across on processor faces;
# - fluxes mapped through a change keep their sign where a processor
#   orients a face against the whole mesh;
# - OpenFOAM 13 evaluates the processor patches after a change (no stale
#   mapped values, unlike v1912).
# The refinement history must be OpenFOAM 13's (stored from its serial
# run), and each processor's alpha.water, U, p_rgh, phi, k and epsilon must
# match a serial Vela run of the same case cell by cell (compare_refined.py
# --part), at 0.1 and 0.2 s. (OpenFOAM 13's own decomposed run of this case
# departs from its serial run after the second refinement; on the tutorial
# mesh Vela's 2- and 4-processor runs match OpenFOAM 13's serial run to
# 1e-8 over 5 steps.)
# Must-fail control: the decomposed run with the body 0.1% heavier.
# Skipped where mpirun is missing.
#
# The stored input (the mesh after OpenFOAM 13's blockMesh and subsetMesh,
# the fields after its setFields) is data/foundationFloatingObject/case.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored history.
#
# Usage: tests/io/foundation_floating_object_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_floating_object_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_floating_object_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationFloatingObject"
COMPARE="$HERE/../solvers/compare_refined.py"
TOL=${VELA_FLOATING_OBJECT_TOL:-1e-7}
TIMES="0.1 0.2"
FIELDS="alpha.water U p_rgh phi k epsilon"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

setUp() {  # dir
    rm -rf "$1"
    mkdir -p "$1/constant/polyMesh" "$1/0"
    cp -r "$DATA/case/system" "$1/"
    cp "$DATA"/case/constant/[a-z]* "$1/constant/" 2>/dev/null || true
    local f
    for f in "$DATA"/case/constant/polyMesh/*.gz; do gunzip -c "$f" > "$1/constant/polyMesh/$(basename "$f" .gz)"; done
    for f in "$DATA"/case/0/*.gz; do gunzip -c "$f" > "$1/0/$(basename "$f" .gz)"; done
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method simple;' 'simpleCoeffs { n (2 1 1); }' > "$1/system/decomposeParDict"
}

history() {  # log
    grep -E "^(Refined|Unrefined) " "$1" || true
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref"
    (cd "$WORK/ref" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; tail -n 20 "$WORK/ref/log.foamRun"; exit 1; }
    history "$WORK/ref/log.foamRun" > "$DATA/changes.txt"
    echo "history written to $DATA/changes.txt ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

if ! command -v mpirun > /dev/null; then
    echo "SKIP foundation floatingObject parallel validation: no mpirun"
    exit 0
fi
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"

runSerial() {  # dir
    (cd "$1" && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}
runParallel() {  # dir
    (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null) ||
        { tail -n 20 "$1/log.vela"; exit 1; }
}
compareAll() {  # dir
    local t p ok=0
    for t in $TIMES; do
        for p in 0 1; do
            # shellcheck disable=SC2086
            python3 "$COMPARE" --part "$1/processor$p" "$t" "$WORK/serial" "$t" "$TOL" $FIELDS || ok=1
        done
    done
    return $ok
}

fail=0
setUp "$WORK/serial"
runSerial "$WORK/serial"
setUp "$WORK/parallel"
runParallel "$WORK/parallel"
for c in serial parallel; do
    history "$WORK/$c/log.vela" > "$WORK/$c/changes.txt"
    if ! cmp -s "$DATA/changes.txt" "$WORK/$c/changes.txt"; then
        echo "  $c: refinement history differs from OpenFOAM 13's:"
        diff "$DATA/changes.txt" "$WORK/$c/changes.txt" | head -n 10
        fail=1
    fi
done
grep -q "Unrefined" "$DATA/changes.txt" || { echo "  the reference has no unrefinement"; fail=1; }
if compareAll "$WORK/parallel"; then
    echo "PASS floatingObject on 2 processors ($(wc -l < "$DATA/changes.txt") mesh changes)"
else
    echo "FAIL floatingObject on 2 processors"; fail=1
fi

setUp "$WORK/control"
sed -i 's/^\( *rho  *\)500;/\1500.5;/' "$WORK/control/constant/dynamicMeshDict"
grep -q "500.5;" "$WORK/control/constant/dynamicMeshDict"
runParallel "$WORK/control"
if compareAll "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the body's density"; fail=1
else
    echo "PASS must-fail control (body density 500 -> 500.5)"
fi

[ "$fail" = 0 ] && echo "== foundation floatingObject parallel validation: PASS" ||
    { echo "== foundation floatingObject parallel validation: FAIL"; exit 1; }

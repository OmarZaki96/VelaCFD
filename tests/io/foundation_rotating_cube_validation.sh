#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's incompressibleVoF/rotatingCube tutorial
# (a cube turning in water inside a sphere of non-conformal couples, the
# stationary part refined on alpha.water) against stored OpenFOAM 13
# results, on a coarse copy of the tutorial mesh (1968 cells, refined up to
# 3417), with tight pressure tolerances and a fixed time step, refining
# every second step for 40 steps (0.04 s; 19 refinements, 15
# unrefinements). It checks what the moving couple, the mover's cellZone
# and the refiner's cellZone do together:
# - the wall velocity of the couple's original faces (movingWallVelocity) is
#   the motion of their unstitched centres, with the normal part of the
#   stitched faces' mesh flux;
# - the refiner works on the unstitched mesh (OpenFOAM 13 disconnects the
#   couple first): the new face and cell middles and the face velocities
#   it interpolates use the unstitched geometry;
# - only the refiner's cellZone is refined (the buffer layers and the
#   unrefinement are not limited to it), a cell is a candidate when its
#   error is above zero;
# - the solidBody mover's new points take the inverse of the last motion
#   only inside its cellZone;
# - after an unrefinement a merged face of a condition that does not set
#   its value on update (the symmetry planes here) keeps its mapped value,
#   the mean of its parts, until the pressure solve: the laplacian's
#   non-orthogonal correction sees it.
# U, p_rgh, alpha.water and phi are compared cell by cell matched by
# position (compare_refined.py) at 0.02 and 0.04 s.
# Must-fail control: omega -60 -> -60.06 rpm.
# Surfaces (MAKE_SURFACE_REFERENCE=1 with OpenFOAM 13 sourced rewrites them):
# the same run with the tutorial's patchSurface(patch=cube) and
# isoSurface(alpha.water 0.5) functions, cut again after each mesh change
# and after the step's motion; their 0.04 s VTK files must be identical to
# OpenFOAM 13's (the iso surface's points within 1e-4, all but 1%:
# compare_vtk_surfaces.py). The iso surface crosses the couple: its point
# values there weigh the cells on both sides by the coupled share of each
# original face.
# Decomposed (skipped where mpirun is missing): the same case on 3
# processors (simple (3 1 1), cutting through the couple and the refined
# region), split by vela decomposePar, run with mpirun vela -parallel, each
# processor's part compared with the same stored serial results. It checks
# that the stitch follows the refined whole mesh (every processor stitches
# it, the faceless nonConformalProcessorCyclic patches kept), that the
# refiner's cellZone is the whole mesh's, and that a face velocity on a
# processor face is interpolated again when either side's change touches
# it (the split point of a merged cell is on one processor only).
#
# The stored input (the mesh after OpenFOAM 13's blockMesh and
# createNonConformalCouples nonCoupleStationary nonCoupleRotating, and the
# fields after its setFields) is data/foundationRotatingCube/case.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored results.
#
# Usage: tests/io/foundation_rotating_cube_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_rotating_cube_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_rotating_cube_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationRotatingCube"
REF="$DATA/ref"
COMPARE="$HERE/../solvers/compare_refined.py"
TOL=${VELA_ROTATING_CUBE_TOL:-1e-10}
TIMES="0.02 0.04"
FIELDS="alpha.water U p_rgh phi"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

setUp() {  # dir
    rm -rf "$1"
    mkdir -p "$1/constant/polyMesh" "$1/0"
    cp -r "$DATA/case/system" "$1/"
    cp "$DATA"/case/constant/[a-z]* "$1/constant/" 2>/dev/null || true
    local f
    for f in "$DATA"/case/constant/polyMesh/*.gz; do gunzip -c "$f" > "$1/constant/polyMesh/$(basename "$f" .gz)"; done
    for f in "$DATA"/case/0/*.gz; do gunzip -c "$f" > "$1/0/$(basename "$f" .gz)"; done
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref"
    (cd "$WORK/ref" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; tail -n 20 "$WORK/ref/log.foamRun"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t/polyMesh"
        for f in $FIELDS; do gzip -9 -n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
        for f in $MESH; do gzip -9 -n -c "$WORK/ref/$t/polyMesh/$f" > "$REF/$t/polyMesh/$f.gz"; done
    done
    grep -E "^(Refined|Unrefined) " "$WORK/ref/log.foamRun" > "$REF/changes.txt"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

addSurfaces() {  # dir
    printf '\nfunctions\n{\n    #includeFunc patchSurface(patch=cube)\n    #includeFunc isoSurface(isoField=alpha.water, isoValue=0.5)\n}\n' >> "$1/system/controlDict"
}
SURFACES="patchSurface:postProcessing/patchSurface(patch=cube)/0.04/patch.vtk isoSurface:postProcessing/isoSurface(isoField=alpha.water,isoValue=0.5)/0.04/isoSurface.vtk"
if [ "${MAKE_SURFACE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/sref"; addSurfaces "$WORK/sref"
    (cd "$WORK/sref" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; tail -n 20 "$WORK/sref/log.foamRun"; exit 1; }
    for s in $SURFACES; do gzip -9 -n -c "$WORK/sref/${s#*:}" > "$DATA/${s%%:*}.vtk.gz"; done
    echo "surface references written to $DATA"
    exit 0
fi

r="$WORK/reference"
rm -rf "$r"; mkdir -p "$r/constant"
for t in $TIMES; do
    mkdir -p "$r/$t/polyMesh"
    for f in $FIELDS; do gunzip -c "$REF/$t/$f.gz" > "$r/$t/$f"; done
    for f in $MESH; do gunzip -c "$REF/$t/polyMesh/$f.gz" > "$r/$t/polyMesh/$f"; done
done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compareAll() {  # dir
    local t ok=0
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$r" "$t" "$1" "$t" "$TOL" $FIELDS || ok=1
    done
    return $ok
}

fail=0
setUp "$WORK/case"
runVela "$WORK/case"
grep -E "^(Refined|Unrefined) " "$WORK/case/log.vela" > "$WORK/case/changes.txt" || true
if ! cmp -s "$REF/changes.txt" "$WORK/case/changes.txt"; then
    echo "  refinement history differs from OpenFOAM 13's:"
    diff "$REF/changes.txt" "$WORK/case/changes.txt" | head -n 10
    fail=1
fi
grep -q "Unrefined" "$REF/changes.txt" || { echo "  the reference has no unrefinement"; fail=1; }
if compareAll "$WORK/case"; then
    echo "PASS rotatingCube ($(wc -l < "$REF/changes.txt") mesh changes)"
else
    echo "FAIL rotatingCube"; fail=1
fi

setUp "$WORK/surfaces"
addSurfaces "$WORK/surfaces"
runVela "$WORK/surfaces"
gunzip -c "$DATA/isoSurface.vtk.gz" > "$WORK/surfaces/isoSurface.ref.vtk"
for s in $SURFACES; do
    if [ "${s%%:*}" = isoSurface ]; then
        # Points where the mesh's y = 0 plane holds alpha.water 0.5 to the
        # last bit are cut by round-off (the inlet's faces): a few may move.
        if python3 "$HERE/compare_vtk_surfaces.py" "$WORK/surfaces/isoSurface.ref.vtk" "$WORK/surfaces/${s#*:}" 1e-4 0.01; then
            echo "PASS rotatingCube isoSurface on the refined moving mesh"
        else
            echo "FAIL rotatingCube isoSurface differs from OpenFOAM 13's"; fail=1
        fi
        continue
    fi
    if gunzip -c "$DATA/${s%%:*}.vtk.gz" | cmp -s - "$WORK/surfaces/${s#*:}"; then
        echo "PASS rotatingCube ${s%%:*} on the refined moving mesh"
    else
        echo "FAIL rotatingCube ${s%%:*} differs from OpenFOAM 13's"; fail=1
    fi
done

setUp "$WORK/control"
sed -i 's/omega           -60 \[rpm\];/omega           -60.06 [rpm];/' "$WORK/control/constant/dynamicMeshDict"
grep -q -- "-60.06 \[rpm\]" "$WORK/control/constant/dynamicMeshDict"
runVela "$WORK/control"
if compareAll "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the rotation"; fail=1
else
    echo "PASS must-fail control (omega -60 -> -60.06 rpm)"
fi

if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    setUp "$WORK/parallel"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 3;' 'method simple;' 'simpleCoeffs { n (3 1 1); }' > "$WORK/parallel/system/decomposeParDict"
    (cd "$WORK/parallel" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 3 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null) ||
        { echo "decomposed vela run failed"; tail -n 20 "$WORK/parallel/log.vela"; exit 1; }
    ok=0
    for t in $TIMES; do
        for p in 0 1 2; do
            # shellcheck disable=SC2086
            python3 "$COMPARE" --part "$WORK/parallel/processor$p" "$t" "$r" "$t" "$TOL" $FIELDS || ok=1
        done
    done
    if [ "$ok" = 0 ]; then
        echo "PASS rotatingCube on 3 processors"
    else
        echo "FAIL rotatingCube on 3 processors"; fail=1
    fi
else
    echo "SKIP decomposed rotatingCube: no mpirun"
fi

[ "$fail" = 0 ] && echo "== foundation rotatingCube validation: PASS" ||
    { echo "== foundation rotatingCube validation: FAIL"; exit 1; }

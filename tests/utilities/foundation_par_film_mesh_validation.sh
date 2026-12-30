#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The decomposed mesh steps of OpenFOAM 13's multiRegion/film/hotBoxes on a
# small case (make_foundation_par_film_mesh_case.py, 4 processors), against
# the processor meshes OpenFOAM 13 wrote (stored gzipped in
# tests/utilities/data/foundationParFilmMesh; CI has no OpenFOAM 13):
#  - subsetMesh -parallel -region fluid -noFields (one removed box across
#    the processor boundaries): the fluid processor meshes, byte for byte;
#  - extrudeToRegionMesh -parallel -region fluid: the fluid processor meshes
#    byte for byte, and each film processor mesh by an order-free signature
#    (mesh_signature.py: cells and patch faces by their centres). OpenFOAM 13
#    extrudes on each processor and numbers the film's points, faces and
#    processor patches in that order; VelaCFD extrudes the merged mesh and
#    decomposes the film with each cell on its fluid cell's processor.
# Must-fail control: a subset box one cell narrower must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation_par_film_mesh_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_par_film_mesh_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_par_film_mesh_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationParFilmMesh"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMPI_MCA_rmaps_base_oversubscribe=1 OMP_NUM_THREADS=1

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

fluidMeshes() {  # case, out file: the fluid processor meshes
    local f
    for f in processor0 processor1 processor2 processor3; do
        python3 "$HERE/case_bundle.py" "$1" "$1/.bundle" \
            "$f/constant/fluid/polyMesh/points" "$f/constant/fluid/polyMesh/faces" \
            "$f/constant/fluid/polyMesh/owner" "$f/constant/fluid/polyMesh/neighbour" \
            "$f/constant/fluid/polyMesh/boundary"
        cat "$1/.bundle"
    done > "$2"
    rm -f "$1/.bundle"
}

steps() {  # case dir, out dir
    local c=$1 o=$2 p
    mkdir -p "$o"
    (cd "$c" && "$BUILD/vela" blockMesh -region fluid > log.blockMesh 2>&1)
    (cd "$c" && "$BUILD/vela" decomposePar -region fluid -noFields > log.decomposePar 2>&1)
    (cd "$c" && mpirun -np 4 "${V[@]}" subsetMesh -parallel -region fluid -noFields > log.subsetMesh 2>&1)
    fluidMeshes "$c" "$o/subset"
    (cd "$c" && mpirun -np 4 "${V[@]}" extrudeToRegionMesh -parallel -region fluid > log.extrude 2>&1)
    fluidMeshes "$c" "$o/extrudeFluid"
    for p in 0 1 2 3; do
        echo "=== processor$p film"
        python3 "$HERE/mesh_signature.py" "$c/processor$p/constant/film/polyMesh"
    done > "$o/extrudeFilm"
}
STEPS="subset extrudeFluid extrudeFilm"

rm -rf "$WORK/case"
python3 "$HERE/make_foundation_par_film_mesh_case.py" "$WORK/case"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v subsetMesh >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    steps "$WORK/case" "$WORK/out"
    mkdir -p "$REF"
    for s in $STEPS; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS; do
        if cmp -s <(gunzip -c "$REF/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from OpenFOAM 13's"; r=1
        fi
    done
    return $r
}

fail=0
steps "$WORK/case" "$WORK/out" || { echo "vela failed"; tail -5 "$WORK/case"/log.*; exit 1; }
if compare "$WORK/out"; then echo "PASS"; else echo "FAIL"; fail=1; fi

echo "== must-fail control (subset box one cell narrower)"
rm -rf "$WORK/control"
python3 "$HERE/make_foundation_par_film_mesh_case.py" "$WORK/control"
sed -i 's/(0.4 0.5 0.2) (0.8 0.9 0.5)/(0.4 0.5 0.2) (0.7 0.9 0.5)/' "$WORK/control/system/fluid/subsetMeshDict"
steps "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the subset box"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== foundationParFilmMesh validation: PASS"; else echo "== foundationParFilmMesh validation: FAIL"; exit 1; fi

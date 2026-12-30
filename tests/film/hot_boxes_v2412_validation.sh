#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a cloud landing on a region surface film under
# OpenFOAM v2412's rules, serial and decomposed: v2412's hotBoxes tutorial
# (reactingParcelFoam, thermoSingleLayer film on the floor and on four
# boxes, two film-coupled patches) on a 10 x 10 x 15 block mesh, the
# injectors lowered to z = 0.7 so that parcels reach the film within the
# run, deltaT 5e-4 fixed, 0 -> 0.085 s (170 steps, 16 parcels taken by the
# film through splashBai's dry absorption; at step 180 a parcel leaves on a
# near-tie that the smoother's cell order decides, so the run stops before
# it). It covers:
#   - v2412 KinematicSurfaceFilm: a splash interaction's absorption gives
#     the film mass, momentum and impingement pressure but no energy (v1912
#     gave mass*hs); the film temperature where parcels land stays at the
#     film's own;
#   - decomposed (2 processors, simple 2 1 1, the cut through the boxes):
#     a film with two coupled patches, the parcels' film interaction on
#     either processor, and the processor values of the film's pressure
#     terms. OpenFOAM's correctBoundaryConditions of pPrimary and pSp sends
#     the cell values before the mapped patch pushes the new ones, so each
#     processor patch holds the values across from before this step's push;
#     the film's capillary/impingement pressure gradient across a processor
#     face uses them;
#   - the cloud's film counters summed over the processors, and v2412's
#     "mass absorbed" line.
# OpenFOAM v1912, which CI installs, has neither form, so the results are
# compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/film/data/hotBoxesV2412/ref (serial) and refpar (2 processors,
# reconstructed; v2412's contact angle samples are drawn per processor, so
# its serial and decomposed runs differ). The mesh is v2412's (blockMesh,
# topoSet, extrudeToRegionMesh), stored with the case.
#
# Fields U, T, H2O, p, k, epsilon and the film's Uf, deltaf, Tf, phi must
# agree within 1e-8 of their largest reference value (they agree to ~2e-12),
# and the parcels the film absorbed must match OpenFOAM's (16 serial, 9
# decomposed). The mapped patches' unread uniformValue is left out of 0/U.
# Must-fail controls:
# the injectors' speed 3.03 m/s instead of 3 (serial and decomposed).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/film/hot_boxes_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "hot_boxes_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: hot_boxes_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/hotBoxesV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
PRIMARY="U T H2O p k epsilon"
FILM="Uf deltaf Tf phi"
END=0.085
# OpenFOAM v2412's parcels absorbed by the film at the end (serial, decomposed).
ABSORBED_SERIAL=16
ABSORBED_PAR=9

fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}
decomposeDict() {
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\n' \
        > "$1/system/decomposeParDict"
    cp "$1/system/decomposeParDict" "$1/system/wallFilmRegion/"
}
saveRef() {  # time-dir out-dir
    rm -rf "${2:?}"
    mkdir -p "$2/wallFilmRegion"
    for f in $PRIMARY; do gzip -9nc "$1/$f" > "$2/$f.gz"; done
    for f in $FILM; do gzip -9nc "$1/wallFilmRegion/$f" > "$2/wallFilmRegion/$f.gz"; done
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v reactingParcelFoam > /dev/null || { echo "MAKE_REFERENCE=1 needs OpenFOAM v2412 sourced"; exit 1; }
    s="$WORK/ofSerial"
    fresh "$s"
    (cd "$s" && reactingParcelFoam > log.run 2>&1)
    p="$WORK/ofParallel"
    fresh "$p"
    decomposeDict "$p"
    (cd "$p" && decomposePar > log.decomposePar 2>&1 && decomposePar -region wallFilmRegion > log.decomposeParFilm 2>&1 &&
        mpirun -np 2 --oversubscribe reactingParcelFoam -parallel > log.run 2>&1 &&
        reconstructPar > log.reconstructPar 2>&1 && reconstructPar -region wallFilmRegion > log.reconstructParFilm 2>&1)
    saveRef "$s/$END" "$DATA/ref"
    saveRef "$p/$END" "$DATA/refpar"
    grep "parcels absorbed" "$s/log.run" | tail -1
    grep "parcels absorbed" "$p/log.run" | tail -1
    echo "reference written to $DATA/ref and $DATA/refpar"
    exit 0
fi

unpack() {  # stored out
    rm -rf "${2:?}"
    mkdir -p "$2/wallFilmRegion"
    for f in $PRIMARY; do gunzip -c "$1/$f.gz" > "$2/$f"; done
    for f in $FILM; do gunzip -c "$1/wallFilmRegion/$f.gz" > "$2/wallFilmRegion/$f"; done
}
unpack "$DATA/ref" "$WORK/ref"
unpack "$DATA/refpar" "$WORK/refpar"

if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
runSerial() {
    (cd "$1" && OMP_NUM_THREADS=1 "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela"; return 1; }
}
runDecomposed() {
    decomposeDict "$1"
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$1" && "$VELA" decomposePar > log.decomposePar 2>&1 &&
        "$VELA" decomposePar -region wallFilmRegion > log.decomposeParFilm 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$VELA" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$VELA" reconstructPar > log.reconstructPar 2>&1 &&
        "$VELA" reconstructPar -region wallFilmRegion > log.reconstructParFilm 2>&1) ||
        { tail -20 "$1"/log.* 2>/dev/null; return 1; }
}
compare() {  # case-dir ref-dir parcels-absorbed
    local ok=0 n
    # shellcheck disable=SC2086 # lists of field names
    python3 "$FIELDS" "$1/$END" "$2" "$TOL" $PRIMARY || ok=1
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/wallFilmRegion" "$2/wallFilmRegion" "$TOL" $FILM || ok=1
    n=$(grep "parcels absorbed" "$1/log.vela" | tail -1 | awk '{print $NF}')
    if [ "$n" = "$3" ]; then echo "  parcels absorbed: $n"; else
        echo "  parcels absorbed: $n, OpenFOAM v2412 $3  FAILED"
        ok=1
    fi
    grep -q "mass absorbed" "$1/log.vela" || { echo "  no \"mass absorbed\" line  FAILED"; ok=1; }
    return $ok
}
# control label run-function ref-dir parcels-absorbed: the injectors' speed
# 3.03, must fail
control() {
    local c="$WORK/control-$1"
    fresh "$c"
    sed -i 's/Umag            constant 3.0;/Umag            constant 3.03;/' "$c/constant/reactingCloud1Properties"
    if cmp -s "$c/constant/reactingCloud1Properties" "$DATA/case/constant/reactingCloud1Properties"; then
        echo "must-fail control ($1, Umag 3.03): the edit changed nothing"
        fail=1
    elif ! "$2" "$c"; then
        echo "must-fail control ($1, Umag 3.03): the run failed"
        fail=1
    elif compare "$c" "$3" "$4" > "$c/compare.log" 2>&1; then
        echo "must-fail control ($1, Umag 3.03) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($1, Umag 3.03): fails as required"
    fi
}

fail=0
echo "== serial, against stored OpenFOAM v2412 results"
c="$WORK/serial"
fresh "$c"
if runSerial "$c"; then compare "$c" "$WORK/ref" $ABSORBED_SERIAL || { echo "FAILED"; fail=1; }; else
    echo "serial run FAILED"
    fail=1
fi
control serial runSerial "$WORK/ref" $ABSORBED_SERIAL

if ! command -v mpirun > /dev/null; then
    echo "== decomposed: SKIPPED (mpirun not found)"
else
    echo "== decomposed on 2 processors, against OpenFOAM v2412's 2-processor run"
    p="$WORK/par"
    fresh "$p"
    if runDecomposed "$p"; then compare "$p" "$WORK/refpar" $ABSORBED_PAR || { echo "FAILED"; fail=1; }; else
        echo "decomposed run FAILED"
        fail=1
    fi
    control decomposed runDecomposed "$WORK/refpar" $ABSORBED_PAR
fi

if [ $fail = 0 ]; then echo "== v2412 hotBoxes film and cloud (serial and decomposed): PASS"; else
    echo "== v2412 hotBoxes film and cloud: FAIL"
    exit 1
fi

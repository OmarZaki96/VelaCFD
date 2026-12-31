#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 13 user's own stirred tank, decomposed,
# stopped, restarted and reconstructed, against stored OpenFOAM 13 results.
# The case (data/foundationMrfRestart/case) is a 2-D annulus made with
# blockMesh, an MRF rotor zone from topoSet, and four wall baffles made with
# createBaffles from a dictionary in the master/slave spelling; transient
# incompressibleFluid with backward time stepping, pRefPoint on a cell face,
# fieldAverage, probes and forces. Vela runs the whole chain itself:
# blockMesh, topoSet, createBaffles -overwrite, decomposePar (2), the solver
# to 0.1 s on 2 processes, endTime raised to 0.2 with foamDictionary, the
# restart, reconstructPar. It checks:
#  - createBaffles leaves the fields alone in an OpenFOAM 13 case (OpenFOAM
#    13 does unless the dictionary says `fields yes`), so the baffle entries
#    the user wrote in 0/U and 0/p stay;
#  - the restart finds each processor's own start time (MRF read the case's);
#  - the face velocity Uf that OpenFOAM 13 keeps with MRF (ddtCorr with a
#    backward ddt differed from the second step), read and written as Uf and
#    Uf_0;
#  - pRefPoint on a face takes the cell OpenFOAM 13 takes (a point-in-cell
#    test, not the nearest centre: the pressure level differed).
# Vela and OpenFOAM 13 agree to about 1e-12; tolerance 1e-8.
# Must-fail control: rotor speed 60 -> 60.6 rpm.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_mrf_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_mrf_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_mrf_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationMrfRestart"
REF="$DATA/reference"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_MRF_RESTART_TOL:-1e-8}
END=0.2
NAMES="U p Uf UMean pMean UPrime2Mean"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS
command -v mpirun > /dev/null || { echo "SKIP: no mpirun"; exit 0; }
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
export OMP_NUM_THREADS=1

setUp() {  # dir rpm
    rm -rf "$1"; cp -r "$DATA/case" "$1"
    sed -i "s/omega *60 \[rpm\]/omega $2 [rpm]/" "$1/constant/MRFProperties"
    grep -q "omega $2 \[rpm\]" "$1/constant/MRFProperties" || { echo "cannot set omega"; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 60
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        createBaffles > log.createBaffles 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 foamRun -parallel > log.run1 2>&1 &&
        foamDictionary -entry endTime -set $END system/controlDict > /dev/null &&
        $MPIRUN -np 2 foamRun -parallel > log.run2 2>&1 && reconstructPar > log.reconstructPar 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1 &&
        "$BUILD/vela" createBaffles > log.createBaffles 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 "$BUILD/vela" -parallel > log.run1 2>&1 &&
        "$BUILD/vela" foamDictionary -entry endTime -set $END system/controlDict > /dev/null &&
        $MPIRUN -np 2 "$BUILD/vela" -parallel > log.run2 2>&1 &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
fail=0
setUp "$WORK/case" 60
runVela "$WORK/case"
for f in U p; do
    if cmp -s "$WORK/case/0/$f" "$DATA/case/0/$f"; then
        echo "PASS createBaffles left 0/$f as the user wrote it"
    else
        echo "FAIL createBaffles rewrote 0/$f in an OpenFOAM 13 case"; fail=1
    fi
done
for p in 0 1; do
    if [ -s "$WORK/case/processor$p/$END/Uf" ] && [ -s "$WORK/case/processor$p/$END/Uf_0" ]; then
        echo "PASS processor$p writes Uf and Uf_0"
    else
        echo "FAIL processor$p lacks Uf or Uf_0 at $END"; fail=1
    fi
done
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS decomposed MRF run, restarted and reconstructed"
else
    echo "FAIL decomposed MRF run, restarted and reconstructed"; fail=1
fi
setUp "$WORK/control" 60.6
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the rotor speed"; fail=1
else
    echo "PASS must-fail control (rotor speed 60 -> 60.6 rpm)"
fi
[ "$fail" = 0 ] && echo "== foundation MRF restart validation: PASS" ||
    { echo "== foundation MRF restart validation: FAIL"; exit 1; }

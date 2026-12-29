#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412 circuitBoardCooling with its 1D thermal baffle
# (compressible::thermalBaffle1D, thickness 5 mm, kappa 1, qs = 100 W/m2;
# the tutorial's 3D baffle left out), 2 SIMPLE iterations with tight
# linear solvers, serial and decomposed on 10 processors (simple 10 1 1).
# The 10-way split puts the cut on the baffle: its two sides are on
# different processors (2 and 3), so each side's condition takes the other
# side's face temperatures from another processor.
#
# The case (data/v2412Baffle1DDecomposed/case) is the tutorial after
# OpenFOAM v2412's blockMesh and createBaffles (the 0/ files in the written
# form createBaffles leaves). Stored OpenFOAM v2412 results at time 2:
# ref (serial) and refpar (OpenFOAM's own 10-processor run, reconstructed).
#
# Decomposed comparisons: T in the cells and T on the two baffle patches.
# OpenFOAM's own serial and 10-processor runs differ by up to 1e-2 in U
# after one iteration (the flux is the small difference of the buoyancy and
# p_rgh terms, which round-off in the converged p_rgh solve moves), so by
# 3e-5 K in the cell temperatures (Vela: 6e-6 K from OpenFOAM's 10-processor
# run), and by 8e-9 K on the baffle faces (Vela: 3e-9 K). The cell
# temperatures are compared within OpenFOAM's own spread; the baffle faces
# carry the check. The must-fail control (qs 101 W/m2, decomposed) moves the
# baffle temperatures by 7e-3 K.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
set -euo pipefail
trap 'echo "v2412_baffle1d_decomposed_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_baffle1d_decomposed_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412Baffle1DDecomposed"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/../functionObjects/compare_patch_values.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
BAFFLES="baffleFacesThermoBaffle1D_master baffleFacesThermoBaffle1D_slave"

fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}
decomposeDict() {
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 10;\nmethod simple;\ncoeffs { n (10 1 1); }\n' \
        > "$1/system/decomposeParDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v buoyantSimpleFoam > /dev/null || { echo "MAKE_REFERENCE=1 needs OpenFOAM v2412 sourced"; exit 1; }
    s="$WORK/ofSerial"
    fresh "$s"
    (cd "$s" && buoyantSimpleFoam > log.run 2>&1)
    p="$WORK/ofParallel"
    fresh "$p"
    decomposeDict "$p"
    (cd "$p" && decomposePar > log.decomposePar 2>&1 && mpirun -np 10 --oversubscribe buoyantSimpleFoam -parallel > log.run 2>&1 &&
        reconstructPar > log.reconstructPar 2>&1)
    mkdir -p "$DATA/ref" "$DATA/refpar"
    for f in T U k epsilon nut p_rgh; do
        gzip -nc "$s/2/$f" > "$DATA/ref/$f.gz"
        gzip -nc "$p/2/$f" > "$DATA/refpar/$f.gz"
    done
    echo "reference written to $DATA/ref and $DATA/refpar"
    exit 0
fi

ref="$WORK/ref"
refpar="$WORK/refpar"
mkdir -p "$ref" "$refpar"
for f in T U k epsilon nut p_rgh; do
    gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"
    gunzip -c "$DATA/refpar/$f.gz" > "$refpar/$f"
done

if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
runDecomposed() {
    decomposeDict "$1"
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$1" && "$VELA" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 10 "$VELA" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$VELA" reconstructPar > log.reconstructPar 2>&1) || { tail -20 "$1"/log.* 2>/dev/null; return 1; }
}
comparePar() {  # case-dir
    local ok=0
    python3 "$FIELDS" "$1/2" "$refpar" 5e-4 T@300 || ok=1
    # shellcheck disable=SC2086 # BAFFLES is a list of patch names
    python3 "$PATCHES" "$1/2" "$refpar" 1e-10 T $BAFFLES || ok=1
    return $ok
}

fail=0
echo "== serial, against stored OpenFOAM v2412 results"
c="$WORK/serial"
fresh "$c"
(cd "$c" && OMP_NUM_THREADS=1 "$VELA" -strict > log.vela 2>&1) || { tail -20 "$c/log.vela"; exit 1; }
python3 "$FIELDS" "$c/2" "$ref" 1e-8 U k epsilon nut p_rgh@100000 || { echo "FAILED"; fail=1; }
python3 "$FIELDS" "$c/2" "$ref" 1e-5 T@300 || { echo "FAILED"; fail=1; }
# shellcheck disable=SC2086 # BAFFLES is a list of patch names
python3 "$PATCHES" "$c/2" "$ref" 1e-12 T $BAFFLES || { echo "FAILED"; fail=1; }

if ! command -v mpirun > /dev/null; then
    echo "== decomposed: SKIPPED (mpirun not found)"
else
    echo "== decomposed on 10 processors (baffle sides on different processors), against OpenFOAM v2412's 10-processor run"
    p="$WORK/par"
    fresh "$p"
    if runDecomposed "$p"; then comparePar "$p" || { echo "FAILED"; fail=1; }; else
        echo "decomposed run FAILED"
        fail=1
    fi
    pc="$WORK/parControl"
    fresh "$pc"
    sed -i 's/^\(        qs  *\)uniform 100;/\1uniform 101;/' "$pc/0/T"
    if cmp -s "$pc/0/T" "$DATA/case/0/T"; then
        echo "must-fail control (decomposed, qs 101): the edit changed nothing"
        fail=1
    elif ! runDecomposed "$pc"; then
        echo "must-fail control (decomposed, qs 101): the run failed"
        fail=1
    elif comparePar "$pc" > "$pc/compare.log" 2>&1; then
        echo "must-fail control (decomposed, qs 101) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control (decomposed, qs 101): fails as required"
    fi
fi

if [ $fail = 0 ]; then echo "v2412 thermalBaffle1D (serial and decomposed): all checks PASSED"; else
    echo "v2412 thermalBaffle1D: FAILED"
    exit 1
fi

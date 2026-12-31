#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's hotRoomWithThermalShell tutorial
# (buoyantPimpleFoam, kEpsilon, fvDOM radiation): the two ceiling patches
# carry compressible::thermalShell, a 1 mm conducting shell solved on the
# finite-area mesh of their faces (Ts_ceilingShell) with the gas radiative
# flux qr, an external heat transfer coefficient (faOptions
# externalHeatFluxSource, coefficient mode) and contactHeatFluxSource. The
# "ceiling.*" entry gives each ceiling patch its own shell model on the
# same area mesh, as in v2412. The mesh is made with Vela's blockMesh,
# topoSet, createPatch and makeFaMesh (polyMeshPatches ( "ceiling.*" ), a
# v2412 regular expression).
# OpenFOAM v1912, which CI installs, has no thermal shells, so the results
# are compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/heatTransfer/data/v2412HotRoomThermalShell/ref (time 5, 17 digits).
#
# The case (data/.../case) is the tutorial with tight linear solvers and 5
# time steps. Every field must agree within 1e-6 of its largest reference
# value (they agree to ~1e-9 or better; the shell temperature to ~1e-15).
# Must-fail controls: the external heat transfer coefficient 10.1 instead of
# 10, the shell without qr, and the shell 1.01 mm thick. Determinism: a
# second run writes identical bytes.
# Decomposed: Vela's decomposePar, mpirun -np 2 vela -parallel, Vela's
# reconstructPar (simple (2 1 1), the area mesh cut across the ceiling)
# against OpenFOAM v2412's own 2-processor run (data/.../refpar: OpenFOAM's
# serial and 2-processor shell temperatures differ by ~5e-6 themselves);
# the 1.01 mm shell decomposed the same way must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/heatTransfer/v2412_hot_room_thermal_shell_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_hot_room_thermal_shell_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_hot_room_thermal_shell_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412HotRoomThermalShell"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-6
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# runVela dir: mesh, area mesh, solve
runVela() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" topoSet > log.topoSet 2>&1 &&
        "$VELA" createPatch -overwrite > log.createPatch 2>&1 && "$VELA" makeFaMesh > log.makeFaMesh 2>&1 &&
        "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1"/log.* 2>/dev/null; return 1; }
}

# decomposeDict dir: 2 processors, simple (2 1 1)
decomposeDict() {
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\n' \
        > "$1/system/decomposeParDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        createPatch -overwrite > log.createPatch 2>&1 && makeFaMesh > log.makeFaMesh 2>&1 &&
        buoyantPimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref/finite-area"
    for f in T U k epsilon nut p_rgh G; do gzip -9c "$c/5/$f" > "$DATA/ref/$f.gz"; done
    gzip -9c "$c/5/finite-area/Ts_ceilingShell" > "$DATA/ref/finite-area/Ts_ceilingShell.gz"
    p="$WORK/referencePar"
    fresh "$p"
    decomposeDict "$p"
    (cd "$p" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        createPatch -overwrite > log.createPatch 2>&1 && makeFaMesh > log.makeFaMesh 2>&1 &&
        decomposePar > log.decomposePar 2>&1 && mpirun -np 2 buoyantPimpleFoam -parallel > log.run 2>&1 &&
        reconstructPar > log.reconstructPar 2>&1)
    rm -rf "${DATA:?}/refpar"
    mkdir -p "$DATA/refpar/finite-area"
    for f in T U k epsilon nut p_rgh G; do gzip -9c "$p/5/$f" > "$DATA/refpar/$f.gz"; done
    gzip -9c "$p/5/finite-area/Ts_ceilingShell" > "$DATA/refpar/finite-area/Ts_ceilingShell.gz"
    echo "reference written to $DATA/ref and $DATA/refpar"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref/finite-area"
for f in T U k epsilon nut p_rgh G finite-area/Ts_ceilingShell; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done

refpar="$WORK/refpar"
rm -rf "$refpar"
mkdir -p "$refpar/finite-area"
for f in T U k epsilon nut p_rgh G finite-area/Ts_ceilingShell; do gunzip -c "$DATA/refpar/$f.gz" > "$refpar/$f"; done

compare() {  # case-dir [reference]
    local ok=0 r=${2:-$ref}
    python3 "$FIELDS" "$1/5" "$r" "$TOL" T@300 U k epsilon nut p_rgh@100000 G || ok=1
    python3 "$FIELDS" "$1/5/finite-area" "$r/finite-area" "$TOL" Ts_ceilingShell@300 || ok=1
    return $ok
}

if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
# runDecomposed dir: mesh, area mesh, decompose, solve on 2 processors, reconstruct
runDecomposed() {
    decomposeDict "$1"
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" topoSet > log.topoSet 2>&1 &&
        "$VELA" createPatch -overwrite > log.createPatch 2>&1 && "$VELA" makeFaMesh > log.makeFaMesh 2>&1 &&
        "$VELA" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$VELA" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$VELA" reconstructPar > log.reconstructPar 2>&1) || { tail -20 "$1"/log.* 2>/dev/null; return 1; }
}

fail=0
echo "== v2412 hotRoomWithThermalShell, 5 time steps, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for f in T U k epsilon finite-area/Ts_ceilingShell; do cmp -s "$c/5/$f" "$d/5/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

if ! command -v mpirun > /dev/null; then
    echo "== decomposed: SKIPPED (mpirun not found)"
else
    echo "== decomposed on 2 processors, against stored OpenFOAM v2412 2-processor results"
    p="$WORK/par"
    fresh "$p"
    if runDecomposed "$p"; then compare "$p" "$refpar" || { echo "FAILED"; fail=1; }; else
        echo "decomposed run FAILED"
        fail=1
    fi
    pc="$WORK/parControl"
    fresh "$pc"
    sed -i 's/^\(        thickness  *\)1e-3;/\11.01e-3;/' "$pc/0/T"
    if ! runDecomposed "$pc"; then
        echo "must-fail control (decomposed, shell 1.01 mm): the run failed"
        fail=1
    elif compare "$pc" "$refpar" > "$pc/compare.log" 2>&1; then
        echo "must-fail control (decomposed, shell 1.01 mm) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control (decomposed, shell 1.01 mm): fails as required"
    fi
fi

# control label file sed-expression
control() {
    local label=$1 file=$2 expr=$3 ctl="$WORK/control"
    fresh "$ctl"
    sed -i "$expr" "$ctl/$file"
    if cmp -s "$ctl/$file" "$DATA/case/$file"; then
        echo "must-fail control ($label): the edit changed nothing"
        fail=1
        return
    fi
    runVela "$ctl" || { echo "must-fail control ($label): the run failed"; fail=1; return; }
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($label): fails as required"
    fi
}
echo "== must-fail controls"
control "external h 10.1" system/faOptions 's/^\(    h  *\)10;/\110.1;/'
control "shell without qr" 0/T 's/^\(        qr  *\)qr;/\1none;/'
control "shell 1.01 mm" 0/T 's/^\(        thickness  *\)1e-3;/\11.01e-3;/'

if [ $fail = 0 ]; then
    echo "== v2412 hotRoomWithThermalShell validation: PASS"
else
    echo "== v2412 hotRoomWithThermalShell validation: FAIL"
    exit 1
fi

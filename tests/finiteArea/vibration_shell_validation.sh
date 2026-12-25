#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's vibrationShell condition (acousticFoam
# with a KirchhoffShell plate on a finite-area mesh, clampedPlate edges) and
# the externalFileSource finite-area option (an ensight pressure series,
# FilterField smoothing, planar mapping, linear time interpolation).
#
# Case (authored for this gate, tests/finiteArea/vibration_shell/): a box of
# 10 x 8 x 5 cells, the plate on its z = 0 wall, a smooth initial
# displacement and a non-uniform load ps, 20 steps of 1e-6 s. Variants:
#
#   A  nSubCycles 2, f0 0.04                       (the tutorial's settings)
#   B  nSubCycles 1, nNonOrthCorr 1, f0, f1 and f2 (two solves per evolve)
#   C  nSubCycles 3, no damping
#   D  A + externalFileSource, C binary ensight, filterRadius/filterSweeps,
#      active from 5e-6 s for 1e-5 s
#   E  B + externalFileSource, ascii ensight, no filter (the second solve at
#      the same time index adds no source, as v2412)
#   F  C + externalFileSource, binary, filter, active from the start
#   G  A in OpenFOAM v2606's form: region "vibration", fields ws, h, ps
#      without a suffix, mechanical solid properties only
#   H  D in v2606's form with `suffixing default` (ws_vibration, ...) and
#      the options in system/finite-area/faOptions
#   I  C + externalFileSource, binary, no filter, the samples on the plate's
#      own 10 x 8 quads (float positions): the planar interpolation's frame
#      corners tie and its rows and columns are collinear after the jitter,
#      so OpenFOAM's frame choice and Delaunay tolerances decide the weights
#
# Except in G, the ensight series is on a coarser, non-matching grid with
# tria3, quad4 and nsided elements. Compared at 2e-5 s with what OpenFOAM v2412 computed
# on the same case (stored in tests/finiteArea/data/v2412VibrationShell, 17
# digits; G and H: OpenFOAM v2606, data/v2606VibrationShell): pa and the
# displacement and acceleration below 1e-10 times the largest value.
# Must-fail control: A with f0 0.0404.
#
# Decomposed runs (AP, DP: A and D split in two along x, the plate across the
# cut): vela decomposePar, the solver on 2 processors, vela reconstructPar,
# compared with OpenFOAM v2412's own 2-processor runs (data/.../AP, DP; its
# serial and 2-processor results differ by ~1e-3 themselves). Must-fail
# control: AP with f0 0.0404.
#
# Usage: tests/finiteArea/vibration_shell_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "vibration_shell_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: vibration_shell_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412VibrationShell"
REF2606="$HERE/data/v2606VibrationShell"
SCRIPTS="$HERE/vibration_shell"
COMPARE="$HERE/../solvers/compare_fields.py"
TOL=1e-10
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

# make <dir> <variant> [f0]; variants ending in P run decomposed
make() {
    local d=$1 v=${2%P} base par=
    [ "$2" != "$v" ] && par=1
    case $v in D|G|H) base=A ;; E) base=B ;; F|I) base=C ;; *) base=$v ;; esac
    rm -rf "${d:?}"
    python3 "$SCRIPTS/make_case.py" "$d" "$base" ${3:+"$3"}
    case $v in
        D) python3 "$SCRIPTS/make_ensight.py" "$d/constant/sampled/window" 1
           python3 "$SCRIPTS/add_fa_options.py" "$d" 1 5e-06 ;;
        E) python3 "$SCRIPTS/make_ensight.py" "$d/constant/sampled/window" 0
           python3 "$SCRIPTS/add_fa_options.py" "$d" 0 5e-06 ;;
        F) python3 "$SCRIPTS/make_ensight.py" "$d/constant/sampled/window" 1
           python3 "$SCRIPTS/add_fa_options.py" "$d" 1 0 ;;
        G) python3 "$SCRIPTS/to_v2606.py" "$d" none ;;
        H) python3 "$SCRIPTS/make_ensight.py" "$d/constant/sampled/window" 1
           python3 "$SCRIPTS/add_fa_options.py" "$d" 1 5e-06
           python3 "$SCRIPTS/to_v2606.py" "$d" default ;;
        I) python3 "$SCRIPTS/make_ensight.py" "$d/constant/sampled/window" 1 grid
           python3 "$SCRIPTS/add_fa_options.py" "$d" 0 0 ;;
    esac
    if [ -n "$par" ]; then
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\n' \
            > "$d/system/decomposeParDict"
        # shellcheck disable=SC2086 # MPIRUN holds its options
        (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 &&
            "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
            "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
            { echo "  $2: VelaCFD failed"; tail -n 20 "$d"/log.* 2>/dev/null; return 1; }
        return 0
    fi
    (cd "$d" && "$BUILD/vela" blockMesh -case . > log.blockMesh 2>&1 &&
        "$BUILD/vela" makeFaMesh -case . > log.makeFaMesh 2>&1 &&
        OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} "$BUILD/vela" -strict -case . > log.vela 2>&1) ||
        { echo "  $v: VelaCFD failed"; tail -n 20 "$d/log.vela" 2>/dev/null; return 1; }
}

# check <dir> <variant>: 0 when every field matches the reference
check() {
    local ok=0 ref=$REF sfx=_vibrationShell
    case $2 in G) ref=$REF2606 sfx= ;; H) ref=$REF2606 sfx=_vibration ;; esac
    python3 "$COMPARE" "$1/2e-05" "$ref/$2" "$TOL" pa || ok=1
    python3 "$COMPARE" "$1/2e-05/finite-area" "$ref/$2/finite-area" "$TOL" "ws$sfx" "as$sfx" || ok=1
    return $ok
}

fail=0
for v in A B C D E F G H I AP DP; do
    echo "== variant $v"
    if make "$WORK/$v" "$v" && check "$WORK/$v" "$v"; then echo "  $v: PASS"; else echo "  $v: FAIL"; fail=1; fi
done

echo "== must-fail control: A with f0 0.0404"
make "$WORK/control" A 0.0404
if check "$WORK/control" A > "$WORK/control.log" 2>&1; then
    echo "  control: NOT detected"; fail=1
else
    echo "  control: detected (as required)"
fi

echo "== must-fail control: AP with f0 0.0404"
make "$WORK/controlP" AP 0.0404
if check "$WORK/controlP" AP > "$WORK/controlP.log" 2>&1; then
    echo "  decomposed control: NOT detected"; fail=1
else
    echo "  decomposed control: detected (as required)"
fi

[ $fail = 0 ] && echo "vibrationShell (v2412/v2606 KirchhoffShell, externalFileSource) validation: PASS" ||
    { echo "vibrationShell validation: FAIL"; exit 1; }

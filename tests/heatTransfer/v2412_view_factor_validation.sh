#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's viewFactor radiation without face
# agglomeration, on a coarser copy of its multiRegionHeaterRadiation tutorial
# (chtMultiRegionSimpleFoam: two air regions with viewFactor radiation around
# a heater and two solids). v2412's viewFactorsGen no longer agglomerates:
# there is no constant/<region>/finalAgglom, and the radiation model then
# takes every wall face as its own radiating surface. OpenFOAM v1912, which
# CI installs, has neither, so the view factors that v2412's viewFactorsGen
# computed (F, globalFaceFaces, mapDist) and the fields v2412 computed are
# stored in tests/heatTransfer/data/v2412ViewFactor (vf/, ref/: iteration
# 20, 17 digits).
#
# The case (data/.../case) is the tutorial on a (12 6 6) block mesh instead
# of (30 10 10), 20 iterations, tight linear solvers. The mesh is built with
# Vela's utilities, as the tutorial's Allrun.pre does, and must reproduce
# v2412's face order for the stored view factors to apply. The air regions'
# temperatures must agree within 3e-6 of their largest change from 300 K and
# their flow within 1e-5, the solids' temperatures within 1e-8. The air
# results drift apart at the level of the closed rooms' pressure solve:
# v2412 against itself with GAMG instead of PCG for p_rgh differs by 3.6e-7
# (T) and 9.6e-7 (U) after 20 iterations, Vela by 4.9e-7 and 1.3e-6; the
# solids agree to ~1e-10.
# Vela's own viewFactorsGen must write topAir's stored view factor files
# exactly, and a run with its view factors must meet the same tolerances
# (control: distTol 0).
# Must-fail controls: the walls' emissivity 0.99 instead of 1, view factor
# smoothing off, and the heater's conductivity 80.8 instead of 80.
# Determinism: a second run writes identical bytes.
# Decomposed: the same case on 2 processors (see below).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored view
# factors and reference.
#
# Usage: tests/heatTransfer/v2412_view_factor_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_view_factor_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_view_factor_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412ViewFactor"
FIELDS="$HERE/../solvers/compare_fields.py"
END=20
AIR="bottomAir topAir"
SOLIDS="heater leftSolid rightSolid"
VFFILES="F globalFaceFaces mapDist"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# mesh dir tool...: the tutorial's Allrun.pre with the given utility runner
mesh() {
    local d=$1 r
    shift
    (
        cd "$d"
        "$@" blockMesh > log.blockMesh 2>&1
        "$@" topoSet > log.topoSet 2>&1
        cp -r 0.orig 0
        "$@" splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1
        for r in $SOLIDS; do
            rm -f "0/$r/rho" "0/$r/nut" "0/$r/alphat" "0/$r/epsilon" "0/$r/k" "0/$r/U" "0/$r/p_rgh" \
                "0/$r/qr" "0/$r/G" "0/$r/IDefault"
        done
        for r in $AIR $SOLIDS; do "$@" changeDictionary -region "$r" > "log.changeDictionary.$r" 2>&1; done
    )
}

# runVela dir: mesh, stored view factors, solve
runVela() {
    local r f
    mesh "$1" "$VELA" || { echo "meshing failed in $1"; return 1; }
    for r in $AIR; do
        for f in $VFFILES; do gunzip -c "$DATA/vf/$r/$f.gz" > "$1/constant/$r/$f"; done
    done
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    mesh "$c" env
    (
        cd "$c"
        for r in $AIR; do viewFactorsGen -region "$r" > "log.viewFactorsGen.$r" 2>&1; done
        chtMultiRegionSimpleFoam > log.run 2>&1
    )
    rm -rf "${DATA:?}/ref" "${DATA:?}/vf"
    for r in $AIR; do
        mkdir -p "$DATA/vf/$r" "$DATA/ref/$r"
        for f in $VFFILES; do gzip -9c "$c/constant/$r/$f" > "$DATA/vf/$r/$f.gz"; done
        for f in T U p_rgh; do gzip -9c "$c/$END/$r/$f" > "$DATA/ref/$r/$f.gz"; done
    done
    for r in $SOLIDS; do
        mkdir -p "$DATA/ref/$r"
        gzip -9c "$c/$END/$r/T" > "$DATA/ref/$r/T.gz"
    done
    echo "view factors and reference written to $DATA"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
for r in $AIR; do
    mkdir -p "$ref/$r"
    for f in T U p_rgh; do gunzip -c "$DATA/ref/$r/$f.gz" > "$ref/$r/$f"; done
done
for r in $SOLIDS; do
    mkdir -p "$ref/$r"
    gunzip -c "$DATA/ref/$r/T.gz" > "$ref/$r/T"
done

compare() {  # case-dir [solid tolerance]
    local ok=0 r st=${2:-1e-8}
    for r in $AIR; do
        python3 "$FIELDS" "$1/$END/$r" "$ref/$r" 3e-6 T@300 || ok=1
        python3 "$FIELDS" "$1/$END/$r" "$ref/$r" 1e-5 U p_rgh@100000 || ok=1
    done
    for r in $SOLIDS; do python3 "$FIELDS" "$1/$END/$r" "$ref/$r" "$st" T@300 || ok=1; done
    return $ok
}

fail=0
echo "== v2412 multiRegionHeaterRadiation (coarse), 20 iterations, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for r in $AIR; do for f in T U p_rgh qr; do cmp -s "$c/$END/$r/$f" "$d/$END/$r/$f" || same=0; done; done
for r in $SOLIDS; do cmp -s "$c/$END/$r/T" "$d/$END/$r/T" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# Vela's own viewFactorsGen (v2412's: no agglomeration, its ray test and
# area/contour integrals, its file layout). topAir's files must be the
# stored ones exactly (from the FoamFile line on). In bottomAir 13 face pairs
# lie on rays through a triangle corner, which v2412's CGAL tree search
# judges by its node boxes (Vela says so in a notice): mapDist must be
# exact, and the run with Vela's own view factors must meet the same
# tolerances against v2412's results (the solids' 5e-8: those pairs move
# them by 2.5e-8). Must-fail control: distTol 0 (every
# pair by the area integral) in topAir.
vfGen() {  # dir -> 0 when topAir's files and bottomAir's mapDist match
    local r f ok=0
    for r in $AIR; do
        (cd "$1" && "$VELA" viewFactorsGen -region "$r" > "log.viewFactorsGen.$r" 2>&1) || {
            tail -3 "$1/log.viewFactorsGen.$r"
            return 1
        }
        for f in $VFFILES; do
            [ "$r" = bottomAir ] && [ "$f" != mapDist ] && continue
            cmp -s <(gunzip -c "$DATA/vf/$r/$f.gz" | sed -n '/^FoamFile/,$p') <(sed -n '/^FoamFile/,$p' "$1/constant/$r/$f") || {
                echo "  $r/$f differs from v2412's"
                ok=1
            }
        done
    done
    return $ok
}
echo "== viewFactorsGen (v2412) against the stored view factors, then a run with them"
g="$WORK/vfgen"
fresh "$g"
mesh "$g" "$VELA" || { echo "meshing failed in $g"; exit 1; }
if vfGen "$g"; then echo "  topAir F, globalFaceFaces, mapDist and bottomAir mapDist identical"; else echo "FAILED"; fail=1; fi
(cd "$g" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$g/log.vela"; fail=1; }
compare "$g" 5e-8 || { echo "run with Vela's view factors FAILED"; fail=1; }
fresh "$g"
mesh "$g" "$VELA" || { echo "meshing failed in $g"; exit 1; }
printf '\ndistTol 0;\n' >> "$g/constant/topAir/viewFactorsDict"
if vfGen "$g" > "$g/compare.log" 2>&1; then
    echo "must-fail control (distTol 0) PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (distTol 0): fails as required"
fi

# control label sed-expression file...
control() {
    local label=$1 expr=$2 ctl="$WORK/control" f
    shift 2
    fresh "$ctl"
    for f in "$@"; do
        sed -i "$expr" "$ctl/$f"
        if cmp -s "$ctl/$f" "$DATA/case/$f"; then
            echo "must-fail control ($label): the edit changed nothing in $f"
            fail=1
            return
        fi
    done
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
control "wall emissivity 0.99" 's/emissivity      1.0;/emissivity      0.99;/' \
    constant/bottomAir/boundaryRadiationProperties constant/topAir/boundaryRadiationProperties
control "view factor smoothing off" 's/smoothing true;/smoothing false;/' constant/bottomAir/radiationProperties
control "heater kappa 80.8" 's/kappa\( *\)80;/kappa\180.8;/' constant/heater/thermophysicalProperties

# Decomposed run (2 processors): OpenFOAM's decomposePar -allRegions splits
# the regions, split_view_factors.py gives each processor its rows of the
# stored view factors with the columns in the decomposed numbering (as
# viewFactorsGen -parallel writes them), and the global radiosity system is
# solved on every processor. Same tolerances as the serial run; must-fail
# control: the serial columns left unrenumbered. Skipped without mpirun or
# decomposePar.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
runDecomposed() {  # dir renumber|keep
    local r f
    fresh "$1"
    mesh "$1" "$VELA" || { echo "meshing failed in $1"; return 1; }
    for r in $AIR; do
        for f in $VFFILES; do gunzip -c "$DATA/vf/$r/$f.gz" > "$1/constant/$r/$f"; done
    done
    for d in system $(for r in $AIR $SOLIDS; do echo "system/$r"; done); do
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
            > "$1/$d/decomposeParDict"
    done
    (cd "$1" && decomposePar -allRegions > log.decomposePar 2>&1) || { echo "decomposePar failed in $1"; return 1; }
    for r in $AIR; do
        if [ "$2" = keep ]; then
            python3 "$HERE/split_view_factors.py" "$1" "$r" --serial-columns || return 1
        else
            python3 "$HERE/split_view_factors.py" "$1" "$r" || return 1
        fi
    done
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$1" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$VELA" -parallel -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
    (cd "$1" && reconstructPar -allRegions -latestTime > log.reconstructPar 2>&1) || { echo "reconstructPar failed in $1"; return 1; }
}
if ! command -v mpirun > /dev/null || ! command -v decomposePar > /dev/null; then
    echo "== decomposed: SKIPPED (mpirun or decomposePar not found)"
else
    echo "== decomposed (2 processors), against the same v2412 results"
    p="$WORK/decomposed"
    if runDecomposed "$p" renumber; then
        compare "$p" || { echo "FAILED"; fail=1; }
    else
        echo "decomposed run FAILED"; fail=1
    fi
    pc="$WORK/decomposed_control"
    if runDecomposed "$pc" keep > "$WORK/decomposed_control.log" 2>&1 && compare "$pc" >> "$WORK/decomposed_control.log" 2>&1; then
        cat "$WORK/decomposed_control.log"
        echo "must-fail control (serial view factor columns in a decomposed run) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control (serial view factor columns in a decomposed run): fails as required"
    fi
fi

if [ $fail = 0 ]; then
    echo "== v2412 viewFactor validation: PASS"
else
    echo "== v2412 viewFactor validation: FAIL"
    exit 1
fi

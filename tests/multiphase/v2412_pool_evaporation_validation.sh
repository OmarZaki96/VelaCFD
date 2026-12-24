#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's heated walls in
# icoReactingMultiphaseInterFoam, as in v2412's
# multiphase/icoReactingMultiphaseInterFoam/poolEvaporation tutorial: the
# walls use externalWallHeatFluxTemperature with kappaMethod fluidThermo
# (the mixture's kappa + Cp mut/Prt), and the wallHeatFlux and
# multiphaseInterHtcModel function objects report on them. The case
# (data/v2412PoolEvaporation/case) is a closed box of water under air:
# the bottom takes a flux of 4e4 W/m^2 (mode flux), the right wall loses a
# power of 2 W (mode power), and the left wall loses heat to 300 K through
# two resistances in series: a coded h = 20 + 0.5 (Tp - 300), which reads
# the wall's own temperatures, and a 2 mm layer of conductivity 15 (mode
# coefficient). Lee mass transfer is switched off (Tactivate 500), so only
# the heat transfer is tested. OpenFOAM v1912, which CI installs, has no
# such solver forms, so the fields v2412 computed are stored (ref/: 0.012 s,
# 17 digits, and the wallHeatFlux table).
#
# 12 steps of 1 ms with tight linear solvers: T must agree within 1e-8 of
# its largest value, inside and on the three walls, U within 1e-4, p_rgh
# within 1e-9, alpha.liquid within 1e-7, the wallHeatFlux and
# multiphaseInterHtcModel(T) wall values and the wallHeatFlux table within
# 1e-7 (Vela: T 8e-10, walls 1e-9, U 9e-6 from the interface cells, p_rgh
# 8e-11, wall heat flux 4e-9, htc 3e-9).
# Must-fail controls: the bottom flux 4.04e4, the right wall's power -2.02,
# the left wall's Ta 303, its coded h 20.2 + ..., its layer conductivity
# 15.15. (Vela used to evaluate T's boundary again after the energy solve,
# which v2412 does not: the coded h then saw the solved wall temperatures a
# step early, 0.4 K on the left wall.)
# Determinism: a second run writes identical bytes.
#
# The coded h is compiled and run: VELA_ALLOW_SYSTEM_OPERATIONS=1.
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced (as a user other than root:
# v2412 refuses to compile coded entries as root) rewrites the reference.
#
# Usage: tests/multiphase/v2412_pool_evaporation_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_pool_evaporation_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_pool_evaporation_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412PoolEvaporation"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/../functionObjects/compare_patch_values.py"
POST="$HERE/../functionObjects/compare_postprocessing.py"
END=0.012
REFFIELDS="T U p_rgh alpha.liquid wallHeatFlux multiphaseInterHtcModel(T)"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
export VELA_ALLOW_SYSTEM_OPERATIONS=1

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# run dir tool...: mesh, set the pool and solve with the given runner
run() {
    local d=$1
    shift
    (
        cd "$d"
        "$@" blockMesh > log.blockMesh 2>&1
        cp -r 0.orig 0
        "$@" setFields > log.setFields 2>&1
        if [ "$*" = env ]; then
            icoReactingMultiphaseInterFoam > log.run 2>&1
        else
            "$@" -strict > log.vela 2>&1
        fi
    ) || { tail -20 "$d/log.vela" 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    run "$c" env
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref"
    for f in $REFFIELDS; do gzip -9c "$c/$END/$f" > "$DATA/ref/$f.gz"; done
    gzip -9c "$c/postProcessing/wallHeatFlux/0/wallHeatFlux.dat" > "$DATA/ref/wallHeatFlux.dat.gz"
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref/$END" "$ref/postProcessing/wallHeatFlux/0"
for f in $REFFIELDS; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$END/$f"; done
gunzip -c "$DATA/ref/wallHeatFlux.dat.gz" > "$ref/postProcessing/wallHeatFlux/0/wallHeatFlux.dat"

compare() {  # case-dir
    local ok=0 t="$1/$END" r="$ref/$END"
    python3 "$FIELDS" "$t" "$r" 1e-8 T || ok=1
    python3 "$FIELDS" "$t" "$r" 1e-4 U || ok=1
    python3 "$FIELDS" "$t" "$r" 1e-9 p_rgh || ok=1
    python3 "$FIELDS" "$t" "$r" 1e-7 alpha.liquid || ok=1
    python3 "$PATCHES" "$t" "$r" 1e-8 T left right bottom || ok=1
    python3 "$PATCHES" "$t" "$r" 1e-7 wallHeatFlux left bottom || ok=1
    python3 "$PATCHES" "$t" "$r" 1e-7 "multiphaseInterHtcModel(T)" left bottom || ok=1
    python3 "$POST" "$1" "$ref" 1e-7 || ok=1
    return $ok
}

fail=0
echo "== heated pool (icoReactingMultiphaseInterFoam), 12 steps, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
run "$c" "$VELA"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d" "$VELA"
same=1
for f in $REFFIELDS; do cmp -s "$c/$END/$f" "$d/$END/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label sed-expression file
control() {
    local label=$1 expr=$2 f=$3 ctl="$WORK/control"
    fresh "$ctl"
    sed -i "$expr" "$ctl/$f"
    if cmp -s "$ctl/$f" "$DATA/case/$f"; then
        echo "must-fail control ($label): the edit changed nothing in $f"
        fail=1
        return
    fi
    run "$ctl" "$VELA" || { echo "must-fail control ($label): the run failed"; fail=1; return; }
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($label): fails as required"
    fi
}
echo "== must-fail controls"
control "bottom flux 4.04e4" 's/q               uniform 4e4;/q               uniform 4.04e4;/' 0.orig/T
control "right wall power -2.02" 's/Q               constant -2;/Q               constant -2.02;/' 0.orig/T
control "left wall Ta 303" 's/Ta              constant 300;/Ta              constant 303;/' 0.orig/T
control "left wall coded h 20.2 + 0.5 (Tp - 300)" 's/(20.0 + 0.5/(20.2 + 0.5/' 0.orig/T
control "left wall layer conductivity 15.15" 's/kappaLayers     (15);/kappaLayers     (15.15);/' 0.orig/T

if [ $fail = 0 ]; then
    echo "== v2412 pool evaporation validation: PASS"
else
    echo "== v2412 pool evaporation validation: FAIL"
    exit 1
fi

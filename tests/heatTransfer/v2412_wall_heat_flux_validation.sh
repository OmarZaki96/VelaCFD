#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of externalWallHeatFluxTemperature outside multi-region
# cases and of OpenFOAM v2412's wall distance on the patches that are not
# walls, as in v2412's lagrangian/reactingParcelFoam/airRecirculationRoom/
# steady tutorial (rhoSimpleFoam, kOmegaSST, Boussinesq air, a person's body
# heated by a fixed flux). The case (data/v2412WallHeatFlux/case) is a ducted
# box: air enters through an inlet and leaves through an outlet; the floor
# takes a flux of 20 W/m^2 (mode flux), one side wall a power of 10 W (mode
# power), and the roof loses heat to 280 K through a heat transfer
# coefficient and two layers (mode coefficient), each with the fluid's
# kappaEff (kappaMethod fluidThermo). v2412 gives the inlet and outlet the
# distance of their cells (wallDist's zeroGradient patches, which v1912
# never evaluates); kOmegaSST's F2 and so nut on the inlet depend on it.
# OpenFOAM v1912, which CI installs, cannot run v2412's case file forms
# reliably, so the fields v2412 computed are stored (ref/: iteration 20, 17
# digits).
#
# 20 SIMPLE iterations with tight linear solvers: T must agree within 1e-9
# of its largest change from 293 K, U within 1e-9, p within 1e-7 of its
# largest change from 101325 Pa (0.024 Pa), k, omega and nut within 1e-7
# (Vela: T 5e-11, U 6e-11, p 1e-8, nut 4e-9).
# Must-fail controls: the floor's flux 20.2 W/m^2, the side wall's power
# 10.1 W, the roof's coefficient 8.08, its second layer's conductivity 0.22,
# the inlet's start value 293 (its uniformFixedValue keeps the file's 300 K
# until the first iteration, as v2412 does: the starting phi and alphat
# use it), and a v1912 banner in system/controlDict (Vela then follows v1912's wall
# distance rules).
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the reference.
#
# Usage: tests/heatTransfer/v2412_wall_heat_flux_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_wall_heat_flux_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_wall_heat_flux_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412WallHeatFlux"
FIELDS="$HERE/../solvers/compare_fields.py"
END=20
REFFIELDS="T U p k omega nut"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# run dir tool...: mesh and solve with the given runner
run() {
    local d=$1
    shift
    (
        cd "$d"
        "$@" blockMesh > log.blockMesh 2>&1
        cp -r 0.orig 0
        if [ "$*" = env ]; then rhoSimpleFoam > log.run 2>&1; else "$@" -strict > log.vela 2>&1; fi
    ) || { tail -20 "$d/log.vela" 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    run "$c" env
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref"
    for f in $REFFIELDS; do gzip -9c "$c/$END/$f" > "$DATA/ref/$f.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref"
for f in $REFFIELDS; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done

compare() {  # case-dir
    local ok=0
    python3 "$FIELDS" "$1/$END" "$ref" 1e-9 T@293 || ok=1
    python3 "$FIELDS" "$1/$END" "$ref" 1e-9 U || ok=1
    python3 "$FIELDS" "$1/$END" "$ref" 1e-7 p@101325 || ok=1
    python3 "$FIELDS" "$1/$END" "$ref" 1e-7 k omega nut || ok=1
    return $ok
}

fail=0
echo "== heated ducted box (rhoSimpleFoam, kOmegaSST), 20 iterations, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
run "$c" "$VELA"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d" "$VELA"
same=1
for f in T U p k omega nut alphat; do cmp -s "$c/$END/$f" "$d/$END/$f" || same=0; done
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
control "floor flux 20.2" 's/uniform 20;/uniform 20.2;/' 0.orig/T
control "side wall power 10.1" 's/Q               10;/Q               10.1;/' 0.orig/T
control "roof coefficient 8.08" 's/h               uniform 8;/h               uniform 8.08;/' 0.orig/T
control "roof layer conductivity 0.22" 's/kappaLayers     (0.5 0.2);/kappaLayers     (0.5 0.22);/' 0.orig/T
control "inlet start value 293 (uniformFixedValue evaluated at the start)" 's/value uniform 300; }/value uniform 293; }/' 0.orig/T
control "v1912 banner (v1912 wall distance)" 's/Version:  v2412/Version:  v1912/' system/controlDict

if [ $fail = 0 ]; then
    echo "== v2412 wall heat flux validation: PASS"
else
    echo "== v2412 wall heat flux validation: FAIL"
    exit 1
fi

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's implicit region coupling
# (chtMultiRegionFoam with `useImplicit true` on
# compressible::turbulentTemperatureRadCoupledMixed), on its 2DImplicitCyclic
# tutorial: a steel block (leftSolid, 350 K on its far side) heats a box of
# air (rightFluid) whose inlet and outlet are a cyclic pair. With implicit
# coupling the energies of both regions are solved as one matrix every outer
# corrector (the coupled wall faces become faces between the two regions'
# cells), so the wall temperature no longer lags behind. OpenFOAM v1912,
# which CI installs, has no such coupling, so the results are compared with
# what OpenFOAM v2412 computed for the same case, stored in
# tests/heatTransfer/data/v2412ImplicitCyclic/ref (time 0.5, 17 digits).
#
# The case (data/.../case) is the tutorial with ten steps of 0.05 s instead
# of 1e-4 s (so that the implicit coupling matters) and tight linear
# solvers. The mesh is built with Vela's utilities, as the tutorial's
# Allmesh does. The solid temperature must agree within 1e-9 of its largest
# change from 300 K (it agrees to ~1e-13); the fluid temperature within 1e-7
# and the flow within 1e-4 (the slow buoyant flow, at 1e5 Pa, agrees to
# ~3e-6: the round-off of the pressure level, which reaches the fluid
# temperature at ~2e-8).
# Must-fail controls: `useImplicit false` (explicit coupling: solid T 2e-7
# off), the solid's conductivity 80.8 instead of 80 and the air's Cp 1005
# instead of 1000. Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/heatTransfer/v2412_implicit_cyclic_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_implicit_cyclic_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_implicit_cyclic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412ImplicitCyclic"
FIELDS="$HERE/../solvers/compare_fields.py"
END=0.5
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# mesh dir tool...: the tutorial's Allmesh with the given utility runner
mesh() {
    local d=$1
    shift
    (
        cd "$d"
        "$@" blockMesh > log.blockMesh 2>&1
        "$@" topoSet > log.topoSet 2>&1
        "$@" topoSet -dict system/topoSetDict.f1 > log.topoSet.f1 2>&1
        cp -r 0.orig 0
        "$@" splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1
        rm -f 0/leftSolid/nut 0/leftSolid/alphat 0/leftSolid/epsilon 0/leftSolid/k 0/leftSolid/U 0/leftSolid/p_rgh
        for r in leftSolid rightFluid; do "$@" changeDictionary -region $r > log.changeDictionary.$r 2>&1; done
        "$@" createBaffles -region rightFluid -overwrite > log.createBaffles 2>&1
    )
}

# runVela dir: mesh, solve
runVela() {
    mesh "$1" "$VELA" || { echo "meshing failed in $1"; return 1; }
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    mesh "$c" env
    (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref/leftSolid" "$DATA/ref/rightFluid"
    gzip -9c "$c/$END/leftSolid/T" > "$DATA/ref/leftSolid/T.gz"
    for f in T U p_rgh; do gzip -9c "$c/$END/rightFluid/$f" > "$DATA/ref/rightFluid/$f.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref/leftSolid" "$ref/rightFluid"
for f in leftSolid/T rightFluid/T rightFluid/U rightFluid/p_rgh; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done

compare() {  # case-dir
    local ok=0
    python3 "$FIELDS" "$1/$END/leftSolid" "$ref/leftSolid" 1e-9 T@300 || ok=1
    python3 "$FIELDS" "$1/$END/rightFluid" "$ref/rightFluid" 1e-7 T@300 || ok=1
    python3 "$FIELDS" "$1/$END/rightFluid" "$ref/rightFluid" 1e-4 U p_rgh@100000 || ok=1
    return $ok
}

fail=0
echo "== v2412 2DImplicitCyclic, 10 steps of 0.05 s, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
grep -q "Solving energy coupled regions" "$c/log.vela" || { echo "no coupled energy solve in the log  FAILED"; fail=1; }
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for f in leftSolid/T rightFluid/T rightFluid/U rightFluid/p_rgh; do cmp -s "$c/$END/$f" "$d/$END/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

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
control "useImplicit false" 's/useImplicit     true;/useImplicit     false;/' \
    system/leftSolid/changeDictionaryDict system/rightFluid/changeDictionaryDict
control "solid kappa 80.8" 's/kappa   80;/kappa   80.8;/' constant/leftSolid/thermophysicalProperties
control "air Cp 1005" 's/Cp\( *\)1000;/Cp\11005;/' constant/rightFluid/thermophysicalProperties

if [ $fail = 0 ]; then
    echo "== v2412 2DImplicitCyclic validation: PASS"
else
    echo "== v2412 2DImplicitCyclic validation: FAIL"
    exit 1
fi

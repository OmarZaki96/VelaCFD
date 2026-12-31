#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's pressure reference in a transient
# `solver fluid` case with an incompressible thermo, against stored
# OpenFOAM 13 results: a closed 2-D lid-driven water cavity (heRhoThermo,
# rhoConst, hConst, laminar) with a hot lid, 5 PIMPLE steps. OpenFOAM 13's
# pressureReference sets pRefCell/pRefValue whenever the thermo is
# incompressible, transient runs included (v1912 and v2412 rhoPimpleFoam
# set it only in steady runs). Without it the closed domain's pressure
# equation is singular and the flow differed by 45%.
# Must-fail control: the same case without pRefCell/pRefValue.
#
# Usage: tests/io/foundation_fluid_pref_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_fluid_pref_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_fluid_pref_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationFluidPRef"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-9
END=0.05
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

prepare() {  # dir
    rm -rf "$1"
    cp -r "$DATA/case" "$1"
    gunzip -f "$1"/constant/polyMesh/*.gz
}

prepare "$WORK/case"
prepare "$WORK/control"
sed -i '/pRefCell\|pRefValue/d' "$WORK/control/system/fvSolution"
mkdir -p "$WORK/ref"
cp -r "$DATA/ref/$END" "$WORK/ref/"
gunzip -f "$WORK/ref/$END"/*.gz

fail=0
for d in case control; do
    (cd "$WORK/$d" && "$BUILD/vela" > log.vela 2>&1) || { tail -20 "$WORK/$d/log.vela"; exit 1; }
done
if python3 "$FIELDS" "$WORK/case/$END" "$WORK/ref/$END" "$TOL" U p T rho phi; then
    echo "PASS rhoConst closed cavity with pRefCell (fluid, transient)"
else
    echo "FAIL rhoConst closed cavity with pRefCell (fluid, transient)"; fail=1
fi
if python3 "$FIELDS" "$WORK/control/$END" "$WORK/ref/$END" "$TOL" U p T rho phi > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the pressure reference"; fail=1
else
    echo "PASS must-fail control (no pRefCell)"
fi
exit $fail

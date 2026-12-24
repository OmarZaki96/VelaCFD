#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's multiRegion/CHT/coolingCylinder2D
# tutorial (foamMultiRun { fluid fluid; solid solid; }): water (eConst,
# rhoConst) in kOmegaSST cross flow past a solid cylinder heated by a
# heatSource fvModel, coupled through coupledTemperature.
#
# Checked: OpenFOAM 13's eddyDiffusivity heat flux
# (-fvc::laplacian(kappaEff, T) - fvm::laplacianCorrection(alphaEff, he),
# not fvm::laplacian(alphaEff, he)) with the coupled wall's coefficients of
# the current step; the solid's isotropic form (-fvc::laplacian(kappa, T) -
# fvm::laplacianCorrection(kappa/Cv, e)) on the cylinder's non-orthogonal
# cells, whose gradient sees the wall temperatures just evaluated (e's face
# values of the last evaluation: solid T 9e-3 off); zeroGradient p_rgh keeping its p - rho gh - pRef value
# until the first solve (constrainPressure sets only fixedFluxPressure);
# OpenFOAM 13's bound(), whose non-positive face values take the bounded
# cell's value.
# OpenFOAM v1912, which CI installs, cannot run Foundation cases, so the
# results are compared with what OpenFOAM 13 computed for the same case,
# stored in tests/io/data/foundationCoolingCylinder2D/ref (time 0.05, 17
# digits).
#
# The case (data/.../case) is the tutorial with linear convection (the
# tutorial's limited schemes turn round-off into 1e-6 differences in a few
# steps), corrected solid laplacians, tight linear solvers and 5 time steps. The mesh is made with
# Vela's blockMesh and splitMeshRegions -cellZones -overwrite. Every field
# must agree within 1e-8 of its largest reference value (temperatures
# relative to their change from 297 K; they agree to ~1e-10 or better).
# Must-fail controls: heat source 5.05e7 instead of 5e7 W/m^3, Prt 0.86
# instead of 0.85, and unityLewisEddyDiffusivity (OpenFOAM 13's
# fvm::laplacian(alphaEff, he) form) instead of eddyDiffusivity.
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_cooling_cylinder_2d_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_cooling_cylinder_2d_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_cooling_cylinder_2d_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationCoolingCylinder2D"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
END=0.05
FLUID_NAMES="T@297 U k omega nut alphat p_rgh"
SOLID_NAMES="T@297"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
unset VELA_V1912_FORMS

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# runVela dir: mesh, regions, solve
runVela() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 &&
        "$VELA" splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
        "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1"/log.* 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && splitMeshRegions -cellZones -overwrite > log.split 2>&1 &&
        foamMultiRun > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref/fluid" "$DATA/ref/solid"
    for f in T U k omega nut alphat p_rgh; do gzip -9c "$c/$END/fluid/$f" > "$DATA/ref/fluid/$f.gz"; done
    gzip -9c "$c/$END/solid/T" > "$DATA/ref/solid/T.gz"
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref/fluid" "$ref/solid"
for f in fluid/T fluid/U fluid/k fluid/omega fluid/nut fluid/alphat fluid/p_rgh solid/T; do
    gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"
done

compare() {  # case-dir
    local ok=0
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/fluid" "$ref/fluid" "$TOL" $FLUID_NAMES || ok=1
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/solid" "$ref/solid" "$TOL" $SOLID_NAMES || ok=1
    return $ok
}

fail=0
echo "== OpenFOAM 13 coolingCylinder2D, 5 time steps, against stored OpenFOAM 13 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for f in fluid/T fluid/U fluid/k fluid/omega solid/T; do cmp -s "$c/$END/$f" "$d/$END/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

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
control "heat source 5.05e7" constant/solid/fvModels 's/^\(    q  *\)5e7;/\15.05e7;/'
control "Prt 0.86" constant/fluid/thermophysicalTransport 's/^\(    Prt  *\)0.85;/\10.86;/'
control "unityLewisEddyDiffusivity" constant/fluid/thermophysicalTransport \
    's/^\(    model  *\)eddyDiffusivity;/\1unityLewisEddyDiffusivity;/'

if [ $fail = 0 ]; then
    echo "== OpenFOAM 13 coolingCylinder2D validation: PASS"
else
    echo "== OpenFOAM 13 coolingCylinder2D validation: FAIL"
    exit 1
fi

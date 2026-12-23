#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's momentumError and exprField function
# objects and of turbulenceFields with Spalart-Allmaras, as in v2412's
# incompressible/simpleFoam/airFoil2D tutorial (whose function objects the
# case keeps: momentumError, div(phi), turbulenceFields k epsilon nut nuEff
# R devReff L I, and mag of turbulenceProperties:R), momentumError on a
# cell zone grown by one layer (cellZones, nLayers: computed on the zone's
# sub-mesh, whose exposed faces are an empty patch, and written as
# momentErrorMap, zero outside the zone), and of
# compressible/rhoSimpleFoam/squareBend's exprField pair: a total pressure
# pTot, then set back to p where a fieldMask of pos() and cellZone() holds
# (action modify); a vector exprField without dimensions takes those of
# its expression. The case
# (data/v2412MomentumError/case) is a sheared 2-D channel with a wall at the
# bottom and the tutorial's freestream conditions on the other sides,
# simpleFoam with one non-orthogonal corrector and the tutorial's field
# relaxation of p (which blends p's boundary values; freestreamPressure's
# snGrad, and so momentError on the free-stream patches, comes from its
# coefficients). v2412 estimates k and epsilon of Spalart-Allmaras from
# nuTilda, fv1 and the strain rate. OpenFOAM v1912, which CI installs, has
# neither, so the fields v2412 computed are stored (ref/: iteration 10, 17
# digits).
#
# 10 SIMPLE iterations with tight linear solvers: every field within 1e-9
# of its largest magnitude, momentError also on the inlet and outlet faces
# (Vela: 1e-12 or better).
# Must-fail controls: the fieldMask radius 2.4, the Spalart-Allmaras Cv1
# 7.2, momentErrorMap without the halo layer (nLayers 0), the p relaxation 0.31 (moves the blended freestreamPressure face
# values), and a v1912 banner in system/controlDict (Vela then refuses
# Spalart-Allmaras k in turbulenceFields, as v1912 has none).
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the reference.
#
# Usage: tests/functionObjects/v2412_momentum_error_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_momentum_error_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_momentum_error_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412MomentumError"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/compare_patch_values.py"
END=10
TP=turbulenceProperties
REFFIELDS="U p nuTilda nut momentError momentErrorMap magR pTot Urel $TP:k $TP:epsilon $TP:R $TP:L $TP:I $TP:nuEff $TP:devReff"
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
        if [ "$*" = env ]; then simpleFoam > log.run 2>&1; else "$@" -strict > log.vela 2>&1; fi
    ) || { tail -20 "$d/log.vela" 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    run "$c" env
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref"
    # (colons left out of the stored names)
    for f in $REFFIELDS; do gzip -9c "$c/$END/$f" > "$DATA/ref/${f//:/_}.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref"
for f in $REFFIELDS; do gunzip -c "$DATA/ref/${f//:/_}.gz" > "$ref/$f"; done

compare() {  # case-dir
    local ok=0 f
    for f in $REFFIELDS; do python3 "$FIELDS" "$1/$END" "$ref" 1e-9 "$f" || ok=1; done
    python3 "$PATCHES" "$1/$END" "$ref" 1e-9 momentError inlet outlet walls || ok=1
    return $ok
}

fail=0
echo "== sheared channel (simpleFoam, Spalart-Allmaras), 10 iterations, against stored OpenFOAM v2412 results"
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
# Written forms: zeroGradient patches and the expression's dimensions.
for f in pTot Urel; do
    if ! diff <(grep '^dimensions' "$c/$END/$f"; sed -n '/^boundaryField/,$p' "$c/$END/$f") \
        <(grep '^dimensions' "$ref/$f"; sed -n '/^boundaryField/,$p' "$ref/$f") > /dev/null; then
        echo "  $f: written form differs from v2412's  FAILED"
        fail=1
    fi
done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label sed-expression file [refused]: with "refused" the run must
# stop with a refusal
control() {
    local label=$1 expr=$2 f=$3 ctl="$WORK/control"
    fresh "$ctl"
    sed -i "$expr" "$ctl/$f"
    if cmp -s "$ctl/$f" "$DATA/case/$f"; then
        echo "must-fail control ($label): the edit changed nothing in $f"
        fail=1
        return
    fi
    if [ "${4:-}" = refused ]; then
        if run "$ctl" "$VELA" > /dev/null 2>&1; then
            echo "must-fail control ($label) PASSED: the run was not refused"
            fail=1
        elif grep -q "unsupported" "$ctl/log.vela"; then
            echo "  must-fail control ($label): refused as required"
        else
            tail -5 "$ctl/log.vela"
            echo "must-fail control ($label): failed without a refusal"
            fail=1
        fi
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
control "fieldMask radius 2.4" 's/(mag(pos()) < 2.5)/(mag(pos()) < 2.4)/' system/controlDict
control "Spalart-Allmaras Cv1 7.2" 's/printCoeffs         on;/printCoeffs on; SpalartAllmarasCoeffs { Cv1 7.2; }/' constant/turbulenceProperties
control "momentumError nLayers 0" 's/nLayers         1;/nLayers         0;/' system/controlDict
control "p relaxation 0.31" 's/    fields { p 0.3; }/    fields { p 0.31; }/' system/fvSolution
control "v1912 banner (no Spalart-Allmaras k in turbulenceFields)" 's/Version:  v2412/Version:  v1912/' system/controlDict refused

if [ $fail = 0 ]; then
    echo "== v2412 momentumError validation: PASS"
else
    echo "== v2412 momentumError validation: FAIL"
    exit 1
fi

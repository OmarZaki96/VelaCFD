#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's fluid/stackPlume flow (without its
# particle cloud) against stored OpenFOAM 13 results: a buoyant Boussinesq
# wind (atmBoundaryLayerInlet velocity, k and epsilon; nutkAtmRoughWallFunction
# on the ground, the tutorial's #include of the whole boundary-layer
# dictionary) over a 10 x 10 m stack inlet (flowRateInletVelocity 20 m/s,
# turbulentIntensityKineticEnergyInlet, turbulentMixingLengthDissipationRateInlet,
# 398 K), freestreamVelocity/freestreamPressure on the outlet, buoyantKEpsilon,
# limitTemperature with ${${FOAM_CASE}/0/T!TWind} bounds, on a 9-block
# blockMesh (the tutorial's snappyHexMesh stack replaced by a ground face).
# OpenFOAM 13 facts checked: the freestreamPressure patch keeps its file
# values until the first pressure solution (no evaluation before the
# equation, which the non-orthogonal correction's gradient sees), and
# kEpsilon's boundEpsilon is a field assignment, which bounds the faces of
# the assignable patches too (outlet, stack inlet) and leaves the
# atmospheric inlet's profile (valueFraction 1 at construction).
# 10 steps of 0.05 s, tolerance 1e-9 (T relative to its rise above 298 K);
# upwind convection of the turbulence and energy (limitedLinear on uniform
# starting fields flips on round-off).
# Must-fail control: stack velocity 20 -> 20.2 m/s.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_stack_plume_flow_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_stack_plume_flow_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_stack_plume_flow_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationStackPlumeFlow"
CMP="$HERE/../solvers/compare_fields.py"
TOL=${VELA_STACK_PLUME_TOL:-1e-9}
END=0.5
NAMES="U p_rgh p T@298 k epsilon nut alphat"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

fresh() {  # dir
    rm -rf "${1:?}"
    cp -r "$REF/case" "$1"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    fresh "$WORK/of"
    (cd "$WORK/of" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
    for f in U p_rgh p T k epsilon nut alphat; do
        gzip -9nc "$WORK/of/$END/$f" > "$REF/reference/$f.gz"
    done
    echo "reference rewritten in $REF/reference"
    exit 0
fi

mkdir -p "$WORK/reference"
for f in "$REF"/reference/*.gz; do
    gunzip -c "$f" > "$WORK/reference/$(basename "$f" .gz)"
done

run() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

fresh "$WORK/vela"
run "$WORK/vela"
echo "== flow at $END s"
python3 "$CMP" "$WORK/vela/$END" "$WORK/reference" "$TOL" $NAMES

echo "== must-fail control: stack velocity 20 -> 20.2 m/s"
fresh "$WORK/control"
sed -i 's/^UStack 20;/UStack 20.2;/' "$WORK/control/0/U"
grep -q '^UStack 20.2;' "$WORK/control/0/U"
run "$WORK/control"
if python3 "$CMP" "$WORK/control/$END" "$WORK/reference" "$TOL" U k epsilon; then
    echo "control passed: the comparison does not see the stack velocity"
    exit 1
fi
echo "foundation_stack_plume_flow_validation.sh: OK"

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's coupled parcel cloud (the restructured
# Lagrangian library's dynamicParcelCloud fvModel,
# `#includeModel dynamicParcelCloud(name=cloud)`) against stored OpenFOAM 14
# results, on the case of foundationStackPlumeCloud with fixed-value wind
# inlets in place of the OpenFOAM 13 atmospheric boundary layer conditions
# (patchInjection, gravity, SchillerNaumann drag, turbulentDispersion,
# escape and stick walls, cellPoint carrier velocity). OpenFOAM 14 facts
# checked: the eddy time scale is the smaller of k/epsilon and the
# crossing time; the cloud moves at the first PIMPLE iteration, and its
# momentum source stays in the momentum equation of every later iteration
# (OpenFOAM 13 clears it after the first), so the nOuterCorrectors 2 run
# fails without it. OpenFOAM 14 writes no Uturb, tTurb or fractionTurb.
# Two runs of 10 steps of 0.05 s: nOuterCorrectors 1 with all fields, and
# nOuterCorrectors 2 (U and the particles). Tolerance 1e-9 (T relative to
# its rise above 298 K); the particles' cell, face and tet labels must be
# equal.
# Must-fail control: mass flow rate 4 -> 4.4 kg/s.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/foundation14_stack_plume_cloud_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation14_stack_plume_cloud_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation14_stack_plume_cloud_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundation14StackPlumeCloud"
CMP="$HERE/../solvers/compare_fields.py"
CMPL="$HERE/compare_lagrangian13.py"
TOL=${VELA_STACK_PLUME_CLOUD_TOL:-1e-9}
END=0.5
NAMES="U p_rgh p T@298 k epsilon nut alphat"
CLOUD="cell face faceTri coordinates U d number rho"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

fresh() {  # dir nOuterCorrectors
    rm -rf "${1:?}"
    cp -r "$REF/case" "$1"
    sed -i "s/nOuterCorrectors 2;/nOuterCorrectors $2;/" "$1/system/fvSolution"
    grep -q "nOuterCorrectors $2;" "$1/system/fvSolution"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    for n in 1 2; do
        fresh "$WORK/of$n" "$n"
        (cd "$WORK/of$n" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
        mkdir -p "$REF/reference/n$n/cloud"
        fields="U"
        [ "$n" = 1 ] && fields="U p_rgh p T k epsilon nut alphat"
        for f in $fields; do
            gzip -9nc "$WORK/of$n/$END/$f" > "$REF/reference/n$n/$f.gz"
        done
        for f in $CLOUD; do
            gzip -9nc "$WORK/of$n/$END/Lagrangian/cloud/$f" > "$REF/reference/n$n/cloud/$f.gz"
        done
    done
    echo "reference rewritten in $REF/reference"
    exit 0
fi

for n in 1 2; do
    mkdir -p "$WORK/reference/n$n"
    for f in "$REF/reference/n$n"/*.gz; do
        gunzip -c "$f" > "$WORK/reference/n$n/$(basename "$f" .gz)"
    done
done

run() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

fresh "$WORK/vela1" 1
run "$WORK/vela1"
echo "== nOuterCorrectors 1: flow at $END s"
python3 "$CMP" "$WORK/vela1/$END" "$WORK/reference/n1" "$TOL" $NAMES
echo "== nOuterCorrectors 1: particles"
python3 "$CMPL" "$REF/reference/n1/cloud" "$WORK/vela1/$END/Lagrangian/cloud" "$TOL" $CLOUD

fresh "$WORK/vela2" 2
run "$WORK/vela2"
echo "== nOuterCorrectors 2: U at $END s"
python3 "$CMP" "$WORK/vela2/$END" "$WORK/reference/n2" "$TOL" U
echo "== nOuterCorrectors 2: particles"
python3 "$CMPL" "$REF/reference/n2/cloud" "$WORK/vela2/$END/Lagrangian/cloud" "$TOL" $CLOUD

echo "== must-fail control: mass flow rate 4 -> 4.4 kg/s"
fresh "$WORK/control" 1
sed -i 's/massFlowRate    4 \[kg\/s\];/massFlowRate    4.4 [kg\/s];/' "$WORK/control/0/Lagrangian/cloud/number"
grep -q 'massFlowRate    4.4 \[kg/s\];' "$WORK/control/0/Lagrangian/cloud/number"
run "$WORK/control"
if python3 "$CMP" "$WORK/control/$END" "$WORK/reference/n1" "$TOL" U k epsilon; then
    echo "control passed: the comparison does not see the cloud"
    exit 1
fi
echo "foundation14_stack_plume_cloud_validation.sh: OK"

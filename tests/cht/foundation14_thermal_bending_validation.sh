#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's solidDisplacement region in foamMultiRun
# (a small multiRegion/CHT/thermalBending) against stored OpenFOAM 14
# results: a heated plate (heatSource fvModel, planeStress, thermalStress,
# solidDisplacementThermo properties without a thermoType) clamped on a
# cooled constSolidThermo block, both steady, coupled through
# coupledTemperature on mapped walls whose faces do not match.
#
# gap:    the plate's contact patch has an `h` of type
#         displacementGapHeatTransferCoefficient (kappa over the gap -n & D
#         of the plate's own displacement).
# layers: the block's contact patch has a wallLayersHeatTransferCoefficient
#         `h` (two layers), seen by the plate as its neighbour's.
#
# OpenFOAM 14 facts checked: the plate's energy (e) is solved with the
# other regions' energy, its displacement in the pressure-corrector stage
# with the temperature of that iteration; PIMPLE nCorrectors and the D
# tolerance repeat the D solve (OpenFOAM 13 solves once); the neighbour's
# h is applied before this side's; sigma and sigmaEq are written at write
# times.
# The written T files must have OpenFOAM 14's boundary entries (numbers
# aside): coupledTemperature writes refValue, refGradient, valueFraction
# and value before its h.
# 6 iterations with tight linear solvers, compared after the 1st and the
# 6th; tolerance 1e-8 (T relative to its change from 300 K).
# Must-fail controls: the gap kappa and the first layer's kappa
# 0.02 -> 0.0202.
#
# The cases are written by make_thermal_bending14_case.py; the meshes by
# blockMesh. MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored
# reference.
#
# Usage: tests/cht/foundation14_thermal_bending_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation14_thermal_bending_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation14_thermal_bending_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundation14ThermalBending"
MAKE="$HERE/make_thermal_bending14_case.py"
CMP="$HERE/../solvers/compare_fields.py"
TOL=${VELA_THERMAL_BENDING14_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    for c in gap layers; do
        rm -rf "${WORK:?}/of-$c"
        python3 "$MAKE" "$WORK/of-$c" "$c"
        (cd "$WORK/of-$c" && blockMesh -region plate > log.blockMesh.plate 2>&1 &&
            blockMesh -region block > log.blockMesh.block 2>&1 && foamMultiRun > log.foamMultiRun 2>&1)
        for t in 1 6; do
            mkdir -p "$REF/reference/$c/$t/plate" "$REF/reference/$c/$t/block"
            for f in T D sigmaEq; do
                gzip -9nc "$WORK/of-$c/$t/plate/$f" > "$REF/reference/$c/$t/plate/$f.gz"
            done
            gzip -9nc "$WORK/of-$c/$t/block/T" > "$REF/reference/$c/$t/block/T.gz"
        done
    done
    echo "reference rewritten in $REF/reference"
    exit 0
fi

run() {  # dir mode [kappa]
    rm -rf "${1:?}"
    python3 "$MAKE" "$@"
    (cd "$1" && "$BUILD/vela" blockMesh -region plate > log.blockMesh.plate 2>&1 &&
        "$BUILD/vela" blockMesh -region block > log.blockMesh.block 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compare() {  # run-dir mode time
    local r="$WORK/reference/$2/$3"
    mkdir -p "$r/plate" "$r/block"
    for f in "$REF/reference/$2/$3"/*/*.gz; do
        gunzip -c "$f" > "$r/$(basename "$(dirname "$f")")/$(basename "$f" .gz)"
    done
    python3 "$CMP" "$1/$3/plate" "$r/plate" "$TOL" T@300 D sigmaEq &&
        python3 "$CMP" "$1/$3/block" "$r/block" "$TOL" T@300
}

# The written boundary entries, numbers aside (coupledTemperature: refValue,
# refGradient, valueFraction, value, then h with a dimensioned kappa and
# typed layer lists).
layout() {  # vela-file reference-file
    python3 - "$1" "$2" <<'PYEOF'
import re, sys
def shape(p):
    t = open(p).read()
    t = t[t.index("boundaryField"):]
    return re.sub(r"[-+]?\d+(\.\d*)?([eE][-+]?\d+)?", "#", t)
a, b = shape(sys.argv[1]), shape(sys.argv[2])
if a != b:
    for i, (x, y) in enumerate(zip(a.splitlines(), b.splitlines())):
        if x != y:
            print("  layout differs at boundary line %d: %r != %r" % (i + 1, x, y))
            break
    sys.exit(1)
print("  boundary entries as OpenFOAM 14 writes them: " + sys.argv[1])
PYEOF
}

for c in gap layers; do
    run "$WORK/vela-$c" "$c"
    for t in 1 6; do
        echo "== $c: iteration $t"
        compare "$WORK/vela-$c" "$c" "$t"
    done
    for r in plate block; do
        layout "$WORK/vela-$c/6/$r/T" "$WORK/reference/$c/6/$r/T"
    done
done

for c in gap layers; do
    echo "== must-fail control ($c): kappa 0.02 -> 0.0202"
    run "$WORK/control-$c" "$c" 0.0202
    if compare "$WORK/control-$c" "$c" 6; then
        echo "control passed: the comparison does not see the $c h"
        exit 1
    fi
done
echo "foundation14_thermal_bending_validation.sh: OK"

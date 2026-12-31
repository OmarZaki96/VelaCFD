#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a limitPressure fvConstraint in a steady OpenFOAM 13
# buoyant `solver fluid` case, against stored OpenFOAM 13 results: a coarse
# hotRoom (heRhoThermo, Boussinesq, hConst, kEpsilon, 3 SIMPLE-mode steps)
# with limitPressure min 99999, max 100001. OpenFOAM 13 clips p after each
# pressure corrector in steady runs too, and takes p_rgh from the clipped p
# (Boussinesq enthalpy holds p/rho, so T follows). VelaCFD 0.11 read the
# limits only in transient runs and ignored them here without a warning
# (T 3-10x off OpenFOAM's own spread).
# Must-fail control: min 99998.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored results.
#
# Usage: tests/heatTransfer/of13_steady_limit_pressure_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of13_steady_limit_pressure_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_steady_limit_pressure_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of13SteadyLimitPressure"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_LIMITP_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

setUp() {  # dir control(0|1)
    rm -rf "$1"; cp -r "$DATA/case" "$1"
    [ "$2" = 1 ] && sed -i 's/min 99999;/min 99998;/' "$1/system/fvConstraints"
    return 0
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref" 0
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; tail -20 "$WORK/ref/log.foamRun"; exit 1; }
    mkdir -p "$DATA/ref"
    for f in T U p p_rgh; do gzip -9 -n -c "$WORK/ref/3/$f" > "$DATA/ref/$f.gz"; done
    echo "reference written"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; return 1; }
}

r="$WORK/reference/3"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in T U p p_rgh; do gunzip -c "$DATA/ref/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/case" 0
if runVela "$WORK/case" && grep -q "limitPressure: min" "$WORK/case/log.vela" &&
    python3 "$FIELDS" "$WORK/case/3" "$r" "$TOL" T@300 U p@1e5 p_rgh@1e5; then
    echo "PASS limitPressure"
else
    echo "FAIL limitPressure"; fail=1
fi
setUp "$WORK/control" 1
runVela "$WORK/control" || { echo "FAIL: control did not run"; exit 1; }
if python3 "$FIELDS" "$WORK/control/3" "$r" "$TOL" T@300 U p@1e5 p_rgh@1e5 > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see min 99998"; fail=1
else
    echo "PASS must-fail control"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 13 steady limitPressure validation: PASS" ||
    { echo "== OpenFOAM 13 steady limitPressure validation: FAIL"; exit 1; }

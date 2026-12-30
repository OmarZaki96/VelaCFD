#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's single-region solidDisplacement
# (foamRun, the plateHole tutorial) with PIMPLE nCorrectors 3 and a D
# tolerance, against stored OpenFOAM 14 results. OpenFOAM 14 repeats the
# D solve while its initial residual is above that tolerance, up to
# nCorrectors times; OpenFOAM 13 solves once. PCG/DIC instead of the
# tutorial's GAMG (Vela's GAMG agglomerates differently by design).
# 5 steps, D and sigmaEq compared at t = 5, tolerance 1e-10.
# Must-fail control: nCorrectors 1 (OpenFOAM 13's single solve).
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/solvers/of14_plate_hole_correctors_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_plate_hole_correctors_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_plate_hole_correctors_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14PlateHoleCorrectors"
CMP="$HERE/compare_fields.py"
TOL=${VELA_PLATE_HOLE14_TOL:-1e-10}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

newCase() {  # dir
    rm -rf "${1:?}"
    mkdir -p "$1"
    cp -r "$DATA/case/0" "$DATA/case/constant" "$DATA/case/system" "$1/"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    newCase "$WORK/of"
    (cd "$WORK/of" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
    for f in D sigmaEq; do gzip -9nc "$WORK/of/5/$f" > "$DATA/reference/$f.gz"; done
    echo "reference rewritten in $DATA/reference"
    exit 0
fi

mkdir -p "$WORK/reference"
for f in "$DATA"/reference/*.gz; do gunzip -c "$f" > "$WORK/reference/$(basename "$f" .gz)"; done

run() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

echo "== plateHole, nCorrectors 3"
newCase "$WORK/vela"
run "$WORK/vela"
python3 "$CMP" "$WORK/vela/5" "$WORK/reference" "$TOL" D sigmaEq

echo "== must-fail control: nCorrectors 1"
newCase "$WORK/control"
sed -i 's/nCorrectors 3;/nCorrectors 1;/' "$WORK/control/system/fvSolution"
grep -q "nCorrectors 1;" "$WORK/control/system/fvSolution"
run "$WORK/control"
if python3 "$CMP" "$WORK/control/5" "$WORK/reference" "$TOL" D sigmaEq; then
    echo "control passed: the comparison does not see the D corrector loop"
    exit 1
fi
echo "of14_plate_hole_correctors_validation.sh: OK"

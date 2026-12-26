#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 multiRegion/CHT/engine2Valve2D: a fluid
# region whose mesh comes from its meshToMesh topology changer
# (constant/meshes/0/fluid, swapped in at the start) and moves with the
# multiValveEngine mover, its valve couples (nonConformalCyclic between
# parts of the fluid) and its couples to the moving solid regions
# (nonConformalMappedWall) stitched again at every move, against stored
# OpenFOAM 13 results.
# The fluid's swap meshes move with constant/fluid/dynamicMeshDict: the
# valve couples are restitched as moving couples, which carry the face
# fields across the new stitch and, with the meshToMesh changer running,
# re-interpolate rho*U onto the couple faces (fvMeshStitcher
# postUnconformVolFields: isothermalFluid keeps a rhoU field when the mesh
# topo-changes). Before this, the valve couples were stitched as static ones
# and the second step's U differed by 7.5e-5 of the flow (OpenFOAM 13's own
# round-off spread: 7.5e-9).
# The case is the tutorial after its Allmesh (OpenFOAM 13), only the first
# swap mesh kept (constant/fluid/meshTimes 0), solvers to 1e-15 with no
# relTol, ascii output; 2 steps of 0.05 CAD. Tolerance 1e-7 (U relative
# to the largest velocity; the fluid p and T to their change from the
# start), 1e-12 for the solid temperatures (relative to their values).
# Must-fail control: 60 -> 66 rpm.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference
# (from the stored case).
#
# Usage: tests/io/foundation_engine_cht_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_engine_cht_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_engine_cht_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationEngineCht"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_ENGINE_CHT_TOL:-1e-7}
TOL_SOLID=${VELA_ENGINE_CHT_SOLID_TOL:-1e-12}
END=0.1
FLUID_NAMES="U p@100000 T@473.15"
SOLIDS="piston liner cylinderHead intakeValve exhaustValve"
unset VELA_V1912_FORMS
# OpenFOAM's natural-order DILU/DIC (Vela's default multicolour one takes
# other iteration counts).
export VELA_NATURAL_DIC=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

setUp() {  # dir [rpm]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tar.gz" -C "$1"
    if [ -n "${2:-}" ]; then
        sed -i "s/omega           60 \[rpm\];/omega           $2 [rpm];/" "$1/system/controlDict"
        grep -q "omega           $2 \[rpm\];" "$1/system/controlDict" || { echo "setUp: no omega"; exit 1; }
    fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}/fluid" "$DATA"/piston "$DATA"/liner "$DATA"/cylinderHead "$DATA"/intakeValve "$DATA"/exhaustValve
    setUp "$WORK/ref"
    (cd "$WORK/ref" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -n 20 "$WORK/ref/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
    mkdir -p "$DATA/fluid"
    for f in U p T; do gzip -9 -n -c "$WORK/ref/$END/fluid/$f" > "$DATA/fluid/$f.gz"; done
    for r in $SOLIDS; do mkdir -p "$DATA/$r" && gzip -9 -n -c "$WORK/ref/$END/$r/T" > "$DATA/$r/T.gz"; done
    echo "reference written to $DATA (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
rm -rf "$WORK/reference"
mkdir -p "$WORK/reference/fluid"
for f in U p T; do gunzip -c "$DATA/fluid/$f.gz" > "$WORK/reference/fluid/$f"; done
for r in $SOLIDS; do mkdir -p "$WORK/reference/$r" && gunzip -c "$DATA/$r/T.gz" > "$WORK/reference/$r/T"; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
    if grep -q "unsupported \[" "$1/log.vela"; then grep "unsupported \[" "$1/log.vela"; exit 1; fi
}

compare() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/fluid" "$WORK/reference/fluid" "$TOL" $FLUID_NAMES || return 1
    for r in $SOLIDS; do python3 "$FIELDS" "$1/$END/$r" "$WORK/reference/$r" "$TOL_SOLID" T || return 1; done
}

fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS engine2Valve2D moving valve couples"; else
    echo "FAIL engine2Valve2D moving valve couples"; fail=1; fi
setUp "$WORK/control" 66
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (60 -> 66 rpm)"
fi
[ "$fail" = 0 ] && echo "== foundation engine CHT validation: PASS" ||
    { echo "== foundation engine CHT validation: FAIL"; exit 1; }

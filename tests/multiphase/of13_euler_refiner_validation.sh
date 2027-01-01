#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
# Validation gate of OpenFOAM 13's multiphaseEuler module with the refiner
# topology changer: a 3-D bubble column (10x30x4 cells, air injected at the
# bottom into a water column, isothermal laminar phases with drag and
# virtual mass), refined on alpha.air every step (one level, one buffer
# layer), so that cells are refined and unrefined as the bubbles rise.
# OpenFOAM v1912, which CI installs, has no such module, so the case is
# compared with the results OpenFOAM 13's foamRun computed for it, stored
# gzipped in tests/multiphase/data/of13EulerRefiner with the meshes.
# What it checks (OpenFOAM 13 rules after a change):
#   - every registered field is mapped (children copy their parent), the
#     phases' divU too (the next alpha solve's dilatation);
#   - each phase's face velocity Uf.<phase> is re-interpolated from the
#     mapped U.<phase> on the faces the change touched;
#   - phaseSystem::correctPhi from those face velocities to the divU0 that
#     preSolve formed before the change, mapped;
#   - on a refining mesh (mesh.dynamic()) ddtCorr takes Sf . Uf0 for the old
#     flux, also on the steps without a change.
# Fields (alpha.air, U.air, U.water, p_rgh) are compared cell by cell matched
# by position (compare_refined.py).
# Must-fail controls: the old flux of the ddtCorr from phi_0
# (VELA_EULER_REFINER_DDTCORR_PHI0=1) and the phases' divU dropped after a
# change (VELA_EULER_REFINER_DIVU=dropped).
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
# Usage: tests/multiphase/of13_euler_refiner_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_refiner_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_refiner_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerRefiner"
COMPARE="$HERE/../solvers/compare_refined.py"
TOL=${VELA_OF13_EULER_REFINER_TOL:-1e-9}
TIMES="0.1 0.2"
FIELDS="alpha.air U.air U.water p_rgh"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# header, field and setUp (the bubble column with the refiner).
# shellcheck source=tests/multiphase/of13_euler_column_case.sh
source "$HERE/of13_euler_column_case.sh"

prepare() {  # dir tool-prefix
    (cd "$1" && $2 blockMesh > log.blockMesh 2>&1 && $2 setFields > log.setFields 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref"
    prepare "$WORK/ref" ""
    (cd "$WORK/ref" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for t in $TIMES; do
        mkdir -p "$REF/$t/polyMesh"
        for f in $FIELDS; do gzip -9 -n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
        for f in $MESH; do
            src="$WORK/ref/constant/polyMesh/$f"
            for s in $(ls "$WORK/ref" | grep -E '^[0-9.]+$' | sort -g); do  # the newest written at or before t
                if [ "$(echo "$s <= $t" | bc)" = 1 ] && [ -f "$WORK/ref/$s/polyMesh/$f" ]; then
                    src="$WORK/ref/$s/polyMesh/$f"
                fi
            done
            gzip -9 -n -c "$src" > "$REF/$t/polyMesh/$f.gz"
        done
    done
    grep -E "^(Refined|Unrefined) " "$WORK/ref/log.foamRun" > "$REF/changes.txt"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

r="$WORK/reference"
rm -rf "$r"; mkdir -p "$r/constant"
for t in $TIMES; do
    mkdir -p "$r/$t/polyMesh"
    for f in $FIELDS; do gunzip -c "$REF/$t/$f.gz" > "$r/$t/$f"; done
    for f in $MESH; do gunzip -c "$REF/$t/polyMesh/$f.gz" > "$r/$t/polyMesh/$f"; done
done

runCase() {  # dir [VAR=value]: VelaCFD's run, 0 when it matches the reference
    local c=$1 t ok=0
    setUp "$c"
    prepare "$c" "$BUILD/vela"
    (cd "$c" && env ${2:+"$2"} "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$c/log.vela"; exit 1; }
    grep -E "^(Refined|Unrefined) " "$c/log.vela" > "$c/changes.txt" || true
    if ! cmp -s "$REF/changes.txt" "$c/changes.txt"; then
        echo "  $(basename "$c"): refinement history differs from OpenFOAM 13's:"
        diff "$REF/changes.txt" "$c/changes.txt" | head -n 6
        ok=1
    fi
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$r" "$t" "$c" "$t" "$TOL" $FIELDS || ok=1
    done
    return $ok
}

fail=0
grep -q "Unrefined" "$REF/changes.txt" || { echo "  the reference has no unrefinement"; fail=1; }
if runCase "$WORK/case"; then
    echo "PASS bubble column with the refiner ($(wc -l < "$REF/changes.txt") mesh changes)"
else
    echo "FAIL bubble column with the refiner"; fail=1
fi
for control in VELA_EULER_REFINER_DDTCORR_PHI0=1 VELA_EULER_REFINER_DIVU=dropped; do
    if runCase "$WORK/control-${control%%=*}" "$control" > "$WORK/control-${control%%=*}.log" 2>&1; then
        echo "FAIL control $control matched (the gate cannot see it)"; fail=1
    else
        echo "PASS control $control departs"
    fi
done

[ "$fail" = 0 ] && echo "== OpenFOAM 13 multiphaseEuler refiner validation: PASS" ||
    { echo "== OpenFOAM 13 multiphaseEuler refiner validation: FAIL"; exit 1; }

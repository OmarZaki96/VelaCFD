#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of two OpenFOAM v2412 mesh-motion rules, on the
# SnakeRiverCanyon tutorial (moveDynamicMesh, displacementSBRStress, the
# bottom points projected along z onto a terrain STL by surfaceDisplacement):
# - surfaceDisplacement clips each point's move to the length of
#   deltaT*velocity (v1912 clips each component to that component);
# - displacementSBRStress updates the cellMotion boundary values before it
#   takes the gradient of the cell displacement (v1912 takes it with the
#   previous solve's boundary values).
# OpenFOAM v1912, which CI installs, has neither, so the results are compared
# with what OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/moveDynamicMesh2412 (17 digits).
#
# Case: the v1912 tutorial with a v2412 banner, its block mesh coarsened to
# 6 x 18 x 18 cells, `diffusivity uniform` (the tutorial's `quadratic
# inverseDistance 1(minZ)` puts 1/SMALL^2 on the minZ faces, so no solver
# converges it to a reproducible answer) and a converged PCG, 3 steps.
# cellDisplacement and pointDisplacement must agree within 1e-9 of their
# largest reference value at every step.
# Must-fail control: the same case with the tutorial's v1912 banner (v1912's
# rules) must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/move_dynamic_mesh_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "move_dynamic_mesh_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: move_dynamic_mesh_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/moveDynamicMesh2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-9
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/mesh/moveDynamicMesh/SnakeRiverCanyon" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

# makeCase dir version: the coarsened tutorial with a <version> banner.
makeCase() {
    local c=$1 version=$2
    rm -rf "$c"
    cp -r "$TUT/mesh/moveDynamicMesh/SnakeRiverCanyon" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/[1-9]* "$c"/log.*
    [ -d "$c/0" ] || cp -r "$c/0.orig" "$c/0"
    if [ -f "$c/constant/triSurface/AcrossRiver.stl.gz" ] && [ ! -f "$c/constant/triSurface/AcrossRiver.stl" ]; then
        gunzip -c "$c/constant/triSurface/AcrossRiver.stl.gz" > "$c/constant/triSurface/AcrossRiver.stl"
    fi
    sed -i "s/Version:  v[0-9]*/Version:  $version/" "$c/system/controlDict"
    sed -i 's/(20 60 60)/(6 18 18)/' "$c/system/blockMeshDict"
    sed -i 's/^diffusivity .*/diffusivity  uniform;/' "$c/constant/dynamicMeshDict"
    python3 - "$c/system/fvSolution" "$c/system/controlDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
i = s.index('"cellDisplacement.*"')
j = s.index("}", i)
s = s[:i] + '"cellDisplacement.*"\n    {\n        solver PCG; preconditioner DIC; tolerance 1e-30; relTol 0; maxIter 3000;\n    ' + s[j:]
open(p, "w").write(s)
p = sys.argv[2]
s = open(p).read()
for key, value in (("endTime", "3"), ("writeInterval", "1"), ("writeFormat", "ascii"), ("writePrecision", "17")):
    s = re.sub(r"\n%s\s+[^;]+;" % key, "\n%s %s;" % (key, value), s)
open(p, "w").write(s)
PY
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
}

FIELDS_LIST="cellDisplacement pointDisplacement"
TIMES="1 2 3"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v moveDynamicMesh >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" v2412
    (cd "$WORK/ref" && moveDynamicMesh > log.moveDynamicMesh 2>&1) || { tail -30 "$WORK/ref/log.moveDynamicMesh"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name version: Vela on the case with that banner.
run() {
    makeCase "$WORK/$1" "$2"
    (cd "$WORK/$1" && "$BUILD/vela" -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare name: every stored time and field within TOL.
compare() {
    local ok=0 t f
    for t in $TIMES; do
        mkdir -p "$WORK/ref/$t"
        for f in $FIELDS_LIST; do gunzip -c "$REF/$t/$f.gz" > "$WORK/ref/$t/$f"; done
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$WORK/$1/$t" "$WORK/ref/$t" "$TOL" $FIELDS_LIST || ok=1
    done
    return $ok
}

run v2412 v2412
echo "== v2412 banner (must PASS)"
compare v2412 || { echo "FAIL: moveDynamicMesh2412"; exit 1; }
run v1912 v1912
echo "== v1912 banner, v1912 rules (must FAIL)"
if compare v1912; then
    echo "FAIL: the must-fail control (v1912 rules) passed"
    exit 1
fi
echo "PASS: moveDynamicMesh2412 (and its must-fail control failed as it should)"

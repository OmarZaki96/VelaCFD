#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of compressibleInterDyMFoam's sphereDrop in the OpenFOAM
# v2412 dialect: a sphere falling into water (sixDoFRigidBodyDisplacement,
# 5 degree wedge, split cyclicAMI, dynamicMotionSolverTopoFvMesh with
# displacementLayeredMotion), two compressible phases with the energy
# equation. Two v2412 rules are tested:
# - sixDoFRigidBodyDisplacement takes g from the database (constant/g) when
#   the condition gives none (v1912: only the condition's own g, so the
#   sphere fell without gravity);
# - the TEqn has no - contErr/rho p term (v1912 has it; on the moving mesh
#   it cooled the cells next to the sphere by 5 K in one step).
# OpenFOAM v1912, which CI installs, cannot run this case (it stops in the
# two-phase thermo), so Vela is compared with the results that OpenFOAM
# v2412's compressibleInterDyMFoam computed for the same case, stored in
# tests/multiphase/data/sphereDropV2412 (17 digits).
#
# Case: the v1912 tutorial (meshed with Vela's blockMesh, topoSet,
# createPatch, mergeOrSplitBaffles and setFields), its controlDict banner
# set to v2412, 3 fixed time steps of 5e-5 s (no layer is added or removed
# yet). U, p_rgh, T, alpha.water and pointDisplacement must agree within
# 1e-6 of their largest reference value; they agree to ~3e-7 (the
# tutorial's GAMG solves stop at 1000 iterations in both codes).
# Case layers: the same with the top faceZone's layer thicknesses set to
# 1e-5/1e-4, so that a layer of 10 cells is added in each of time steps 2,
# 3 and 4 (4 steps, 4590 cells at the end). A solver rebuilt on the changed
# mesh continues the run as v2412 does: divU0, divUp, dgdt and the phases'
# densities are the mapped ones (v2412 forms them before mesh.update(), or
# updates them by psi dp, so forming them again on the new mesh differs),
# and its first step is not the run's first (v2412's old-time fields exist
# and are mapped). Same fields and tolerance; they agree to ~3e-7.
# Must-fail control: g 9.81 -> 9.7 must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (the case still comes from the v1912 tutorial: set TUTORIALS to its
# examples directory, e.g. /usr/share/doc/openfoam-examples/examples).
#
# Usage: source <OpenFOAM v1912>/etc/bashrc;
#        tests/multiphase/sphere_drop_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "sphere_drop_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: sphere_drop_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/sphereDropV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_SDV_TOL:-1e-6}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
TUT=${TUTORIALS:-${FOAM_TUTORIALS:-/usr/share/doc/openfoam-examples/examples}}
SRC="$TUT/multiphase/compressibleInterDyMFoam/laminar/sphereDrop"
[ -d "$SRC" ] || { echo "OpenFOAM v1912 tutorial $SRC not found"; exit 1; }
echo "== tutorial: $SRC, work dir: $WORK"

FIELDLIST="U p_rgh T alpha.water pointDisplacement"
TEND=0.00015

makeCase() {  # dst
    local c=$1
    rm -rf "${c:?}"; cp -r "$SRC" "$c"
    sed -i 's/Version:  v1912/Version:  v2412/' "$c/system/controlDict"
    grep -q "Version:  v2412" "$c/system/controlDict" || { echo "$c: no v1912 banner to replace"; exit 1; }
    sed -i -e 's/^endTime .*/endTime         0.00015;/' -e 's/^writeControl .*/writeControl    timeStep;/' \
        -e 's/^writeInterval .*/writeInterval   3;/' -e 's/^writePrecision .*/writePrecision  17;/' \
        -e 's/^adjustTimeStep .*/adjustTimeStep  no;/' "$c/system/controlDict"
    # The libs list (sixDoFRigidBodyMotion, topoChangerFvMesh): -strict
    # would refuse it as an ignored setting.
    sed -i '/^libs/,/^);/d' "$c/system/controlDict"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" topoSet > log.topoSet 2>&1 &&
        "$BUILD/vela" createPatch -overwrite > log.createPatch 2>&1 &&
        "$BUILD/vela" mergeOrSplitBaffles -overwrite > log.mergeOrSplitBaffles 2>&1 &&
        rm -rf 0 && cp -r 0.orig 0 &&
        ln -sf ../../include/meshModifiers constant/polyMesh/meshModifiers &&
        "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}

makeCase "$WORK/sphereDrop"

# The layers case: a copy with its own meshModifiers (not the link to the
# tutorial's include/) and 4 time steps.
LEND=0.0002
makeLayers() {  # dst
    local c=$1
    rm -rf "${c:?}"; cp -r "$WORK/sphereDrop" "$c"
    rm -f "$c/constant/polyMesh/meshModifiers"
    python3 - "$c/include/meshModifiers" "$c/constant/polyMesh/meshModifiers" <<'PY'
import sys
s = open(sys.argv[1]).read()
old = "    faceZoneName top;\n    minLayerThickness 0.001;\n    maxLayerThickness 0.03;"
if s.count(old) != 1:
    sys.exit("meshModifiers: top layer thicknesses not found")
open(sys.argv[2], "w").write(s.replace(old, "    faceZoneName top;\n    minLayerThickness 1e-05;\n    maxLayerThickness 1e-04;"))
PY
    sed -i -e "s/^endTime .*/endTime         $LEND;/" -e 's/^writeInterval .*/writeInterval   4;/' "$c/system/controlDict"
}
makeLayers "$WORK/layers"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v compressibleInterDyMFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    of="$WORK/sphereDrop_v2412"
    rm -rf "${of:?}"; cp -r "$WORK/sphereDrop" "$of"
    # The libs the gate case drops from its controlDict.
    local_libs=(-lib sixDoFRigidBodyMotion -lib topoChangerFvMesh)
    (cd "$of" && compressibleInterDyMFoam "${local_libs[@]}" > log.compressibleInterDyMFoam 2>&1)
    ofl="$WORK/layers_v2412"
    rm -rf "${ofl:?}"; cp -r "$WORK/layers" "$ofl"
    (cd "$ofl" && compressibleInterDyMFoam "${local_libs[@]}" > log.compressibleInterDyMFoam 2>&1)
    [ "$(grep -c '^Executing mesh topology update' "$ofl/log.compressibleInterDyMFoam")" = 3 ] ||
        { echo "layers: v2412 did not add the three layers"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF/layers"
    for f in $FIELDLIST; do gzip -c "$of/$TEND/$f" > "$REF/$f.gz"; done
    for f in $FIELDLIST; do gzip -c "$ofl/$LEND/$f" > "$REF/layers/$f.gz"; done
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"; mkdir -p "$ref/layers"
for f in $FIELDLIST; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
for f in $FIELDLIST; do gunzip -c "$REF/layers/$f.gz" > "$ref/layers/$f"; done

fail=0
vela() {  # case-dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
    grep -q "^VelaCFD .* vela (compressibleInterDyMFoam)" "$1/log.vela" ||
        { echo "$1: vela did not run compressibleInterDyMFoam"; return 1; }
}
compare() {  # label time-dir [reference-dir]
    echo "-- $1"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$2" "${3:-$ref}" "$TOL" $FIELDLIST; then echo "$1: PASS"; else echo "$1: FAIL"; return 1; fi
}

if vela "$WORK/sphereDrop"; then
    compare sphereDrop "$WORK/sphereDrop/$TEND" || fail=1
else
    fail=1
fi

if vela "$WORK/layers"; then
    n=$(grep -c "^Layer addition at faceZone top" "$WORK/layers/log.vela" || true)
    if [ "$n" != 3 ]; then
        echo "layers: $n layer additions, expected 3"; fail=1
    else
        compare layers "$WORK/layers/$LEND" "$ref/layers" || fail=1
    fi
else
    fail=1
fi

control() {  # sed-expression file label
    local ctl=$WORK/sphereDrop_control
    rm -rf "${ctl:?}"; cp -r "$WORK/sphereDrop" "$ctl"
    rm -rf "${ctl:?}/$TEND"
    cp "$ctl/$2" "$ctl/$2.orig"
    sed -i "$1" "$ctl/$2"
    if cmp -s "$ctl/$2" "$ctl/$2.orig"; then
        echo "must-fail control ($3): the perturbation did not apply"; fail=1; return
    fi
    rm -f "$ctl/$2.orig"
    vela "$ctl" || { fail=1; return; }
    if compare "control ($3)" "$ctl/$TEND" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control ($3) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control ($3): FAIL as required"
    fi
}
control 's/-9.81/-9.7/' constant/g "g 9.81 -> 9.7"

[ $fail = 0 ] && echo "compressibleInterDyMFoam sphereDrop (v2412) validation: PASS" ||
    { echo "compressibleInterDyMFoam sphereDrop (v2412) validation: FAIL"; exit 1; }

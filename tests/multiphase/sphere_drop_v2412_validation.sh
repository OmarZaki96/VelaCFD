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
# Case sphereDropV2212: the same 3 steps with the banner v2212 against
# OpenFOAM v2212 (MAKE_REFERENCE_ESI=1 OF2212=<v2212 install> rewrites it).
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
    ofp="$WORK/layersParallel_v2412"
    rm -rf "${ofp:?}"; cp -r "$WORK/layers" "$ofp"
    (cd "$ofp" && decomposePar > log.decomposePar 2>&1 &&
        for d in processor*; do cp constant/polyMesh/meshModifiers "$d/constant/polyMesh/"; done &&
        mpirun --oversubscribe -np 2 compressibleInterDyMFoam "${local_libs[@]}" -parallel > log.compressibleInterDyMFoam 2>&1)
    [ "$(grep -c '^Executing mesh topology update' "$ofp/log.compressibleInterDyMFoam")" = 3 ] ||
        { echo "layersParallel: v2412 did not add the three layers"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF/layers" "$REF/layersParallel/processor0" "$REF/layersParallel/processor1"
    for f in $FIELDLIST; do gzip -c "$of/$TEND/$f" > "$REF/$f.gz"; done
    for f in $FIELDLIST; do gzip -c "$ofl/$LEND/$f" > "$REF/layers/$f.gz"; done
    for p in 0 1; do
        for f in $FIELDLIST; do gzip -c "$ofp/processor$p/$LEND/$f" > "$REF/layersParallel/processor$p/$f.gz"; done
    done
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"; mkdir -p "$ref/layers"
for f in $FIELDLIST; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
for f in $FIELDLIST; do gunzip -c "$REF/layers/$f.gz" > "$ref/layers/$f"; done
for p in 0 1; do
    mkdir -p "$ref/layersParallel/processor$p"
    for f in $FIELDLIST; do gunzip -c "$REF/layersParallel/processor$p/$f.gz" > "$ref/layersParallel/processor$p/$f"; done
done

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

# Decomposed (the tutorial's simple 1 2 1): the layers case on 2
# processors against OpenFOAM v2412's own decomposed run, processor by
# processor (v2412's reconstructParMesh crashes on these meshes, so there
# is no reconstructed reference). Each processor adds its part of the layer
# (the other's part is empty), deciding on the thickness over both
# processors, and the processor without sphere faces moves its layered
# region with the sphere's mean displacement over all processors. The
# processor meshes must have the same topology as v2412's; the fields agree
# to ~4e-7 of their largest value over both processors.
compareProcs() {  # case-dir
    python3 - "$1" "$ref/layersParallel" "$TOL" $FIELDLIST <<'PY'
import os
import sys
sys.path.insert(0, os.environ["FIELDS_DIR"])
from compare_fields import read_internal
case, refdir, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
bad = False
for name in sys.argv[4:]:
    diff = big = 0.0
    for p in (0, 1):
        a = read_internal(f"{case}/processor{p}/0.0002/{name}")
        b = read_internal(f"{refdir}/processor{p}/{name}")
        n = max(len(a), len(b))
        if len(a) not in (1, n) or len(b) not in (1, n):
            sys.exit(f"{name}: processor{p} has {len(a)} values, the reference {len(b)}")
        for i in range(n):
            for u, v in zip(a[min(i, len(a) - 1)], b[min(i, len(b) - 1)]):
                diff = max(diff, abs(u - v))
                big = max(big, abs(v))
    rel = diff / big if big > 0 else diff
    ok = rel <= tol
    bad = bad or not ok
    print(f"  {name}: max |diff| = {diff:.3e} (max |ref| = {big:.3e}, rel {rel:.2e}){'' if ok else '  FAILED'}")
sys.exit(1 if bad else 0)
PY
}
if command -v mpirun > /dev/null; then
    c="$WORK/layersParallel"
    rm -rf "${c:?}"; cp -r "$WORK/layers" "$c"; rm -rf "${c:?}/$LEND" "$c"/log.*
    # The tutorial's Allrun-parallel links meshModifiers into each processor.
    if (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        for d in processor*; do cp constant/polyMesh/meshModifiers "$d/constant/polyMesh/"; done &&
        timeout 1800 mpirun --allow-run-as-root --oversubscribe -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1); then
        n=$(grep -c "^Layer addition at faceZone top" "$c/log.vela" || true)
        if [ "$n" != 3 ]; then
            echo "layersParallel: $n layer additions, expected 3"; fail=1
        else
            echo "-- layersParallel"
            if FIELDS_DIR=$(dirname "$FIELDS") compareProcs "$c"; then echo "layersParallel: PASS"; else
                echo "layersParallel: FAIL"; fail=1; fi
            # The tutorial's Allrun-parallel then runs reconstructParMesh and
            # reconstructPar: the fields at the changed time on the complete
            # mesh (4580 cells).
            if (cd "$c" && "$BUILD/vela" reconstructParMesh -latestTime > log.reconstructParMesh 2>&1 &&
                "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) &&
                [ "$(python3 -c "import sys; sys.path.insert(0, '$(dirname "$FIELDS")'); from compare_fields import read_internal; print(len(read_internal('$c/$LEND/U')))")" = 4580 ]; then
                echo "layersParallel reconstructed: PASS"
            else
                echo "layersParallel reconstructed: FAIL"; tail -3 "$c/log.reconstructPar"; fail=1
            fi
        fi
    else
        echo "layersParallel: decomposed run failed"; tail -5 "$c/log.vela"; fail=1
    fi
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

# Case sphereDropV2212: the same case with the banner v2212, against
# OpenFOAM v2212's own result (tests/multiphase/data/sphereDropV2412/v2212).
# ESI releases from v2006 take g from the database in
# sixDoFRigidBodyDisplacement, and from v2012 the TEqn has no contErr p
# term, so a v2212 case falls under gravity as v2412's does (before, Vela
# used v1912's rules for v2006-v2212 cases and was 0.26 off in U).
# Must-fail control: the banner v1912 (neither rule).
esiCase() {  # dst banner
    rm -rf "${1:?}"; cp -r "$WORK/sphereDrop" "$1"; rm -rf "${1:?}/$TEND"
    sed -i "s/Version:  v2412/Version:  $2/" "$1/system/controlDict"
    grep -q "Version:  $2" "$1/system/controlDict" || { echo "$1: banner $2 not set"; exit 1; }
}
e22="$WORK/sphereDropV2212"
esiCase "$e22" v2212
if [ "${MAKE_REFERENCE_ESI:-}" = 1 ]; then
    [ -f "${OF2212:?set OF2212 to an OpenFOAM v2212 install}/etc/bashrc" ] || { echo "no $OF2212/etc/bashrc"; exit 1; }
    (set +u; source "$OF2212/etc/bashrc" > /dev/null 2>&1; cd "$e22" &&
        compressibleInterDyMFoam -lib sixDoFRigidBodyMotion -lib topoChangerFvMesh > log.compressibleInterDyMFoam 2>&1) ||
        { echo "v2212 run failed"; exit 1; }
    rm -rf "${REF:?}/v2212"; mkdir -p "$REF/v2212"
    for f in $FIELDLIST; do gzip -c "$e22/$TEND/$f" > "$REF/v2212/$f.gz"; done
    echo "v2212 reference written to $REF/v2212"; exit 0
fi
mkdir -p "$ref/v2212"
for f in $FIELDLIST; do gunzip -c "$REF/v2212/$f.gz" > "$ref/v2212/$f"; done
if vela "$e22"; then compare sphereDropV2212 "$e22/$TEND" "$ref/v2212" || fail=1; else fail=1; fi
e19="$WORK/sphereDropV2212_control"
esiCase "$e19" v1912
if vela "$e19"; then
    if compare "control (banner v1912)" "$e19/$TEND" "$ref/v2212" > "$e19/compare.log" 2>&1; then
        cat "$e19/compare.log"; echo "must-fail control (banner v1912) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control (banner v1912): FAIL as required"
    fi
else
    fail=1
fi

[ $fail = 0 ] && echo "compressibleInterDyMFoam sphereDrop (v2412) validation: PASS" ||
    { echo "compressibleInterDyMFoam sphereDrop (v2412) validation: FAIL"; exit 1; }

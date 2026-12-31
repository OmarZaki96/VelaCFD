#!/bin/bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412 compressibleInterDyMFoam with dynamicRefineFvMesh, against
# stored v2412 results. The case is the v1912 tutorial depthCharge2D on a
# 20x40 mesh, relabelled v2412, with a refine-only dynamicMeshDict. Vela runs
# it to 0.0024 s (one refinement at the first step). From that state both
# codes take one step that refines four more cells ("refine") and one step
# that coarsens every refined cell back ("unrefine"); the reference is
# v2412's step from Vela's own state (stored as start.tar.gz with the
# reference), so only the step itself is compared.
#
# The v2412 rules it holds (the mesh never moves, so meshMoving() is false):
# after every mesh change v2412 sets phi = Sf & Uf, runs CorrectPhi
# (rAUf = 1, divU) and recomputes the mixture before the first predictor
# (correctPhi defaults to true on a dynamic mesh), and K is a registered
# field, so a merged cell takes the mean of its children's K, not
# 0.5|U|^2 of the merged velocity.
#
# Must-fail controls: correctPhi no in the refine step (8e-2 before the
# fix), and VELA_V2412_REFINER_K=recomputed in the unrefine step.
#
# Usage: source <OpenFOAM v1912>/etc/bashrc;
#        tests/multiphase/compressible_refine_v2412_validation.sh <build-dir> [work-dir]
# MAKE_REFERENCE=1 with v2412 sourced writes the reference.

set -eo pipefail
trap 'echo "compressible_refine_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: compressible_refine_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/compressibleRefineV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
TUT=${TUTORIALS:-${FOAM_TUTORIALS:-/usr/share/doc/openfoam-examples/examples}}
SRC="$TUT/multiphase/compressibleInterFoam/laminar/depthCharge2D"
[ -d "$SRC" ] || { echo "OpenFOAM v1912 tutorial $SRC not found"; exit 1; }
echo "== tutorial: $SRC, work dir: $WORK"

T0=0.0024
T1=0.0025
# One step: U and alpha to 1e-8 of their largest value, T to 1e-8 of its
# largest change, p_rgh to 1e-10 of its level (~1e6 Pa). Vela is 1e-10 to
# 1e-13 off; v2412 nudged by 1e-12 moves 4e-12 / 4e-8 Pa.
TOL=${VELA_CRV_TOL:-1e-8}
FIELDLIST="U alpha.water T@300 p_rgh"
REFFIELDS="U alpha.water T p_rgh"

sub() {  # file old new: replace exactly once
    python3 - "$@" <<'PY'
import sys
p, old, new = sys.argv[1:4]
s = open(p).read()
if s.count(old) != 1:
    sys.exit(f"{p}: {old!r} found {s.count(old)} times")
open(p, "w").write(s.replace(old, new))
PY
}

base="$WORK/base"
rm -rf "${base:?}"; cp -r "$SRC" "$base"
c=$base
sed -i 's/Version:  v1912/Version:  v2412/' "$c/system/controlDict"
grep -q "Version:  v2412" "$c/system/controlDict" || { echo "no v1912 banner to replace"; exit 1; }
sub "$c/system/controlDict" "application     compressibleInterFoam;" "application     compressibleInterDyMFoam;"
sed -i -e "s/^endTime .*/endTime         $T0;/" -e 's/^writeControl .*/writeControl    timeStep;/' \
    -e 's/^writeInterval .*/writeInterval   24;/' -e 's/^writeFormat .*/writeFormat     ascii;/' \
    -e 's/^writePrecision .*/writePrecision  17;/' -e 's/^adjustTimeStep .*/adjustTimeStep  no;/' \
    -e 's/^deltaT .*/deltaT          0.0001;/' "$c/system/controlDict"
sub "$c/system/blockMeshDict" "(80 160 1)" "(20 40 1)"
# v2412 refines the phase densities' thermo fields too and asks for schemes.
sub "$c/system/fvSchemes" "div(phi,p)" "div(phi,thermo:rho.water) Gauss upwind;
    div(phi,thermo:rho.air) Gauss upwind;
    div(phi,p)"
# Converged solvers: every tolerance 1e-13, relTol 0.
sed -i -e 's/^\( *tolerance *\)[0-9.e+-]*;/\11e-13;/' -e 's/^\( *relTol *\)[0-9.e+-]*;/\10;/' "$c/system/fvSolution"
cat > "$c/constant/dynamicMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh   dynamicRefineFvMesh;
refineInterval  1;
field           alpha.water;
lowerRefineLevel 0.001;
upperRefineLevel 0.999;
unrefineLevel   10;
nBufferLayers   1;
maxRefinement   1;
maxCells        200000;
correctFluxes
(
    (phi none)
    (nHatf none)
    (rhoPhi none)
    (alphaPhi0.water none)
    (ghf none)
    (alphaPhiUn none)
    (alphaPhi10 none)
);
dumpLevel       true;
DICT
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
    { echo "case generation failed"; exit 1; }

vela() {  # case-dir [env...]
    local d=$1; shift
    (cd "$d" && env VELA_SOLVER_SELECTION=exact "$@" "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "$d: vela failed"; tail -20 "$d/log.vela"; return 1; }
    grep -q "^VelaCFD .* vela (compressibleInterDyMFoam)" "$d/log.vela" ||
        { echo "$d: vela did not run compressibleInterDyMFoam"; return 1; }
}
# The start state is Vela's own, stored with the reference: the steps
# before T0 are not what this gate checks, and round-off changes in them
# (2e-7 in U after 24 steps) would otherwise move the start away from the
# state the reference stepped from.
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    vela "$base"
else
    tar -xzf "$REF/start.tar.gz" -C "$base"
fi
[ -d "$base/$T0" ] || { echo "no state at $T0"; exit 1; }

stepCase() {  # name: one step from the state at T0
    local d="$WORK/$1"
    rm -rf "${d:?}"; mkdir -p "$d"
    cp -r "$base/constant" "$base/system" "$base/$T0" "$d/"
    sed -i -e "s/^endTime .*/endTime         $T1;/" -e 's/^startFrom .*/startFrom       latestTime;/' \
        -e 's/^writeInterval .*/writeInterval   1;/' "$d/system/controlDict"
}
stepCase refine
stepCase unrefine
# Every refined cell coarsens back: alpha.water never lies in [2, 3].
sub "$WORK/unrefine/constant/dynamicMeshDict" "lowerRefineLevel 0.001;
upperRefineLevel 0.999;" "lowerRefineLevel 2;
upperRefineLevel 3;"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v compressibleInterDyMFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    tar -czf "$REF/start.tar.gz" -C "$base" "$T0"
    for n in refine unrefine; do
        (cd "$WORK/$n" && compressibleInterDyMFoam > log.compressibleInterDyMFoam 2>&1)
        mkdir -p "$REF/$n"
        for f in $REFFIELDS; do gzip -c "$WORK/$n/$T1/$f" > "$REF/$n/$f.gz"; done
    done
    grep -q "Refined from 1304 to 1332 cells" "$WORK/refine/log.compressibleInterDyMFoam" ||
        { echo "refine: v2412 did not refine 4 cells"; exit 1; }
    grep -q "Unrefined from 1304 to 800 cells" "$WORK/unrefine/log.compressibleInterDyMFoam" ||
        { echo "unrefine: v2412 did not coarsen back to 800 cells"; exit 1; }
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

fail=0
for n in refine unrefine; do
    mkdir -p "$WORK/ref/$n"
    for f in $REFFIELDS; do gunzip -c "$REF/$n/$f.gz" > "$WORK/ref/$n/$f"; done
done
compare() {  # label case-dir name
    echo "-- $1"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$2/$T1" "$WORK/ref/$3" "$TOL" $FIELDLIST; then echo "$1: PASS"; else echo "$1: FAIL"; return 1; fi
}
cells() { grep -m1 -oE "nCells: *[0-9]+" "$1/$T1/polyMesh/owner" | grep -oE "[0-9]+" || true; }

if vela "$WORK/refine"; then
    [ "$(cells "$WORK/refine")" = 1332 ] || { echo "refine: $(cells "$WORK/refine") cells, expected 1332"; fail=1; }
    compare "refine step at $T1" "$WORK/refine" refine || fail=1
else fail=1; fi
if vela "$WORK/unrefine"; then
    [ "$(cells "$WORK/unrefine")" = 800 ] || { echo "unrefine: $(cells "$WORK/unrefine") cells, expected 800"; fail=1; }
    compare "unrefine step at $T1" "$WORK/unrefine" unrefine || fail=1
else fail=1; fi

control() {  # label case-name file-edit(python old/new or "") env...
    local label=$1 n=$2; shift 2
    local d="$WORK/control_$n"
    rm -rf "${d:?}"; cp -r "$WORK/$n" "$d"; rm -rf "${d:?}/$T1"
    if [ "$1" = correctPhi ]; then
        sub "$d/system/fvSolution" "PIMPLE
{" "PIMPLE
{
    correctPhi      no;"
    fi
    shift
    vela "$d" "$@" || { fail=1; return; }
    if compare "control ($label)" "$d" "$n" > "$d/compare.log" 2>&1; then
        cat "$d/compare.log"; echo "must-fail control ($label) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control ($label): FAIL as required ($(grep -oE 'max \|diff\| = [0-9.e+-]+' "$d/compare.log" | sort -t= -k2 -g | tail -1))"
    fi
}
control "correctPhi no after the refinement" refine correctPhi
control "merged cells' K recomputed from U" unrefine none VELA_V2412_REFINER_K=recomputed

[ "$fail" = 0 ] && echo "compressible_refine_v2412_validation.sh: all passed" || echo "compressible_refine_v2412_validation.sh: FAILED"
exit "$fail"

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's wall boiling in
# chtMultiRegionTwoPhaseEulerFoam, on its solidQuenching2D tutorial: a
# 1123 K steel block quenched in 333 K water (reacting two-phase Euler fluid
# region, faceMomentum, mixtureKEpsilon, IshiiZuber drag, Antal wall
# lubrication, thermal phase change), coupled through
# turbulentTemperatureTwoPhaseRadCoupledMixed, with wall boiling in the
# film-boiling regime. v2412 changed the alphatWallBoilingWallFunction
# (latent heat from the liquid enthalpy at saturation, the liquid
# temperature, the film-boiling properties at the wall saturation
# temperature, Jeschar's MHF, the vapour's alphat), clamps the reacting
# phase fraction to [1e-15, 1 - 1e-15], and takes the wall normal of the
# cells on a wall from another face of the mesh (cellDistFuncs::
# correctBoundaryCells adds the cell's own wall face index to the nearest
# one), which moves the bubbles through the wall lubrication.
#
# OpenFOAM v2412 is not installed in CI, so the case is built from the
# v1912 tutorial with the installed OpenFOAM (blockMesh, topoSet,
# splitMeshRegions, setFields; 70 x 85 cells instead of 140 x 170), turned
# into the v2412 form (hConst thermo, a "Version: 2412" banner) and run for
# 20 steps of 1e-5 s with tight linear solvers. The water fields
# (alpha.gas, U.gas, U.liquid, p_rgh, T.liquid and T.gas as their deviation
# from 333 K, k.liquid, epsilon.liquid, alphat.liquid, wDmdt) and the
# solid's T (deviation from 1123 K) are compared with what OpenFOAM v2412
# computed for the same case, stored in tests/cht/data/v2412WallBoiling/ref
# (17 digits): the largest difference must be below 1e-6 times the largest
# reference value (the codes agree to ~5e-8).
# The second case, reactingMultiphaseEulerFoam's wallBoiling1D_2phase
# (20 steps), checks v2412's phase-fraction clamp in the multiphase system;
# its fields are compared in the same way.
# Must-fail controls: Bromley's film-boiling length scale L 1e-3 ->
# 1.001e-3, and the v1912 banner (the v1912 rules) in each case.
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 REF_SOLVER=<command> rewrites the stored reference:
# the case is built as above, then `<command> <case-dir>` must run the case's OpenFOAM v2412
# application in it.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/cht/v2412_wall_boiling_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_wall_boiling_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_wall_boiling_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412WallBoiling"
COMPARE="$HERE/../solvers/compare_fields.py"
command -v blockMesh >/dev/null || { echo "OpenFOAM is not sourced (blockMesh not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/heatTransfer/chtMultiRegionTwoPhaseEulerFoam/solidQuenching2D" ]; then
        TUT=$d/heatTransfer/chtMultiRegionTwoPhaseEulerFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v blockMesh), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" > /dev/null; }
t=0.0002

# --- the case (v2412 form) -----------------------------------------------------
c="$WORK/solidQuenching2D"
rm -rf "${c:?}"
cp -r "$TUT/solidQuenching2D" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.*
sed -i 's/(140 170 1)/(70 85 1)/' "$c/system/blockMeshDict"
grep -q "(70 85 1)" "$c/system/blockMeshDict" || { echo "blockMeshDict: cell counts not found"; exit 1; }
# v2412's 0.orig/water/alpha.gas starts uniform 0 (v1912's lists 23300
# values, the fine mesh's); setFields fills it.
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && cp -r 0.orig 0 &&
    foamDictionary -entry internalField -set "uniform 0" 0/water/alpha.gas > /dev/null &&
    splitMeshRegions -cellZonesOnly -overwrite > log.splitMeshRegions 2>&1 &&
    setFields -region water > log.setFields 2>&1) || { echo "case setup failed"; exit 1; }
foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
for e in "adjustTimeStep no" "deltaT 1e-5" "endTime $t" "writeControl timeStep" "writeInterval 20" \
    "writeFormat ascii" "writePrecision 17" "timePrecision 8"; do
    set -- $e
    fd -entry "$1" -set "$2" "$c/system/controlDict"
done
ws="$c/system/water/fvSolution"
tight='{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }'
fd -entry solvers/rho -set "$tight" "$ws"
fd -entry solvers/rhoFinal -set "$tight" "$ws"
fd -entry solvers/p_rgh -set '{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }' "$ws"
fd -entry solvers/p_rghFinal -set '{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }' "$ws"
fd -entry 'solvers/"(e|h|k|epsilon).*"' \
    -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; maxIter 2000; }' "$ws"
fd -entry 'solvers/"(U)"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }' "$ws"
fd -entry 'solvers/"(U)Final"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }' "$ws"
fd -entry solvers/h -set "$tight" "$c/system/solid/fvSolution"
fd -entry solvers/hFinal -set "$tight" "$c/system/solid/fvSolution"
# v2412 form: hConst reads Tref and Href (v1912's hRefConst), and the
# banner selects the v2412 rules.
for p in gas liquid; do
    fd -entry thermoType.thermo -set hConst "$c/constant/water/thermophysicalProperties.$p"
done
banner() { sed -i "s/O peration     | Version:.*/O peration     | Version:  $2/" "$1/system/controlDict"; }
banner "$c" 2412
grep -q "Version:  2412" "$c/system/controlDict" || { echo "controlDict: banner not found"; exit 1; }

# The reactingMultiphaseEulerFoam case: wallBoiling1D_2phase (1-D boiling
# channel, laminar gas, kEpsilon liquid), 20 steps of 1e-4 s, eConst thermo
# (v1912's eRefConst). v2412 clamps every moving phase to [1e-15, 1 - 1e-15]
# after the alpha solve: the vapour, absent at the start, sits at 1e-15 and
# drives a small interfacial mass transfer that v1912's clip(0, 1) leaves
# at 0. The temperatures move by only ~3e-8 K in 20 steps, so they are
# compared as they are (their deviation from 368 K is round-off).
m="$WORK/wallBoiling1D_2phase"
tm=0.002
rm -rf "${m:?}"
cp -r "$TUT/../../multiphase/reactingMultiphaseEulerFoam/RAS/wallBoiling1D_2phase" "$m"
chmod -R u+w "$m"
rm -rf "$m"/log.*
(cd "$m" && blockMesh > log.blockMesh 2>&1) || { echo "wallBoiling1D_2phase: blockMesh failed"; exit 1; }
for e in "adjustTimeStep no" "deltaT 1e-4" "endTime $tm" "writeControl timeStep" "writeInterval 20" \
    "writeFormat ascii" "writePrecision 17" "timePrecision 8"; do
    set -- $e
    fd -entry "$1" -set "$2" "$m/system/controlDict"
done
foamDictionary -entry functions -remove "$m/system/controlDict" > /dev/null 2>&1 || true
sed -i -E -e 's/^( *tolerance +)[^;]*;/\11e-14;/' -e 's/^( *relTol +)[^;]*;/\10;/' \
    -e 's/^( *solver +)GAMG;/\1PCG; preconditioner DIC; maxIter 5000;/' \
    -e 's/^( *solver +)smoothSolver;/\1PBiCGStab; preconditioner DILU;/' -e 's/smoother +[A-Za-z]+;//' \
    "$m/system/fvSolution"
for p in gas liquid; do
    fd -entry thermoType.thermo -set eConst "$m/constant/thermophysicalProperties.$p"
done
# Entries the tutorial carries that neither code reads (the constant
# saturation model's function, the heat-flux walls' phase, the
# phaseFraction partitioning's alphaCrit), removed for -strict.
fd -entry saturationModel.function -remove "$m/constant/phaseProperties"
fd -entry saturationModel.functionCoeffs -remove "$m/constant/phaseProperties"
for w in wall1 wall2; do
    fd -entry boundaryField.$w.phase -remove "$m/0/T.liquid"
    fd -entry boundaryField.$w.partitioningModel.alphaCrit -remove "$m/0/alphat.liquid"
done
banner "$m" 2412
grep -q "Version:  2412" "$m/system/controlDict" || { echo "controlDict: banner not found"; exit 1; }

# <case>:<time>:<region dir or .>:<reference dir>:<fields>
water="alpha.gas U.gas U.liquid p_rgh T.liquid T.gas k.liquid epsilon.liquid alphat.liquid wDmdt.gasAndLiquid"
mpf="alpha.gas alpha.liquid U.gas U.liquid p_rgh T.gas T.liquid iDmdt.gasAndLiquid k.liquid"
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    [ -n "${REF_SOLVER:-}" ] || { echo "MAKE_REFERENCE needs REF_SOLVER (runs v2412 in a case dir)"; exit 1; }
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref/water" "$DATA/ref/solid" "$DATA/ref/wallBoiling1D_2phase"
    for x in "$c" "$m"; do
        r="$WORK/reference_$(basename "$x")"
        rm -rf "${r:?}"
        cp -r "$x" "$r"
        $REF_SOLVER "$r"
    done
    r="$WORK/reference_solidQuenching2D"
    [ -d "$r/$t/water" ] || { echo "the reference run wrote no $t"; exit 1; }
    for f in $water; do gzip -9n < "$r/$t/water/$f" > "$DATA/ref/water/$f.gz"; done
    gzip -9n < "$r/$t/solid/T" > "$DATA/ref/solid/T.gz"
    r="$WORK/reference_wallBoiling1D_2phase"
    [ -d "$r/$tm" ] || { echo "the reference run wrote no $tm"; exit 1; }
    for f in $mpf; do gzip -9n < "$r/$tm/$f" > "$DATA/ref/wallBoiling1D_2phase/$f.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi
ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref/water" "$ref/solid" "$ref/wallBoiling1D_2phase"
for f in $water; do gunzip < "$DATA/ref/water/$f.gz" > "$ref/water/$f"; done
gunzip < "$DATA/ref/solid/T.gz" > "$ref/solid/T"
for f in $mpf; do gunzip < "$DATA/ref/wallBoiling1D_2phase/$f.gz" > "$ref/wallBoiling1D_2phase/$f"; done

# --- run and compare ------------------------------------------------------------
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
cmpw="alpha.gas U.gas U.liquid p_rgh T.liquid@333 T.gas@333 k.liquid epsilon.liquid alphat.liquid wDmdt.gasAndLiquid"
cmpm="alpha.gas alpha.liquid U.gas U.liquid p_rgh T.gas T.liquid iDmdt.gasAndLiquid k.liquid"
compareCht() {
    local ok=0
    python3 "$COMPARE" "$1/$t/water" "$ref/water" 1e-6 $cmpw | sed 's/^/  water /' || ok=1
    python3 "$COMPARE" "$1/$t/solid" "$ref/solid" 1e-6 T@1123 | sed 's/^/  solid /' || ok=1
    return $ok
}
compareMp() {
    python3 "$COMPARE" "$1/$tm" "$ref/wallBoiling1D_2phase" 1e-6 $cmpm | sed 's/^/  /'
}
fail=0
# control <case dir> <compare function> <what>: the run must not match.
control() {
    local d=$1 cmp=$2 what=$3
    if ! vela "$d" "$d/log.vela"; then
        echo "  must-fail control ($what): the run failed"
        fail=1
    elif $cmp "$d" > "$d/compare.txt"; then
        echo "  must-fail control ($what): PASSED the comparison, so the gate cannot see it"
        cat "$d/compare.txt"
        fail=1
    else
        echo "  must-fail control ($what): detected (as required)"
    fi
}
# check <case> <compare function> <application> <time>: run, compare, the
# v1912-banner control, and a second run for determinism.
check() {
    local x=$1 cmp=$2 app=$3 tt=$4 v="$WORK/vela_$(basename "$1")"
    rm -rf "${v:?}" "${v:?}_again" "${v:?}_v1912"
    for d in "$v" "${v}_again" "${v}_v1912"; do cp -r "$x" "$d"; done
    echo "== $(basename "$x") v2412 form ($app, t = $tt)"
    vela "$v" "$v/log.vela" || { echo "vela failed"; tail "$v/log.vela"; fail=1; return; }
    grep -q "^VelaCFD .* vela ($app)" "$v/log.vela" || { echo "vela did not run $app"; fail=1; }
    $cmp "$v" || fail=1
    banner "${v}_v1912" v1912
    control "${v}_v1912" $cmp "v1912 banner"
    vela "${v}_again" "${v}_again/log.vela" || { echo "second run failed"; fail=1; }
    if diff -r "$v/$tt" "${v}_again/$tt" > /dev/null; then
        echo "  determinism: identical output"
    else
        echo "  determinism: the second run differs"
        fail=1
    fi
}
check "$c" compareCht chtMultiRegionTwoPhaseEulerFoam $t
vl="$WORK/vela_solidQuenching2D_L"
rm -rf "${vl:?}"
cp -r "$c" "$vl"
fd -entry boundaryField.water_to_solid.filmBoilingModel.L -set 1.001e-3 "$vl/0/water/alphat.liquid"
control "$vl" compareCht "Bromley L 1.001e-3"
check "$m" compareMp reactingMultiphaseEulerFoam $tm

if [ "$fail" = 0 ]; then echo "== selected cases passed"; else echo "== FAILED"; exit 1; fi

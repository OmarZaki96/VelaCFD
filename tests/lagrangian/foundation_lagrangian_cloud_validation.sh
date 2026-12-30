#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's new Lagrangian library (libLagrangianCloud,
# as in the incompressibleFluid/TJunction tutorial): the kinematicParticleCloud
# and cloudAge function objects, against particle fields OpenFOAM 13's foamRun
# wrote for the same case (tests/lagrangian/data/foundationLagrangianCloud).
#
# A 1 x 0.5 x 0.2 m box (20 x 10 x 4 cells) of still fluid; a patchInjection
# puts 2000 particles/s on the inlet patch (OpenFOAM 13's two generators per
# model, seeded with the model name's hash; the face-triangle area search),
# 4 m/s into the box, with RosinRammler sizes from a distribution source
# (its own generator, seeded with "d:inlet"). SchillerNaumannDrag (implicit
# Sp), linear tracking with maxTimeStepFraction and
# maxCellLengthScaleFraction sub-steps, cellPoint Uc. The walls take
# reboundVelocity (e 0.8, mu 0.05): about 2000 rebounds; the outlet takes
# escapeVelocity: 77 particles leave. 300 steps of 2 ms; cell, face,
# faceTri, barycentric coordinates, U, d and age of all 1123 particles left
# at 0.6 s must equal OpenFOAM 13's (tolerance 1e-12, labels exact).
# The distribution function objects: LagrangianDistribution of d, U and age
# weighted by d, cloudSurfaceDistribution of the injected particles on the
# inlet, the escaping ones on the outlet and the rebounding ones on the
# walls (each patch crossing, after the rebound; ranges growing as samples
# come, the sums re-binned): the files must be identical to OpenFOAM 13's.
# The cloud files as written (boundary conditions, sources, the injection's
# and drag's state, the surface distributions' sums) must equal OpenFOAM 13's
# apart from the values compared above.
# Must-fail control: wall friction mu 0.05 -> 0.06.
# Determinism: a second run writes the same files.
# Decomposed (2 processes, simple 2 1 1: the particles cross the processor
# patch): vela decomposePar, vela -parallel and vela reconstructPar against
# OpenFOAM 13's decomposePar, foamRun -parallel and reconstructPar
# (data/foundationLagrangianCloud/par): the reconstructed particles, the
# distribution files (ranges and sums over both processes, written by the
# master), the cloud files, and processor 1's state dictionaries
# (processorUniform holds the local generators) must be identical. Must-fail
# control: decomposed 1 2 1 instead (other processes, other streams).
# Restart (the case without the walls distribution's weight field, which
# OpenFOAM 13 cannot continue: it stores no weight fields and stops with
# "Cannot change weight fields at run-time", as VelaCFD must too): to 0.3 s,
# then on from the particles, the models' generator states and the surface
# distributions' sums written there to 0.6 s: the particles and the
# distribution files must equal the uninterrupted run's (OpenFOAM 13's
# restart equals them too). Must-fail controls: the injection's state
# (uniform/inletState) or the inlet distribution's sums deleted before
# going on. Decomposed restart: the 0.3 s state split by vela decomposePar
# (the particles to their processors) and run on 2 processes against
# OpenFOAM 13's decomposePar -latestTime and foamRun -parallel from the
# same state (data/foundationLagrangianCloud/parRestart).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/foundation_lagrangian_cloud_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_lagrangian_cloud_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_lagrangian_cloud_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationLagrangianCloud"
CMP="$HERE/compare_lagrangian13.py"
TOL=${VELA_LAGRANGIAN_CLOUD_TOL:-1e-12}
END=0.6
FIELDS="cell face faceTri coordinates U d age"
# The files as written (boundary conditions, sources, the models' and the
# surface distributions' state dictionaries), values aside.
FILES="U d age uniform/inletState uniform/dragState uniform/inletDistributionProperties
uniform/outletDistributionProperties uniform/wallsDistributionProperties"
CMPF="$HERE/compare_lagrangian13_files.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
PSTATES="processorUniform/inletState uniform/inletState uniform/dragState"

fresh() {  # dir
    rm -rf "${1:?}"
    cp -r "$REF/case" "$1"
}
decomposition() {  # dir "nx ny nz"
    cat > "$1/system/decomposeParDict" << EOF
FoamFile { format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n ($2); }
EOF
}

# The restart cases: to half the end time, then on from the latest time.
HALF=0.3
restartable() {  # dir
    sed -i "s/^endTime .*/endTime         $HALF;/; s/ weightFields (d);//" "$1/system/controlDict"
}
goOn() {  # dir
    sed -i "s/^endTime .*/endTime         $END;/; s/^startFrom .*/startFrom       latestTime;/" "$1/system/controlDict"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    fresh "$WORK/of"
    (cd "$WORK/of" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
    for f in $FIELDS; do
        gzip -9nc "$WORK/of/$END/Lagrangian/cloud/$f" > "$REF/$f.gz"
    done
    mkdir -p "$REF/uniform"
    for f in $FILES; do
        case $f in uniform/*) gzip -9nc "$WORK/of/$END/Lagrangian/cloud/$f" > "$REF/$f.gz" ;; esac
    done
    rm -rf "${REF:?}/distributions"
    for d in "$WORK/of/postProcessing"/*/; do
        fo=$(basename "$d")
        mkdir -p "$REF/distributions/$fo"
        for f in "$d/$END"/*.xy; do
            gzip -9nc "$f" > "$REF/distributions/$fo/$(basename "$f").gz"
        done
    done
    fresh "$WORK/ofpar"
    decomposition "$WORK/ofpar" "2 1 1"
    (cd "$WORK/ofpar" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 foamRun -parallel > log.foamRun 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1)
    rm -rf "${REF:?}/par"
    mkdir -p "$REF/par/processor1/uniform" "$REF/par/processor1/processorUniform"
    for f in $FIELDS; do
        gzip -9nc "$WORK/ofpar/$END/Lagrangian/cloud/$f" > "$REF/par/$f.gz"
    done
    for f in $PSTATES; do
        gzip -9nc "$WORK/ofpar/processor1/$END/Lagrangian/cloud/$f" > "$REF/par/processor1/$f.gz"
    done
    for d in "$WORK/ofpar/postProcessing"/*/; do
        fo=$(basename "$d")
        mkdir -p "$REF/par/distributions/$fo"
        for f in "$d/$END"/*.xy; do
            gzip -9nc "$f" > "$REF/par/distributions/$fo/$(basename "$f").gz"
        done
    done
    fresh "$WORK/ofparRestart"
    restartable "$WORK/ofparRestart"
    decomposition "$WORK/ofparRestart" "2 1 1"
    (cd "$WORK/ofparRestart" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1 && goOn . &&
        decomposePar -latestTime > log.decomposePar 2>&1 && $MPIRUN -np 2 foamRun -parallel > log.foamRun2 2>&1 &&
        reconstructPar -latestTime > log.reconstructPar 2>&1)
    rm -rf "${REF:?}/parRestart"
    mkdir -p "$REF/parRestart"
    for f in $FIELDS; do
        gzip -9nc "$WORK/ofparRestart/$END/Lagrangian/cloud/$f" > "$REF/parRestart/$f.gz"
    done
    for d in "$WORK/ofparRestart/postProcessing"/*/; do
        fo=$(basename "$d")
        mkdir -p "$REF/parRestart/distributions/$fo"
        for f in "$d/$END"/*.xy; do
            gzip -9nc "$f" > "$REF/parRestart/distributions/$fo/$(basename "$f").gz"
        done
    done
    echo "reference rewritten in $REF"
    exit 0
fi

run() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

fresh "$WORK/vela"
run "$WORK/vela"
echo "== cloud at $END s"
python3 "$CMP" "$REF" "$WORK/vela/$END/Lagrangian/cloud" "$TOL" $FIELDS
echo "== the cloud files as OpenFOAM 13 writes them"
# shellcheck disable=SC2086
python3 "$CMPF" "$REF" "$WORK/vela/$END/Lagrangian/cloud" $FILES
echo "== distributions at $END s"
n=0
for g in "$REF/distributions"/*/*.xy.gz; do
    fo=$(basename "$(dirname "$g")")
    f=$(basename "$g" .gz)
    out="$WORK/vela/postProcessing/$fo/$END/$f"
    [ -f "$out" ] || { echo "missing $out"; exit 1; }
    gunzip -c "$g" | cmp - "$out" || { echo "$fo/$f differs from OpenFOAM 13's"; exit 1; }
    n=$((n + 1))
done
[ "$n" -ge 10 ] || { echo "only $n distribution files"; exit 1; }
echo "$n distribution files identical"

echo "== must-fail control: wall friction mu 0.05 -> 0.06"
fresh "$WORK/control"
sed -i 's/mu 0.05;/mu 0.06;/' "$WORK/control/0/Lagrangian/cloud/U"
grep -q 'mu 0.06;' "$WORK/control/0/Lagrangian/cloud/U"
run "$WORK/control"
if python3 "$CMP" "$REF" "$WORK/control/$END/Lagrangian/cloud" "$TOL" coordinates U; then
    echo "control passed: the comparison does not see the wall friction"
    exit 1
fi
if python3 "$CMPF" "$REF" "$WORK/control/$END/Lagrangian/cloud" U > /dev/null; then
    echo "control passed: the file comparison does not see the wall friction"
    exit 1
fi

echo "== determinism"
fresh "$WORK/again"
run "$WORK/again"
for f in $FIELDS; do
    cmp "$WORK/vela/$END/Lagrangian/cloud/$f" "$WORK/again/$END/Lagrangian/cloud/$f"
done
diff -r "$WORK/vela/postProcessing" "$WORK/again/postProcessing"

runPar() {  # dir "nx ny nz"
    fresh "$1"
    decomposition "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { tail -20 "$1"/log.* 2>/dev/null; return 1; }
}
echo "== decomposed (2 processes): reconstructed cloud at $END s"
runPar "$WORK/par" "2 1 1"
# shellcheck disable=SC2086
python3 "$CMP" "$REF/par" "$WORK/par/$END/Lagrangian/cloud" "$TOL" $FIELDS
python3 "$CMPF" "$REF/par" "$WORK/par/$END/Lagrangian/cloud" U d age
echo "== decomposed: processor 1's state dictionaries"
# shellcheck disable=SC2086
python3 "$CMPF" "$REF/par/processor1" "$WORK/par/processor1/$END/Lagrangian/cloud" $PSTATES
echo "== decomposed: distributions at $END s"
n=0
for g in "$REF/par/distributions"/*/*.xy.gz; do
    fo=$(basename "$(dirname "$g")")
    f=$(basename "$g" .gz)
    out="$WORK/par/postProcessing/$fo/$END/$f"
    [ -f "$out" ] || { echo "missing $out"; exit 1; }
    gunzip -c "$g" | cmp - "$out" || { echo "decomposed $fo/$f differs from OpenFOAM 13's"; exit 1; }
    n=$((n + 1))
done
[ "$n" -ge 10 ] || { echo "only $n decomposed distribution files"; exit 1; }
echo "$n decomposed distribution files identical"
echo "== must-fail control: decomposed 1 2 1"
runPar "$WORK/parControl" "1 2 1"
if python3 "$CMP" "$REF/par" "$WORK/parControl/$END/Lagrangian/cloud" "$TOL" coordinates U; then
    echo "control passed: the decomposed comparison does not see the decomposition"
    exit 1
fi
sameDistributions() {  # reference-dir case-dir [skip-pattern]
    local n=0 g fo f out
    for g in "$1"/*/*.xy.gz; do
        fo=$(basename "$(dirname "$g")")
        [ -n "${3:-}" ] && case "$fo" in $3) continue ;; esac
        f=$(basename "$g" .gz)
        out="$2/postProcessing/$fo/$END/$f"
        [ -f "$out" ] || { echo "missing $out"; return 1; }
        gunzip -c "$g" | cmp -s - "$out" || { echo "$fo/$f differs from OpenFOAM 13's"; return 1; }
        n=$((n + 1))
    done
    echo "$n distribution files identical"
}
echo "== restart at $HALF s: on to $END s"
fresh "$WORK/half"
restartable "$WORK/half"
run "$WORK/half"
resume() {  # dir: a copy of the half-way run, going on
    rm -rf "${1:?}"
    cp -r "$WORK/half" "$1"
    goOn "$1"
}
resume "$WORK/restart"
(cd "$WORK/restart" && "$BUILD/vela" -strict > log.vela2 2>&1) || { tail -20 "$WORK/restart/log.vela2"; exit 1; }
# shellcheck disable=SC2086
python3 "$CMP" "$REF" "$WORK/restart/$END/Lagrangian/cloud" "$TOL" $FIELDS
sameDistributions "$REF/distributions" "$WORK/restart" "wallsDistribution"
echo "== must-fail control: restart without the injection's state"
resume "$WORK/restartNoState"
rm "$WORK/restartNoState/$HALF/Lagrangian/cloud/uniform/inletState"
(cd "$WORK/restartNoState" && "$BUILD/vela" -strict > log.vela2 2>&1) || { tail -20 "$WORK/restartNoState/log.vela2"; exit 1; }
if python3 "$CMP" "$REF" "$WORK/restartNoState/$END/Lagrangian/cloud" "$TOL" coordinates d > /dev/null; then
    echo "control passed: the restart comparison does not see the injection's generators"
    exit 1
fi
echo "== must-fail control: restart without the inlet distribution's sums"
resume "$WORK/restartNoSums"
rm "$WORK/restartNoSums/$HALF/Lagrangian/cloud/uniform/inletDistributionProperties"
(cd "$WORK/restartNoSums" && "$BUILD/vela" -strict > log.vela2 2>&1) || { tail -20 "$WORK/restartNoSums/log.vela2"; exit 1; }
if gunzip -c "$REF/distributions/inletDistribution/d.xy.gz" | cmp -s - "$WORK/restartNoSums/postProcessing/inletDistribution/$END/d.xy"; then
    echo "control passed: the restart comparison does not see the stored sums"
    exit 1
fi
echo "== a restart with the walls distribution's weight field stops, as OpenFOAM 13's"
resume "$WORK/restartWeights"
sed -i 's/fields (U); nBins 10;/fields (U); weightFields (d); nBins 10;/' "$WORK/restartWeights/system/controlDict"
grep -q 'weightFields (d)' "$WORK/restartWeights/system/controlDict"
if (cd "$WORK/restartWeights" && "$BUILD/vela" -strict > log.vela2 2>&1); then
    echo "a restart with a weight field ran (OpenFOAM 13 stops)"
    exit 1
fi
grep -q 'Cannot change weight fields at run-time' "$WORK/restartWeights/log.vela2"
echo "== decomposed restart (2 processes): reconstructed cloud at $END s"
resume "$WORK/parRestart"
decomposition "$WORK/parRestart" "2 1 1"
(cd "$WORK/parRestart" && "$BUILD/vela" decomposePar -latestTime > log.decomposePar 2>&1 &&
    $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela2 2>&1 &&
    "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
    { tail -20 "$WORK/parRestart"/log.* 2>/dev/null; exit 1; }
# shellcheck disable=SC2086
python3 "$CMP" "$REF/parRestart" "$WORK/parRestart/$END/Lagrangian/cloud" "$TOL" $FIELDS
sameDistributions "$REF/parRestart/distributions" "$WORK/parRestart"
echo "foundation_lagrangian_cloud_validation.sh: OK"

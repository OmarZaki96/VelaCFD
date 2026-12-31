#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2606's multi-material solids: solidFoam with
# mixture pureZoneMixture (one set of solid properties per cellZone, plus
# "none" for the cells in no zone), constAnIso conductivities turned by a
# coordinate system, and externalWallHeatFluxTemperature walls with
# kappaMethod directionalSolidThermo. v2606 adds an explicit correction to
# the energy equation of such solids: fvm::laplacian(A, h) -
# fvc::laplacian(A, h) + fvc::laplacian(K, T) with face tensors whose normal
# part is the harmonic mean of the two cells (A = aniAlpha, K = aniAlpha Cp).
# It is the case of the heatTransfer/solidFoam/multiSolidWithAnisoConduction
# tutorial on a small mesh of our own: four skewed blocks (zoneA, zoneB,
# zoneC and one in no zone) with different Cp, rho and conductivity, a
# heater in zoneC, fixed, zeroGradient and heat-transfer walls (one h a
# PatchFunction1). OpenFOAM v1912, which CI installs, has no such mixture,
# so the results are compared with what OpenFOAM v2606 computed for the
# same case, stored in tests/heatTransfer/data/v2606MultiSolidAniso/ref
# (T at the converged iteration, 17 digits).
#
# Tight linear solves (PCG, 1e-15) and SIMPLE residualControl h 1e-5:
# OpenFOAM stops after 10 iterations and so must Vela (the residuals depend
# on the per-material enthalpy reference and on how the explicit terms take
# the walls' boundary coefficients). T must agree within 1e-10 of its
# largest change from 300 K (it agrees to ~1e-15). Must-fail controls:
# zoneB's third conductivity 2.2 instead of 2, and the walls' kappaMethod
# solidThermo. Determinism: a second run writes identical bytes.
#
# Decomposed (2 processors, simple 2 1 1, the cut through zoneA/zoneB):
# v2606 takes a processor face's properties from its own cell's zone, so its
# decomposed run differs from its serial one (by 4% of the rise here) and
# Vela follows the decomposed run. Stage par_st: this case with the walls'
# kappaMethod solidThermo, compared with OpenFOAM v2606's own 2-processor
# run (ref/par_st, reconstructed, at its converged iteration); stage
# iso_par: isotropic conductivities (constIso, kappaMethod solidThermo), 20
# iterations (ref/iso_par). Each must also differ from the serial answer
# (must-fail: compared with Vela's own serial run). Skipped without mpirun
# or an MPI build.
#
# MAKE_REFERENCE=1 with OpenFOAM v2606 sourced rewrites the stored reference.
#
# Usage: tests/heatTransfer/v2606_multi_solid_aniso_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2606_multi_solid_aniso_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2606_multi_solid_aniso_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2606MultiSolidAniso"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_MSA_TOL:-1e-10}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# The iteration SIMPLE converged at: the one time directory written.
convergedAt() {
    (cd "$1" && ls -d [1-9]* 2>/dev/null | sort -n | tail -1)
}

# OpenFOAM's MPI launcher (as root it needs --allow-run-as-root).
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

# isotropic dir: constIso conductivities (the first principal value) and
# kappaMethod solidThermo walls, 20 iterations.
isotropic() {
    sed -i 's/transport       constAnIso;/transport       constIso;/; s/kappa (\([0-9.]*\) [0-9.]* [0-9.]*);/kappa \1;/; /^coordinateSystem/,/^}/d' \
        "$1/constant/thermophysicalProperties"
    sed -i 's/kappaMethod     directionalSolidThermo;/kappaMethod     solidThermo;/' "$1/0/T"
    sed -i 's/^endTime .*/endTime         20;/; s/^writeInterval .*/writeInterval   20;/' "$1/system/controlDict"
}

# The decomposed stages and their case edits.
PAR_STAGES="par_st iso_par"
variant() {  # stage dir
    case $1 in
    par_st) sed -i 's/kappaMethod     directionalSolidThermo;/kappaMethod     solidThermo;/' "$2/0/T" ;;
    iso_par) isotropic "$2" ;;
    esac
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for k in $PAR_STAGES; do
        c="$WORK/reference-$k"
        fresh "$c"
        variant "$k" "$c"
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
            $MPIRUN -np 2 solidFoam -parallel > log.run 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { tail -20 "$c"/log.*; echo "OpenFOAM failed ($k)"; exit 1; }
        n=$(convergedAt "$c")
        rm -rf "${DATA:?}/ref/$k"; mkdir -p "$DATA/ref/$k"
        cp "$c/$n/T" "$DATA/ref/$k/"
        echo "$n" > "$DATA/ref/$k/iterations"
    done
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && solidFoam > log.run 2>&1)
    n=$(convergedAt "$c")
    grep -q "SIMPLE solution converged in $n iterations" "$c/log.run" || { echo "OpenFOAM did not converge"; exit 1; }
    rm -f "$DATA/ref/T" "$DATA/ref/iterations"
    mkdir -p "$DATA/ref"
    cp "$c/$n/T" "$DATA/ref/"
    echo "$n" > "$DATA/ref/iterations"
    echo "reference written to $DATA/ref (converged in $n iterations)"
    exit 0
fi
N=$(cat "$DATA/ref/iterations")

runVela() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compareRun() {
    local d=$1 n
    n=$(convergedAt "$d")
    if [ "$n" != "$N" ]; then
        echo "converged after ${n:-no} iterations, OpenFOAM after $N"
        return 1
    fi
    grep -q "SIMPLE solution converged in $N iterations" "$d/log.vela" || { echo "no convergence message"; return 1; }
    python3 "$FIELDS" "$d/$N" "$DATA/ref" "$TOL" T@300
}

fail=0
c="$WORK/vela"
fresh "$c"
runVela "$c" || { echo "Vela run failed"; exit 1; }
echo "== multi-material anisotropic solid, converged iteration $N"
compareRun "$c" || fail=1

c2="$WORK/vela2"
fresh "$c2"
runVela "$c2" || { echo "second Vela run failed"; exit 1; }
cmp -s "$c/$N/T" "$c2/$N/T" || { echo "determinism: T differs between runs"; fail=1; }

# control label sed-expression file: must FAIL against the reference
control() {
    local label=$1 expr=$2 f=$3 ctl="$WORK/control"
    fresh "$ctl"
    sed -i "$expr" "$ctl/$f"
    if cmp -s "$ctl/$f" "$DATA/case/$f"; then
        echo "must-fail control ($label): the edit changed nothing in $f"
        fail=1
        return
    fi
    runVela "$ctl" || { echo "must-fail control ($label): the run failed"; fail=1; return; }
    if compareRun "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control ($label) fails as required"
    fi
}
control "zoneB kappa (20 6 2.2)" 's/kappa (20 6 2);/kappa (20 6 2.2);/' constant/thermophysicalProperties
control "kappaMethod solidThermo" 's/kappaMethod     directionalSolidThermo;/kappaMethod     solidThermo;/' 0/T

# Decomposed stages (see the header).
runPar() {  # dir
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 "$VELA" -parallel -strict > log.vela 2>&1 &&
        "$VELA" reconstructPar -latestTime > log.reconstructPar 2>&1) || { tail -n 20 "$1"/log.*; return 1; }
}
mkdir -p "$WORK/none"
if ! command -v mpirun > /dev/null; then
    echo "== decomposed stages: SKIPPED (mpirun not found)"
elif "$VELA" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== decomposed stages: SKIPPED (VelaCFD built without MPI)"
else
    for k in $PAR_STAGES; do
        c="$WORK/vela-$k"
        fresh "$c"
        variant "$k" "$c"
        runPar "$c" || { echo "FAIL $k (run)"; fail=1; continue; }
        n=$(convergedAt "$c") nr=$(cat "$DATA/ref/$k/iterations")
        if [ "$n" != "$nr" ]; then
            echo "FAIL $k: last iteration ${n:-none}, OpenFOAM $nr"; fail=1; continue
        fi
        echo "== $k, iteration $n"
        python3 "$FIELDS" "$c/$n" "$DATA/ref/$k" "$TOL" T@300 || fail=1
    done
    # must-fail: the decomposed answer is not the serial one.
    for k in $PAR_STAGES; do
        c="$WORK/vela-ser-$k"
        fresh "$c"
        variant "$k" "$c"
        runVela "$c" || { echo "Vela serial run failed ($k)"; fail=1; continue; }
        serial="$c/$(convergedAt "$c")"
        if python3 "$FIELDS" "$WORK/vela-$k/$(cat "$DATA/ref/$k/iterations")" "$serial" "$TOL" T@300 > "$WORK/serial-$k.log" 2>&1; then
            cat "$WORK/serial-$k.log"; echo "must-fail control ($k vs serial) PASSED"; fail=1
        else
            echo "must-fail control ($k vs serial) fails as required"
        fi
    done
fi

if [ $fail = 0 ]; then echo "v2606 multi-material solid validation PASSED"; else echo "v2606 multi-material solid validation FAILED"; fi
exit $fail

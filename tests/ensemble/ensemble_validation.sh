#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Gate of `vela ensemble` (many cases at once in one process): every case of
# an ensemble must write exactly the bytes it writes when run alone.
#
# The ensemble mixes solver families and a parameter sweep:
#   - cavity (icoFoam) with four viscosities (a parameter sweep),
#   - pitzDaily (simpleFoam, kEpsilon), 20 iterations, also with the
#     controlDict banners of OpenFOAM v2412 and OpenFOAM 13 (their dialects:
#     a case's dialect and other read settings are its own in an ensemble),
#   - damBreak (interFoam, setFields), to t = 0.02.
# Each case is run alone with `vela`, then all of them together with
# `vela ensemble`, twice (all at once, then 3 at a time); every file written
# by the solver must be identical (cmp), not just close.
#
# Controls:
#   - must-fail: cavity_nu2's ensemble result is compared with the single
#     run of cavity_nu1, and the comparison must FAIL;
#   - a broken case in the ensemble (controlDict naming an unknown
#     application) must make `vela ensemble` exit non-zero, report it, and
#     leave the other cases' results identical.
#
# In CPU builds the sums of the OpenMP reductions depend on the number of
# threads, so single runs and ensemble cases must use the same number:
# OMP_NUM_THREADS is fixed (2 unless set). GPU results do not depend on it.
#
# Usage: tests/ensemble/ensemble_validation.sh <build-dir> [work-dir]
# Needs the OpenFOAM tutorials (FOAM_TUTORIALS or the Debian package path);
# meshes and initial fields are made with VelaCFD's own utilities.

set -eo pipefail

BUILD=$(cd "${1:?usage: ensemble_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
VELA="$BUILD/vela"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/icoFoam/cavity/cavity" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

# setKey <file> <key> <value>: replaces the first `key ...;` entry.
setKey() { sed -i -E "0,/^([[:space:]]*)$2[[:space:]]+[^;]*;/s//\1$2 $3;/" "$1"; }

SRC="$WORK/src"
rm -rf "${SRC:?}"
mkdir -p "$SRC"
make_cases() {
    local nu
    for nu in 1 2 3 4; do
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$SRC/cavity_nu$nu"
        sed -i -E "s/^nu .*/nu              [0 2 -1 0 0 0 0] 0.0$nu;/" "$SRC/cavity_nu$nu/constant/transportProperties"
        setKey "$SRC/cavity_nu$nu/system/controlDict" endTime 0.1
        setKey "$SRC/cavity_nu$nu/system/controlDict" writeInterval 10
        "$VELA" blockMesh -case "$SRC/cavity_nu$nu" >/dev/null
    done
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$SRC/pitzDaily"
    setKey "$SRC/pitzDaily/system/controlDict" endTime 20
    setKey "$SRC/pitzDaily/system/controlDict" writeInterval 10
    "$VELA" blockMesh -case "$SRC/pitzDaily" >/dev/null
    # The same case as OpenFOAM v2412 and OpenFOAM 13 write it (their
    # controlDict banners): other dialects, so other numbers. Each case keeps
    # its own dialect next to the others.
    cp -r "$SRC/pitzDaily" "$SRC/pitzDaily_v2412"
    sed -i -E '0,/Version: *v?[0-9.]+/s//Version:  v2412/' "$SRC/pitzDaily_v2412/system/controlDict"
    cp -r "$SRC/pitzDaily" "$SRC/pitzDaily_of13"
    sed -i -E '0,/Website: *[^ |]+/s//Website:  https:\/\/openfoam.org/' "$SRC/pitzDaily_of13/system/controlDict"
    cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$SRC/damBreak"
    setKey "$SRC/damBreak/system/controlDict" endTime 0.02
    setKey "$SRC/damBreak/system/controlDict" writeInterval 0.01
    "$VELA" blockMesh -case "$SRC/damBreak" >/dev/null
    [ -d "$SRC/damBreak/0.orig" ] && cp -r "$SRC/damBreak/0.orig" "$SRC/damBreak/0"
    [ -f "$SRC/damBreak/0/alpha.water.orig" ] && cp "$SRC/damBreak/0/alpha.water.orig" "$SRC/damBreak/0/alpha.water"
    "$VELA" setFields -case "$SRC/damBreak" >/dev/null
}
make_cases
CASES=(cavity_nu1 pitzDaily_of13 cavity_nu2 pitzDaily_v2412 cavity_nu3 cavity_nu4 pitzDaily damBreak)

copy_set() { # copy_set <dir>
    rm -rf "${1:?}"
    mkdir -p "$1"
    local c
    for c in "${CASES[@]}"; do cp -r "$SRC/$c" "$1/$c"; done
}
# same <a> <b>: every file the solver wrote in case a equals case b's.
same() {
    diff -rq -x 'log.*' -x 'system' -x 'constant' "$1" "$2" >/dev/null
}

echo "== single runs"
copy_set "$WORK/single"
for c in "${CASES[@]}"; do
    "$VELA" -strict -case "$WORK/single/$c" > "$WORK/single/$c/log.vela" 2>&1 ||
        { echo "single run of $c failed"; tail -20 "$WORK/single/$c/log.vela"; exit 1; }
done

fail=0
for jobs in 0 3; do
    d="$WORK/ensemble_j$jobs"
    copy_set "$d"
    args=()
    [ "$jobs" -gt 0 ] && args=(-jobs "$jobs")
    echo "== vela ensemble ${args[*]}"
    (cd "$d" && "$VELA" ensemble -strict "${args[@]}" "${CASES[@]}")
    for c in "${CASES[@]}"; do
        if same "$WORK/single/$c" "$d/$c"; then
            echo "   $c: identical"
        else
            echo "   $c: DIFFERS from the single run"
            diff -rq -x 'log.*' -x 'system' -x 'constant' "$WORK/single/$c" "$d/$c" | head -5 || true
            fail=1
        fi
    done
done

echo "== must-fail control: cavity_nu2 (ensemble) vs cavity_nu1 (single)"
if same "$WORK/single/cavity_nu1" "$WORK/ensemble_j0/cavity_nu2"; then
    echo "   control comparison passed: the gate cannot see a changed case"
    fail=1
else
    echo "   differs, as it must"
fi

echo "== control: the three dialects of pitzDaily give different results alone"
for c in pitzDaily_v2412 pitzDaily_of13; do
    if same "$WORK/single/pitzDaily" "$WORK/single/$c"; then
        echo "   $c gives pitzDaily's bytes: the dialect cases test nothing"
        fail=1
    else
        echo "   $c differs from pitzDaily, as it must"
    fi
done

echo "== broken case in an ensemble"
d="$WORK/ensemble_broken"
copy_set "$d"
cp -r "$SRC/cavity_nu1" "$d/broken"
setKey "$d/broken/system/controlDict" application noSuchFoam
set +e
(cd "$d" && "$VELA" ensemble "${CASES[@]}" broken) > "$d/ensemble.out" 2>&1
rc=$?
set -e
cat "$d/ensemble.out"
if [ "$rc" -eq 0 ] || ! grep -q "FAILED broken" "$d/ensemble.out" || ! grep -q "noSuchFoam" "$d/broken/log.vela"; then
    echo "   the broken case was not reported (exit $rc)"
    fail=1
fi
for c in "${CASES[@]}"; do
    same "$WORK/single/$c" "$d/$c" || { echo "   $c differs next to a broken case"; fail=1; }
done

if [ "$fail" -ne 0 ]; then
    echo "ensemble validation FAILED"
    exit 1
fi
echo "all vela ensemble gates passed"

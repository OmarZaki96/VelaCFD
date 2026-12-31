#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of heat-transfer settings that VelaCFD used to run
# differently from OpenFOAM v2412 without saying so, against stored
# OpenFOAM v2412 results. Found by the heat-transfer settings sweep.
#
# smrhFrozen (data/v2412ChtSettings/smrhFrozen.tar.gz): the
# snappyMultiRegionHeater tutorial (chtMultiRegionFoam, tight solvers) with
#  - `frozenFlow yes` in bottomAir's PIMPLE: the region solves only its
#    energy (OpenFOAM's solveFluid.H). VelaCFD ignored the switch and solved
#    the flow (bottomAir T 0.14 of its rise off, U 118% off after 50 steps);
#  - `nNonOrthogonalCorrectors 2` in the solids' PIMPLE: v2412's
#    chtMultiRegionFoam reads it but solves a solid's energy once per outer
#    corrector. VelaCFD looped (heater T 1.2e-4 of its rise off).
# 50 steps of 1 ms. T (relative to its largest change from 300 K), U and
# p_rgh of every region must agree within 1e-7 (they agree to 3e-8).
#
# shell (data/v2412ChtSettings/shell.tar.gz): hotRoomWithThermalShell
# (buoyantPimpleFoam with a compressible::thermalShell ceiling, fvDOM) with
# nOuterCorrectors 3 and div(phi,h) Gauss linearUpwind grad(h):
#  - v2412 evolves the shell at every update of the wall, so again in each
#    outer corrector; VelaCFD did it once per step;
#  - thermalShell is a fixedValue condition: its energy is a fixedEnergy
#    whose wall values follow the new shell temperature at once. VelaCFD
#    treated it as mixed, so the gradient of h in linearUpwind and TVD
#    schemes used the previous wall energy (T 9e-3 of its rise off).
# Three steps of 1 s; T (from 300 K), U, p_rgh, k, epsilon and the shell
# temperature must agree within 1e-7 (they agree to 2e-8).
#
# Must-fail controls: bottomAir without frozenFlow; the shell case with
# one outer corrector.
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results.
#
# Usage: tests/heatTransfer/v2412_cht_settings_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_cht_settings_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_cht_settings_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412ChtSettings"
FIELDS="$HERE/../solvers/compare_fields.py"
REGIONS="bottomAir topAir heater leftSolid rightSolid"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

fresh() {  # <dir> <case>
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar xzf "$DATA/$2.tar.gz" -C "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/ref-smrhFrozen"
    fresh "$c" smrhFrozen
    (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
    s="$WORK/ref-shell"
    fresh "$s" shell
    (cd "$s" && buoyantPimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    for r in $REGIONS; do
        mkdir -p "$DATA/ref/smrhFrozen/$r"
        for f in T U p_rgh; do
            [ -f "$c/0.05/$r/$f" ] && gzip -9nc "$c/0.05/$r/$f" > "$DATA/ref/smrhFrozen/$r/$f.gz"
        done
    done
    mkdir -p "$DATA/ref/shell/finite-area"
    for f in T U p_rgh k epsilon; do gzip -9nc "$s/3/$f" > "$DATA/ref/shell/$f.gz"; done
    gzip -9nc "$s/3/finite-area/Ts_ceilingShell" > "$DATA/ref/shell/finite-area/Ts_ceilingShell.gz"
    echo "reference written to $DATA/ref"
    exit 0
fi

rm -rf "${WORK:?}/ref"
for g in $(cd "$DATA/ref" && find . -name '*.gz'); do
    mkdir -p "$WORK/ref/$(dirname "$g")"
    gunzip -c "$DATA/ref/$g" > "$WORK/ref/${g%.gz}"
done

run() {
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compareFrozen() {
    local ok=0 r
    for r in $REGIONS; do
        echo "  $r:"
        if [ -f "$WORK/ref/smrhFrozen/$r/U" ]; then
            python3 "$FIELDS" "$1/0.05/$r" "$WORK/ref/smrhFrozen/$r" 1e-7 T@300 U p_rgh || ok=1
        else
            python3 "$FIELDS" "$1/0.05/$r" "$WORK/ref/smrhFrozen/$r" 1e-7 T@300 || ok=1
        fi
    done
    return $ok
}

compareShell() {
    local ok=0
    python3 "$FIELDS" "$1/3" "$WORK/ref/shell" 1e-7 T@300 U p_rgh k epsilon || ok=1
    python3 "$FIELDS" "$1/3/finite-area" "$WORK/ref/shell/finite-area" 1e-7 Ts_ceilingShell@300 || ok=1
    return $ok
}

fail=0
echo "== snappyMultiRegionHeater with a frozen-flow region and solid nNonOrthogonalCorrectors, against stored OpenFOAM v2412 results"
c="$WORK/smrhFrozen"
fresh "$c" smrhFrozen
run "$c"
compareFrozen "$c" || { echo "FAILED"; fail=1; }

echo "== hotRoomWithThermalShell, 3 outer correctors, linearUpwind energy, against stored OpenFOAM v2412 results"
s="$WORK/shell"
fresh "$s" shell
run "$s"
compareShell "$s" || { echo "FAILED"; fail=1; }

echo "== determinism"
same=1
d="$WORK/smrhFrozen-rerun"
fresh "$d" smrhFrozen
run "$d"
for r in $REGIONS; do cmp -s "$c/0.05/$r/T" "$d/0.05/$r/T" || same=0; done
e="$WORK/shell-rerun"
fresh "$e" shell
run "$e"
for f in T U p_rgh; do cmp -s "$s/3/$f" "$e/3/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated runs: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

echo "== must-fail controls"
ctl="$WORK/control-frozen"
fresh "$ctl" smrhFrozen
sed -i '/frozenFlow/d' "$ctl/system/bottomAir/fvSolution"
if ! run "$ctl"; then
    echo "must-fail control: the run failed"
    fail=1
elif compareFrozen "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (bottomAir without frozenFlow): fails as required"
fi
ctl="$WORK/control-shell"
fresh "$ctl" shell
sed -i 's/nOuterCorrectors 3;/nOuterCorrectors 1;/' "$ctl/system/fvSolution"
if ! run "$ctl"; then
    echo "must-fail control: the run failed"
    fail=1
elif compareShell "$ctl" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (shell case with one outer corrector): fails as required"
fi

if [ $fail = 0 ]; then
    echo "== v2412 heat-transfer settings validation: PASS"
else
    echo "== v2412 heat-transfer settings validation: FAIL"
    exit 1
fi

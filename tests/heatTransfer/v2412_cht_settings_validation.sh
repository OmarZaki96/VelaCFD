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
# solidRelax (smrhFrozen without frozenFlow, the solids' fvSolution with
# relaxationFactors { equations { h 0.7; } }): v2412's chtMultiRegionFoam
# relaxes a solid's energy equation before it marks the final outer
# corrector (solveSolid.H), so the solid takes the factor of h, never of
# hFinal, even with one outer corrector. VelaCFD took v1912's order (an
# unrelaxed final corrector): heater T 39% of its rise off after 50 steps.
# Same comparison as smrhFrozen, temperatures also passing within 1e-12 K
# (leftSolid and rightSolid barely warm up).
#
# Must-fail controls: bottomAir without frozenFlow; the shell case with
# one outer corrector; solidRelax with factor 1.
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

# solidRelax <dir> <factor>: the smrhFrozen case set up for stage solidRelax.
solidRelax() {
    fresh "$1" smrhFrozen
    sed -i '/frozenFlow/d' "$1/system/bottomAir/fvSolution"
    local r
    for r in heater leftSolid rightSolid; do
        printf '\nrelaxationFactors\n{\n    equations\n    {\n        h               %s;\n    }\n}\n' "$2" \
            >> "$1/system/$r/fvSolution"
    done
}

# Stage solidBwd: the solids with ddt backward (fluids Euler, flow solved).
solidBwd() {  # <dir>
    fresh "$1" smrhFrozen
    sed -i '/frozenFlow/d' "$1/system/bottomAir/fvSolution"
    local r
    for r in heater leftSolid rightSolid; do
        sed -i 's/default *Euler;/default         backward;/' "$1/system/$r/fvSchemes"
        grep -q "default         backward;" "$1/system/$r/fvSchemes"
    done
    sed -i 's/^writeInterval .*/writeInterval   25;/' "$1/system/controlDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ] && [ "${SOLID_BWD_ONLY:-}" = 1 ]; then
    b="$WORK/ref-solidBwd"
    solidBwd "$b"
    (cd "$b" && chtMultiRegionFoam > log.run 2>&1)
    br="$WORK/ref-solidBwdRestart"
    solidBwd "$br"
    rm -rf "${br:?}/0"
    cp -r "$b/0.025" "$br/"
    cp -r "$b/0" "$br/0"
    sed -i 's/^startFrom .*/startFrom       latestTime;/' "$br/system/controlDict"
    (cd "$br" && chtMultiRegionFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref/solidBwd" "${DATA:?}/ref/solidBwdRestart"
    for r in $REGIONS; do
        mkdir -p "$DATA/ref/solidBwd/$r" "$DATA/ref/solidBwdRestart/$r"
        for f in T U p_rgh rho; do
            [ -f "$b/0.05/$r/$f" ] && gzip -9nc "$b/0.05/$r/$f" > "$DATA/ref/solidBwd/$r/$f.gz"
            [ -f "$br/0.05/$r/$f" ] && gzip -9nc "$br/0.05/$r/$f" > "$DATA/ref/solidBwdRestart/$r/$f.gz"
        done
    done
    (cd "$b" && tar czf "$DATA/solidBwd0.025.tar.gz" 0.025)
    echo "reference written to $DATA/ref/solidBwd*"
    exit 0
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/ref-smrhFrozen"
    fresh "$c" smrhFrozen
    (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
    x="$WORK/ref-solidRelax"
    solidRelax "$x" 0.7
    (cd "$x" && chtMultiRegionFoam > log.run 2>&1)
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
    for r in $REGIONS; do
        mkdir -p "$DATA/ref/solidRelax/$r"
        for f in T U p_rgh; do
            [ -f "$x/0.05/$r/$f" ] && gzip -9nc "$x/0.05/$r/$f" > "$DATA/ref/solidRelax/$r/$f.gz"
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

compareFrozen() {  # <dir> [stage] [extra compare_fields options]
    local ok=0 r st=${2:-smrhFrozen}
    for r in $REGIONS; do
        echo "  $r:"
        if [ -f "$WORK/ref/$st/$r/rho" ]; then
            # chtMultiRegionFoam writes each fluid region's rho
            python3 "$FIELDS" ${3:-} "$1/0.05/$r" "$WORK/ref/$st/$r" 1e-7 T@300 U p_rgh rho || ok=1
        elif [ -f "$WORK/ref/$st/$r/U" ]; then
            python3 "$FIELDS" ${3:-} "$1/0.05/$r" "$WORK/ref/$st/$r" 1e-7 T@300 U p_rgh || ok=1
        else
            python3 "$FIELDS" ${3:-} "$1/0.05/$r" "$WORK/ref/$st/$r" 1e-7 T@300 || ok=1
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

echo "== snappyMultiRegionHeater with relaxed solid energy equations (h 0.7), against stored OpenFOAM v2412 results"
x="$WORK/solidRelax"
solidRelax "$x" 0.7
run "$x"
compareFrozen "$x" solidRelax "--abs 1e-12" || { echo "FAILED"; fail=1; }

echo "== hotRoomWithThermalShell, 3 outer correctors, linearUpwind energy, against stored OpenFOAM v2412 results"
s="$WORK/shell"
fresh "$s" shell
run "$s"
compareShell "$s" || { echo "FAILED"; fail=1; }

echo "== snappyMultiRegionHeater with backward solids, from 0 and restarted at 0.025, against stored OpenFOAM v2412 results"
sb="$WORK/solidBwd"
solidBwd "$sb"
if run "$sb"; then compareFrozen "$sb" solidBwd "--abs 1e-12" || { echo "FAILED"; fail=1; }; else echo "FAILED (run)"; fail=1; fi
sbRestart() {  # <dir>
    solidBwd "$1"
    tar xzf "$DATA/solidBwd0.025.tar.gz" -C "$1"
    sed -i 's/^startFrom .*/startFrom       latestTime;/' "$1/system/controlDict"
}
sr="$WORK/solidBwdRestart"
sbRestart "$sr"
if run "$sr"; then compareFrozen "$sr" solidBwdRestart "--abs 1e-12" || { echo "FAILED"; fail=1; }; else echo "FAILED (run)"; fail=1; fi
src="$WORK/solidBwdRestartControl"
sbRestart "$src"
for r in heater leftSolid rightSolid; do
    sed -i 's/default *backward;/default         Euler;/' "$src/system/$r/fvSchemes"
done
if run "$src"; then
    if compareFrozen "$src" solidBwdRestart "--abs 1e-12" > "$src/compare.log" 2>&1; then
        cat "$src/compare.log"; echo "must-fail control (Euler solids) PASSED: the comparison cannot see it"; fail=1
    else
        echo "  must-fail control (restart with Euler solids): fails as required"
    fi
else
    echo "must-fail control (Euler solids): the run failed"; fail=1
fi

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
ctl="$WORK/control-solidRelax"
solidRelax "$ctl" 1
if ! run "$ctl"; then
    echo "must-fail control: the run failed"
    fail=1
elif compareFrozen "$ctl" solidRelax "--abs 1e-12" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (solidRelax with factor 1): fails as required"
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

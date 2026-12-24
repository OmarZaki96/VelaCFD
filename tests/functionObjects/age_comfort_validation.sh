#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the age and comfort function objects of OpenFOAM v2412
# (heatTransfer/buoyantSimpleFoam/comfortHotRoom) and OpenFOAM 13
# (fluid/hotRoomComfort): the mean age of air (div(phi, age) == rho -
# laplacian(muEff, age), v2412 muEff = rho nut + mu, OpenFOAM 13 rho nuEff;
# inletOutlet / zeroInletOutlet patches, zeroGradient walls; nCorr solves
# until the initial residual is below the tolerance), and EN ISO 7730
# comfort (the clothing temperature fixed point, clamped in v2412 only;
# PMV, PPD, DR with its turbulence intensity of 2/3*k = 0; v2412's Top).
# The cases are the tutorials on a 12x16x16 mesh after two iterations of
# each OpenFOAM (tight linear solvers); the stored time 2 is run with
# -postProcess in both codes, so both see the same fields. The flow's
# start-up velocities (up to 300 m/s) leave the clothing temperature
# iteration unconverged after its 100 iterations: a sharp test of the
# arithmetic order. OpenFOAM v1912, which CI installs, has neither object,
# so the v2412 and OpenFOAM 13 results are stored (ref/, 17 digits).
#
# Each version twice: from age 0, and with <time>/age present (OpenFOAM
# reads it as the initial values: READ_IF_PRESENT, which is what a run
# writing at every execution sees); the first age solve's initial residual
# must match OpenFOAM's to 1e-9.
# Checks: age within 1e-9 of its largest value (cells, and the inlet and
# outlet patch values), PMV, PPD, DR and Top within 1e-10.
# Must-fail controls: clothing 0.6 (PMV), diffusion off (age).
# Determinism: a second run writes identical bytes.
#
# Usage: tests/functionObjects/age_comfort_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "age_comfort_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: age_comfort_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/ageComfort"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/compare_patch_values.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir version [init]: the stored case (and <time>/age for init)
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/$2/case" "$1"
    if [ "${3:-}" = init ]; then mv "$1/age.initial.gz" "$1/2/age.gz"; else rm -f "$1/age.initial.gz"; fi
    find "$1" -name '*.gz' -exec gunzip {} +
}

# refdir version kind: the stored results
refdir() {
    local r="$WORK/ref_$1_$2" f
    rm -rf "${r:?}"
    mkdir -p "$r"
    for f in "$DATA/$1/ref/$2"/*.gz; do gunzip -c "$f" > "$r/$(basename "$f" .gz)"; done
    echo "$r"
}

run() {
    (cd "$1" && "$VELA" -postProcess -time 2 -strict > log.vela 2>&1) || { tail -20 "$1/log.vela"; return 1; }
}

# The initial residual of the first age solve in a log.
residual() { sed -n 's/.*Solving for age, Initial residual = \([^,]*\),.*/\1/p' "$1" | head -1; }

fail=0
for v in v2412 of13; do
    comfort="PMV PPD DR"
    [ $v = v2412 ] && comfort="$comfort Top@293"
    for k in fresh init; do
        echo "== $v, age from $([ $k = init ] && echo "<time>/age" || echo 0)"
        c="$WORK/${v}_$k"
        fresh "$c" $v $k
        run "$c"
        r=$(refdir $v $k)
        ok=0
        python3 "$FIELDS" "$c/2" "$r" 1e-9 age || ok=1
        python3 "$PATCHES" "$c/2" "$r" 1e-9 age inlet outlet || ok=1
        if [ $k = fresh ]; then python3 "$FIELDS" "$c/2" "$r" 1e-10 $comfort || ok=1; fi
        got=$(residual "$c/log.vela")
        want=$(cat "$DATA/$v/ref/$k/ageInitialResidual")
        python3 -c "import sys; a,b=float(sys.argv[1]),float(sys.argv[2]); sys.exit(0 if abs(a-b)<=1e-9*abs(b) else 1)" \
            "$got" "$want" || { echo "  first age initial residual $got, OpenFOAM $want"; ok=1; }
        [ $ok = 0 ] && echo "  ok" || { echo "  FAILED"; fail=1; }
    done

    echo "== $v determinism"
    c2="$WORK/${v}_again"
    fresh "$c2" $v
    run "$c2"
    for f in age PMV PPD DR; do
        cmp -s "$WORK/${v}_fresh/2/$f" "$c2/2/$f" || { echo "  $f differs between two runs"; fail=1; }
    done

    echo "== $v must-fail controls"
    r=$(refdir $v fresh)
    c3="$WORK/${v}_control"
    fresh "$c3" $v
    sed -i -e 's/clothing *0\.5;/clothing        0.6;/' -e 's/diffusion *on;/diffusion       off;/' "$c3"/system/*
    grep -rq "clothing *0.6" "$c3/system" && grep -rq "diffusion *off" "$c3/system" || { echo "  control edit failed"; exit 1; }
    run "$c3"
    if python3 "$FIELDS" "$c3/2" "$r" 1e-10 PMV > /dev/null; then echo "  clothing 0.6 PASSED (should fail)"; fail=1; else echo "  clothing 0.6 FAILED as expected"; fi
    if python3 "$FIELDS" "$c3/2" "$r" 1e-9 age > /dev/null; then echo "  diffusion off PASSED (should fail)"; fail=1; else echo "  diffusion off FAILED as expected"; fi
done

if [ $fail = 0 ]; then echo "== age and comfort validation: PASS"; else echo "== age and comfort validation: FAIL"; exit 1; fi

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 rules found by the OpenFOAM 13 tutorial
# sweep (tutorials that ran but did not match), against stored OpenFOAM 13
# results of the tutorial cases with tight linear solvers:
#   planarCouette     incompressibleFluid, backward ddt with 2 outer
#                     correctors: OpenFOAM 13's backwardDdtScheme is Euler
#                     only for a field's first ddt of the run (the first
#                     evaluation creates the old-old level), so later outer
#                     iterations and ddtCorr of step 1 are already backward;
#   hotRoomSteady     steady buoyant fluid (hotRoomBoussinesqSteady): the
#                     PIMPLE loop, alphat predicted at iteration start,
#                     relaxed netForce driving U, Jayatilleke walls without
#                     heat flux, p_rgh patches keeping their assigned values;
#   coolingCylinder2D CHT: the fluid region predicts alphat with rho after
#                     the prePredictor continuity solve (upwind turbulence
#                     schemes: limitedLinear ties on the uniform initial
#                     fields give round-off differences, not rules);
#   ductSecondaryFlow LRR Reynolds-stress model: OpenFOAM 13's couplingFactor
#                     defaults to 1 (v1912: 0), epsilon bounded by
#                     Cmu k^2/(nutMaxCoeff nu), area-weighted wall-function
#                     cell values (R itself is left out: its shear
#                     components differ by 4e-5 next to the symmetry planes);
#   angledDuctLegacy  the legacy porousSimpleFoam tutorial on a coarse
#                     angledDuct mesh (504 cells): an OpenFOAM 13 legacy
#                     solver (no application/solver entry, momentumTransport)
#                     uses OpenFOAM 13's kEpsilon and wall functions.
# Must-fail controls: planarCouette nu x1.01, hotRoomSteady p_rgh field
# relaxation 0.7 -> 0.75 in Vela only (catches an unrelaxed netForce),
# coolingCylinder2D fluid Prt 0.85 -> 0.9, ductSecondaryFlow couplingFactor
# 0, angledDuctLegacy inlet turbulence intensity 0.05 -> 0.0505.
#
# Usage: tests/io/of13_tutorial_gaps_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_tutorial_gaps_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_tutorial_gaps_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of13TutorialGaps"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_GAPS_TOL:-1e-8}
CASES=${VELA_OF13_GAPS_CASES:-planarCouette hotRoomSteady coolingCylinder2D ductSecondaryFlow angledDuctLegacy}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

refFields() {
    (cd "$DATA/$1/ref" && find . -name '*.gz' | sed 's|^\./||; s|\.gz$||' | sort)
}

# unpack <case> <dir>
unpack() {
    rm -rf "$2"; mkdir -p "$2"
    (cd "$DATA/$1/input" && find . -name '*.gz' | sed 's|^\./||') | while read -r f; do
        mkdir -p "$2/$(dirname "$f")"
        gunzip -c "$DATA/$1/input/$f" > "$2/${f%.gz}"
    done
}

control() {  # case dir: the must-fail change
    case $1 in
        planarCouette) sed -i 's/^nu  *1\.5e-05;/nu 1.515e-05;/' "$2/constant/physicalProperties" ;;
        hotRoomSteady) sed -i 's/^\( *p_rgh  *\)0\.7;/\10.75;/' "$2/system/fvSolution" ;;
        coolingCylinder2D)
            if grep -q Prt "$2/constant/fluid/thermophysicalTransport" 2>/dev/null; then
                sed -i 's/Prt  *0\.85;/Prt 0.9;/' "$2/constant/fluid/thermophysicalTransport"
            else
                printf 'FoamFile { version 2.0; format ascii; class dictionary; object thermophysicalTransport; }\nRAS { model eddyDiffusivity; Prt 0.9; }\n' \
                    > "$2/constant/fluid/thermophysicalTransport"
            fi ;;
        # (In LRRCoeffs OpenFOAM 13 ignores it: the base class reads RASCoeffs or RAS.)
        ductSecondaryFlow)
            sed -i 's/^\( *RASModel  *LRR;\)/\1\n    couplingFactor 0;/' "$2/constant/momentumTransport" ;;
        angledDuctLegacy) sed -i 's/intensity  *0\.05;/intensity 0.0505;/' "$2/0/k" ;;
    esac
}

# compare <case> <dir>: 0 when every stored field matches
compare() {
    local t ok=0 r
    t=$(cat "$DATA/$1/endTime")
    r="$WORK/ref-$1"; rm -rf "$r"
    for f in $(refFields "$1"); do
        mkdir -p "$r/$(dirname "$f")"
        gunzip -c "$DATA/$1/ref/$f.gz" > "$r/$f"
    done
    for f in $(refFields "$1"); do
        local sub=${f%/*} name=${f##*/}
        [ "$sub" = "$f" ] && sub=.
        python3 "$FIELDS" "$2/$t/$sub" "$r/$sub" "$TOL" "$name" || ok=1
    done
    return $ok
}

solverArgs() { [ "$1" = angledDuctLegacy ] && echo "-solver porousSimpleFoam"; true; }

run() {  # case dir
    # shellcheck disable=SC2046
    (cd "$2" && VELA_SOLVER_SELECTION=exact "$BUILD/vela" -case . $(solverArgs "${1%-control}") > log.vela 2>&1) ||
        { echo "FAIL: $1 did not run"; tail -20 "$2/log.vela"; return 1; }
}

status=0
for k in $CASES; do
    echo "== $k"
    unpack "$k" "$WORK/$k"
    run "$k" "$WORK/$k" || { status=1; continue; }
    if compare "$k" "$WORK/$k"; then echo "PASS: $k"; else echo "FAIL: $k"; status=1; fi
    unpack "$k" "$WORK/$k-control"
    control "$k" "$WORK/$k-control"
    run "$k-control" "$WORK/$k-control" || { status=1; continue; }
    if compare "$k" "$WORK/$k-control" > "$WORK/$k-control.cmp" 2>&1; then
        echo "FAIL: $k control matched the reference (gate cannot detect a change)"
        status=1
    else
        echo "PASS: $k control differs"
    fi
done
exit $status

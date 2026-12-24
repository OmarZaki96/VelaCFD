#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's setAlphaField (its implicit functions, cutCellIso and
# cutFaceIso volume and area fractions, every boundary face's area
# fraction, `invert`, its log) against the files and logs v2412 wrote for
# the same synthetic case (stored gzipped in
# tests/utilities/data/setAlphaField2412; CI has no v2412). The case is
# make_decompose_par2412_cases.py's "cyclic" (graded blocks, cyclics),
# meshed by `vela blockMesh`, with an alpha.water field on fixedValue,
# inletOutlet, calculated, zeroGradient and cyclic patches. One step per
# function: sphere, cylinder (direction not unit, scale 2), plane
# (invert), sin (phase), ellipsoid (v2412's type name
# ellipsoidImplicitFunction), paraboloid, and composedFunction in
# each mode (subtract, add, intersect, minDist).
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical to the last bit. Must-fail control:
# the case with one vertex of "cyclic" moved by 0.01 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/set_alpha_field2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "set_alpha_field2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: set_alpha_field2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/setAlphaField2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

SET=("$BUILD/vela" setAlphaField)
[ "${MAKE_REFERENCE:-}" = 1 ] && SET=(setAlphaField)

STEPS="sphere cylinder plane sin ellipsoid paraboloid subtract add intersect minDist"

functionOf() {  # step -> the dictionary's function entries
    case $1 in
        sphere) echo 'type sphere; origin (1.2 0.7 0.3); radius 0.5;' ;;
        cylinder) echo 'type cylinder; origin (2 0.5 0); direction (0 0 2); radius 0.45; scale 2;' ;;
        plane) echo 'type plane; origin (0 0.6 0); normal (0.2 -1 0.1); invert true;' ;;
        sin) echo 'type sin; origin (0 0.7 0); direction (1 0 0); up (0 1 0); period 1.3; amplitude 0.15; phase 0.4;' ;;
        ellipsoid) echo 'type ellipsoidImplicitFunction; semiAxis (1.2 0.5 0.4);' ;;
        paraboloid) echo 'type paraboloid; coeffs (0.1 0.05 0.2);' ;;
        subtract | add | intersect | minDist)
            echo "type composedFunction; mode $1; composedFunction {"
            echo '  plane { type plane; origin (0 1.1 0); normal (0 -1 0); }'
            echo '  hole { type cylinder; radius 0.3; origin (1.7 0.8 0); direction (0 0 1); scale -1; }'
            echo '  ball { type sphere; origin (0.6 0.4 0.3); radius 0.35; }'
            echo '}' ;;
    esac
}

prepare() {  # generated cases dir, copy, step -> meshed copy
    local c=$2
    rm -rf "$c" && cp -r "$1/cyclic" "$c"
    rm -rf "$c/0/finite-area" "$c/system/finite-area" "$c/args" "$c/faMesh" "$c/post.py" "$c/0/T" "$c/0/U" "$c/0/p"
    # (v2412 reads system/fvSchemes in full.)
    cat >> "$c/system/fvSchemes" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/0/alpha.water" << 'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object alpha.water; }
dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
    left { type cyclic; }
    right { type cyclic; }
    bottom { type fixedValue; value uniform 0; }
    top { type inletOutlet; inletValue uniform 0; value uniform 0; }
    front { type calculated; value uniform 0; }
    back { type zeroGradient; }
}
EOF
    {
        echo 'FoamFile { version 2.0; format ascii; class dictionary; object setAlphaFieldDict; }'
        echo 'field alpha.water;'
        functionOf "$3"
    } > "$c/system/setAlphaFieldDict"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    rm -f "$c"/log.*
}

logBody() {  # log -> the log from "Create time" on
    sed -n '/^Create time/,$p' "$1"
}

run() {  # generated cases dir, out dir
    local g=$1 o=$2 s c
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c" "$s"
        (cd "$c" && "${SET[@]}" > log.setAlphaField 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.setAlphaField" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v setAlphaField > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out"
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for s in $STEPS; do
        gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"
        gzip -9n -c "$WORK/out/$s.log" > "$REF/$s.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s x
    for s in $STEPS; do
        for x in "$s" "$s.log"; do
            if [ -f "$1/$x" ] && cmp -s <(gunzip -c "$REF/$x.gz") "$1/$x"; then
                echo "  $x identical"
            else
                echo "  $x differs from v2412's"; r=1
            fi
        done
    done
    return $r
}

fail=0
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.setAlphaField; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== setAlphaField2412 validation: PASS"; else echo "== setAlphaField2412 validation: FAIL"; exit 1; fi

#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's stitchMesh (the sliding interface's <merge>Side0Zone and
# Side1Zone, and meshPhi, meshModifiers and uniform/time in v2412's layout)
# against the files and logs v2412 wrote for the same synthetic cases
# (stored gzipped in tests/utilities/data/stitchMesh2412; CI has no v2412):
# two blocks side by side meshed by `vela blockMesh`, block A's face x = 1
# the patch "left" and block B's the patch "right", with a nonuniform T:
#   perfect   coincident faces, -perfect, into the next time
#   integral  non-matching faces over the same area, -integral -overwrite
#   partial   B shifted and graded (partial overlap), -partial
#   binary    the partial case in binary writeFormat
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: block B's first
# vertex moved by 0.01 must FAIL. MAKE_REFERENCE=1 with v2412 sourced
# rewrites the reference.
#
# Usage: tests/utilities/stitch_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "stitch_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: stitch_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/stitchMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

STITCH=("$BUILD/vela" stitchMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && STITCH=(stitchMesh)

STEPS="perfect integral partial binary"

geometryOf() {  # step -> ny1 nz1 ny2 nz2 yb0 yb1 zb0 zb1 gradingY
    case $1 in
        perfect) echo 3 2 3 2 0 1 0 0.2 1 ;;
        integral) echo 3 2 5 3 0 1 0 0.2 1 ;;
        partial | binary) echo 3 2 4 2 -0.2 0.6 0.05 0.15 2 ;;
    esac
}

argsOf() {  # step -> stitchMesh options
    case $1 in
        perfect) echo "-perfect left right" ;;
        integral) echo "-integral left right -overwrite" ;;
        *) echo "-partial left right" ;;
    esac
}

prepare() {  # generated cases dir, copy, step, x of block B's first vertex
    local c=$2
    # shellcheck disable=SC2046
    set -- "$1" "$2" "$3" "$4" $(geometryOf "$3")
    rm -rf "$c" && mkdir -p "$c/system" "$c/0"
    cp "$1/cyclic/system/controlDict" "$1/cyclic/system/fvSolution" "$1/cyclic/system/fvSchemes" "$c/system/"
    # (v2412 reads system/fvSchemes in full.)
    cat >> "$c/system/fvSchemes" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    [ "$3" = binary ] && sed -i 's/^writeFormat .*/writeFormat     binary;/' "$c/system/controlDict"
    cat > "$c/system/blockMeshDict" << EOF
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.2) (1 0 0.2) (1 1 0.2) (0 1 0.2)
 ($4 $9 ${11}) (2 $9 ${11}) (2 ${10} ${11}) (1 ${10} ${11}) (1 $9 ${12}) (2 $9 ${12}) (2 ${10} ${12}) (1 ${10} ${12}));
blocks (hex (0 1 2 3 4 5 6 7) (3 $5 $6) simpleGrading (1 1 1)
        hex (8 9 10 11 12 13 14 15) (4 $7 $8) simpleGrading (1 ${13} 1));
boundary (
 walls { type wall; faces ((0 4 7 3) (9 10 14 13) (0 1 5 4) (3 7 6 2) (8 9 13 12) (11 15 14 10)
                          (0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }
 left { type patch; faces ((1 2 6 5)); }
 right { type patch; faces ((8 12 15 11)); }
);
EOF
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    rm -f "$c"/log.*
    python3 - "$c" << 'EOF'
import math, re, sys
d = sys.argv[1]
nc = int(re.search(r'nCells:\s*(\d+)', open(d + '/constant/polyMesh/owner').read()).group(1))
h = lambda c, n: 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' % (c, n)
open(d + '/0/T', 'w').write(h('volScalarField', 'T') + 'dimensions [0 0 0 1 0 0 0];\n'
    'internalField nonuniform List<scalar> %d(%s);\nboundaryField\n{\n'
    ' walls { type fixedValue; value uniform 310; }\n left { type zeroGradient; }\n'
    ' right { type fixedValue; value uniform 300; }\n}\n' % (
        nc, ' '.join('%.6g' % (300 + math.sin(i)) for i in range(nc))))
open(d + '/0/U', 'w').write(h('volVectorField', 'U') + 'dimensions [0 1 -1 0 0 0 0];\n'
    'internalField uniform (1 0 0);\nboundaryField\n{\n walls { type noSlip; }\n'
    ' left { type calculated; value uniform (1 0 0); }\n right { type zeroGradient; }\n}\n')
EOF
}

logBody() {  # log -> the log from "Create time" on, the case path masked
    sed -n '/^Create time/,$p' "$1" | sed "s|$2|CASE|g"
}

run() {  # generated cases dir, out dir, x of block B's first vertex
    local g=$1 o=$2 s c
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c" "$s" "$3"
        # shellcheck disable=SC2046
        (cd "$c" && "${STITCH[@]}" $(argsOf "$s") > log.stitchMesh 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.stitchMesh" "$c" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v stitchMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out" 1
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
run "$WORK/cases" "$WORK/out" 1 || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.stitchMesh; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (block B's first vertex moved by 0.01)"
run "$WORK/cases" "$WORK/out-control" 1.01 > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== stitchMesh2412 validation: PASS"; else echo "== stitchMesh2412 validation: FAIL"; exit 1; fi

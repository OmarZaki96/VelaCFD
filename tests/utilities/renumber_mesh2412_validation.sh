#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's renumberMesh (its log: mesh size, "Before/After
# renumbering" without " :", "Using renumber-method: CuthillMcKee
# [default]", "Reading fields" with the field names per class, "Reading
# hexRef8 data", the timings; v2412's Cuthill-McKee, which queues the
# neighbours by ascending degree; hexRef8 files rewritten in v2412 form;
# the v2412 written forms of the patch types it constructs) against the
# files and logs v2412 wrote for the same synthetic cases (stored gzipped
# in tests/utilities/data/renumberMesh2412; CI has no v2412). Cases from
# make_decompose_par2412_cases.py, meshed by `vela blockMesh` and given
# synthetic hexRef8 data (add_hex_levels.py):
#   overwrite  "cyclic", -overwrite (fields, cyclics, a cellZone, hexRef8)
#   newTime    "cyclic", written to the next time
#   region     "region", -region fluid -overwrite
#   noFields   "zones" (binary), -overwrite -no-fields
#   parallel   "zones" decomposed in 2 (simple, y), mpirun -np 2
#              renumberMesh -overwrite -parallel (sizes summed, band max,
#              processor fields and addressing in v2412 form)
#   parallelNoValue  "cyclic" the same way, p's processor patches without a
#              value (processorFvPatchField takes the patch internal field)
#   random     "cyclic", -overwrite -renumber-method random (v2412's one
#              Fisher-Yates pass with Random(0))
#   lumpedPoint  "zones" with a pointDisplacement whose walls are
#              lumpedPointDisplacement (libs lumpedPointMotion), decomposed
#              in 2 and renumbered with -parallel: v2412's written form
#              (controllers, dataWritten on the owner patch only) and the
#              externalFileCoupler lines of the lumpedPointMovement it makes
#
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on (the timing values masked) must be identical.
# Must-fail control: the cases with one vertex of "cyclic" moved by 0.01
# must FAIL. MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/renumber_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "renumber_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: renumber_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/renumberMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

RENUMBER=("$BUILD/vela" renumberMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && RENUMBER=(renumberMesh)

STEPS="overwrite newTime region noFields parallel parallelNoValue random lumpedPoint"
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

prepare() {  # generated cases dir, case name, copy -> meshed copy
    local c=$3
    rm -rf "$c" && cp -r "$1/$2" "$c"
    rm -rf "$c/0/finite-area" "$c/system/finite-area"
    # (renumberMesh v2412 reads system/fvSchemes in full.)
    for f in $(find "$c/system" -name fvSchemes); do
        cat >> "$f" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    done
    local blockArgs=() pm=constant/polyMesh
    if [ -f "$c/blockArgs" ]; then
        read -r -a blockArgs < "$c/blockArgs"
        pm=constant/${blockArgs[1]}/polyMesh
    fi
    (cd "$c" && "$BUILD/vela" blockMesh "${blockArgs[@]}" > log.blockMesh 2>&1 &&
        { [ ! -f post.py ] || python3 post.py; })
    # hexRef8 data (ASCII meshes only).
    grep -q "format *ascii" "$c/$pm/owner" && python3 "$HERE/add_hex_levels.py" "$c/$pm"
    rm -f "$c/args" "$c/blockArgs" "$c/faMesh" "$c/post.py"
}

logBody() {  # log -> the log from "Create time" on, timings masked
    sed -n '/^Create time/,$p' "$1" | sed -E \
        -e '/^    (read mesh|read fields|decompose|cell-cells|renumber|write) *: /s/: .*/: T/' \
        -e 's/^TotalTime = .*/TotalTime = T/' -e 's/^ExecutionTime = .*/ExecutionTime = T/'
}

run() {  # generated cases dir, out dir
    local g=$1 o=$2 s c
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        case $s in
            overwrite) prepare "$g" cyclic "$c"; args=(-overwrite) ;;
            newTime) prepare "$g" cyclic "$c"; args=() ;;
            random) prepare "$g" cyclic "$c"; args=(-overwrite -renumber-method random) ;;
            region) prepare "$g" region "$c"; args=(-region fluid -overwrite) ;;
            noFields) prepare "$g" zones "$c"; args=(-overwrite -no-fields) ;;
            parallel)
                # (2 processors split in y: the cyclics stay whole.)
                prepare "$g" zones "$c"
                sed -i -e 's/^method .*/method simple;/' -e 's/n *(3 1 1);/n (1 2 1);/' -e \
                    's/^numberOfSubdomains .*/numberOfSubdomains 2;/' "$c/system/decomposeParDict"
                (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 && rm -rf 0) || return 1
                args=(-overwrite -parallel)
                ;;
            parallelNoValue)
                # ("cyclic", ASCII, split in y; p's processor patches without
                # a value, as v2412's setConstraintTypes gives them.)
                prepare "$g" cyclic "$c"
                printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
                    'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (1 2 1); }' > "$c/system/decomposeParDict"
                (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 && rm -rf 0) || return 1
                python3 - "$c"/processor*/0/p << 'EOF'
import re, sys
for f in sys.argv[1:]:
    t = open(f).read()
    t = re.sub(r'(procBoundary\w+\s*\{\s*type\s+processor;)[^}]*\}', r'\1\n    }', t)
    open(f, 'w').write(t)
EOF
                args=(-overwrite -parallel)
                ;;
            lumpedPoint)
                prepare "$g" zones "$c"
                sed -i -e 's/^method .*/method simple;/' -e 's/n *(3 1 1);/n (1 2 1);/' -e \
                    's/^numberOfSubdomains .*/numberOfSubdomains 2;/' "$c/system/decomposeParDict"
                sed -i 's/^application.*/&\nlibs (lumpedPointMotion);/' "$c/system/controlDict"
                cat > "$c/0/pointDisplacement" << 'EOF'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    left { type cyclic; }
    right { type cyclic; }
    bottom { type lumpedPointDisplacement; value uniform (0 0 0); controllers (lower upper); dataWritten (0.25 3); }
    top { type lumpedPointDisplacement; value uniform (0 0 0); controllers (upper); }
    front { type fixedValue; value uniform (0 0 0); }
    back { type zeroGradient; }
}
EOF
                cat > "$c/system/lumpedPointMovement" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object lumpedPointMovement; }
points ((0 0 0) (0 0.5 0) (0 1 0));
controllers
{
    lower { pointLabels (0 1); }
    upper { pointLabels (1 2); }
}
axis (0 1 0);
origin (0 0 0);
communication
{
    commsDir "comms";
    inputName positions.in;
    outputName forces.out;
    inputFormat dictionary;
    outputFormat dictionary;
}
EOF
                (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 && rm -rf 0) || return 1
                args=(-overwrite -parallel)
                ;;
        esac
        if [ "${s#parallel}" != "$s" ] || [ "$s" = lumpedPoint ]; then
            (cd "$c" && $MPIRUN -np 2 "${RENUMBER[@]}" "${args[@]}" > log.renumberMesh 2>&1) || return 1
        else
            (cd "$c" && "${RENUMBER[@]}" "${args[@]}" > log.renumberMesh 2>&1) || return 1
        fi
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.renumberMesh" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v renumberMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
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
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.renumberMesh; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== renumberMesh2412 validation: PASS"; else echo "== renumberMesh2412 validation: FAIL"; exit 1; fi

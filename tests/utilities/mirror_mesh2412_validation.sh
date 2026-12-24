#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's mirrorMesh (its log names the dictionary file given
# with -dict) against the files and logs v2412 wrote for the same synthetic
# case (stored gzipped in tests/utilities/data/mirrorMesh2412; CI has no
# v2412). The case is make_decompose_par2412_cases.py's "cyclic" (cyclics
# made walls and patches), meshed by `vela blockMesh`, mirrored about its
# patch "right" (x = 3.4):
#   named    -dict system/mirrorMeshDict.X -overwrite
#   plain    system/mirrorMeshDict, binary writeFormat
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: the case with one
# vertex of "cyclic" moved by 0.01 must FAIL. MAKE_REFERENCE=1 with v2412
# sourced rewrites the reference.
#
# Usage: tests/utilities/mirror_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "mirror_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: mirror_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/mirrorMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

MIRROR=("$BUILD/vela" mirrorMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && MIRROR=(mirrorMesh)

STEPS="named plain"

dictText() {  # -> mirrorMeshDict
    cat << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object mirrorMeshDict; }
planeType pointAndNormal;
pointAndNormalDict { point (3.4 0 0); normal (1 0 0); }
planeTolerance 1e-3;
EOF
}

prepare() {  # generated cases dir, copy, step -> meshed copy
    local c=$2
    rm -rf "$c" && cp -r "$1/cyclic" "$c"
    rm -rf "$c/0/finite-area" "$c/system/finite-area" "$c/args" "$c/faMesh" "$c/post.py"
    sed -i 's/type cyclic;/type wall;/; s/neighbourPatch [a-z]*;//' "$c/system/blockMeshDict"
    for f in "$c"/0/*; do
        [ -f "$f" ] && sed -i 's|^    left .*|    left { type zeroGradient; }|; s|^    right .*|    right { type zeroGradient; }|; s|^    back .*|    back { type zeroGradient; }|' "$f"
    done
    # (v2412 reads system/fvSchemes in full.)
    cat >> "$c/system/fvSchemes" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    sed -i 's/^\( *right {\) type wall;/\1 type patch;/' "$c/system/blockMeshDict"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    rm -f "$c"/log.*
    case $3 in
        named) dictText > "$c/system/mirrorMeshDict.X" ;;
        plain) dictText > "$c/system/mirrorMeshDict"
               sed -i 's/^writeFormat .*/writeFormat     binary;/' "$c/system/controlDict" ;;
    esac
}

argsOf() {  # step -> mirrorMesh options
    case $1 in
        named) echo "-dict system/mirrorMeshDict.X -overwrite" ;;
        *) echo "" ;;
    esac
}

logBody() {  # log -> the log from "Create time" on, the case path masked
    sed -n '/^Create time/,$p' "$1" | sed "s|$2|CASE|g"
}

run() {  # generated cases dir, out dir
    local g=$1 o=$2 s c
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c" "$s"
        # shellcheck disable=SC2046
        (cd "$c" && "${MIRROR[@]}" $(argsOf "$s") > log.mirrorMesh 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.mirrorMesh" "$c" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v mirrorMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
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
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.mirrorMesh; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== mirrorMesh2412 validation: PASS"; else echo "== mirrorMesh2412 validation: FAIL"; exit 1; fi

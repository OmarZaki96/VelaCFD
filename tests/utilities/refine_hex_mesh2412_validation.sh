#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's refineHexMesh (cellLevel/pointLevel as v2412
# labelIOLists, level0Edge, the pointBoundaryMesh debug block and the
# "Create time" header) against the files and logs v2412 wrote for the same
# synthetic case (stored gzipped in tests/utilities/data/refineHexMesh2412;
# CI has no v2412). The case is make_decompose_par2412_cases.py's "cyclic"
# (cyclics made walls, its two cellZones kept), meshed by `vela blockMesh`,
# cellSets from `vela topoSet`:
#   set        a box of cells, -overwrite, DebugSwitches pointBoundaryMesh 1
#   few        the cells of a small box, written into the next time
#   binary     the box again, binary writeFormat, -overwrite
#   fields     "few" with T and U in the start time (made nonuniform by
#              `vela setFields`, an empty wall patch, inletOutlet/noSlip/
#              slip/fixedValue walls), mapped into the next time
#   fieldsbin  the box with those fields, binary, -overwrite (split faces
#              of the nonuniform front patch copy their parent's values)
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: the case with one
# vertex of "cyclic" moved by 0.01 must FAIL. MAKE_REFERENCE=1 with v2412
# sourced rewrites the reference.
#
# Usage: tests/utilities/refine_hex_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "refine_hex_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: refine_hex_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/refineHexMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

REFINE=("$BUILD/vela" refineHexMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && REFINE=(refineHexMesh)

STEPS="set few binary fields fieldsbin"

prepare() {  # generated cases dir, copy, step -> meshed copy with sets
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
    cat > "$c/system/topoSetDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name cBox; type cellSet; action new; source boxToCell; box (0.5 0.2 -1) (2.2 1.1 0.35); }
    { name cFew; type cellSet; action new; source boxToCell; box (3.2 0 0) (3.4 0.3 0.2); }
);
EOF
    case $3 in
        fields*)
            # An unused (empty) wall patch, and T and U made nonuniform by
            # `vela setFields` (cells and part of the bottom wall).
            sed -i 's|^    back { type patch;|    unused { type wall; faces (); }\n    back { type patch;|' "$c/system/blockMeshDict"
            rm -f "$c/0/p"
            sed -i 's|^    back .*|    back { type zeroGradient; }\n    unused { type fixedValue; value uniform 5; }|; s|^    front .*|    front { type fixedValue; value uniform 300; }|' "$c/0/T"
            cat > "$c/0/U" << 'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    left { type zeroGradient; }
    right { type zeroGradient; }
    bottom { type noSlip; }
    top { type inletOutlet; inletValue uniform (0 0 0); value uniform (1 0 0); }
    front { type fixedValue; value uniform (1 0 0); }
    back { type zeroGradient; }
    unused { type slip; }
}
EOF
            cat > "$c/system/setFieldsDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( volScalarFieldValue T 300 volVectorFieldValue U (1 0 0) );
regions
(
    boxToCell { box (0 0 -1) (1.5 0.8 0.3); fieldValues ( volScalarFieldValue T 350 volVectorFieldValue U (0 0.5 0) ); }
    boxToFace { box (0 -1 -1) (1.2 1 1); fieldValues ( volScalarFieldValue T 320 volVectorFieldValue U (2 0 0) ); }
);
EOF
            ;;
    esac
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    case $3 in
        fields*) (cd "$c" && "$BUILD/vela" setFields > log.setFields 2>&1) ;;
        *) rm -f "$c"/0/* ;;
    esac
    rm -f "$c"/log.*
    case $3 in
        set) printf 'DebugSwitches { pointBoundaryMesh 1; }\n' >> "$c/system/controlDict" ;;
        binary | fieldsbin) sed -i 's/^writeFormat .*/writeFormat     binary;/' "$c/system/controlDict" ;;
    esac
}

argsOf() {  # step -> refineHexMesh arguments
    case $1 in
        few | fields) echo "cFew" ;;
        *) echo "cBox -overwrite" ;;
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
        (cd "$c" && "${REFINE[@]}" $(argsOf "$s") > log.refineHexMesh 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.refineHexMesh" "$c" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v refineHexMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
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
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.refineHexMesh; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== refineHexMesh2412 validation: PASS"; else echo "== refineHexMesh2412 validation: FAIL"; exit 1; fi

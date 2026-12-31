#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's refineMesh (cellMap and the refinedCells set written as
# v2412's labelIOLists: a blank line before the size, a short list ending
# at its bracket) against the files and logs v2412 wrote for the same
# synthetic case (stored gzipped in tests/utilities/data/refineMesh2412;
# CI has no v2412). The case is make_decompose_par2412_cases.py's "cyclic"
# (cyclics made walls), meshed by `vela blockMesh`, cellSets from
# `vela topoSet`:
#   set      a refineMeshDict on a cellSet, all directions, -overwrite
#   few      one cell split in one direction (short lists), -overwrite
#   binary   the whole mesh, binary writeFormat, into the next time
#   vertex   a sheared block cut geometrically (geometricCut true,
#            useHexTopology false) along tan1 and tan2: loops through
#            vertices, loops v2412 drops as bad cuts ("Found loop on cell
#            N that resulted in an unexpected bad cut.") and cuts again in
#            further iterations, refinedCells in v2412's hash order
#   skew     the same block sheared further, along tan1 only
#   wedge    an axisymmetric wedge (5 degrees, an annulus section; wedge
#            patches front and back) cut geometrically along tan1 = x
#            (as the nozzleFlow2D tutorial): wedge patches are ordinary
#            boundary patches to the cell cutter
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: the case with one
# vertex of "cyclic" moved by 0.01 (the wedge 0.01 longer radially, and the
# sheared blocks sheared 0.01 more) must FAIL. MAKE_REFERENCE=1 with v2412
# sourced rewrites the reference.
#
# Usage: tests/utilities/refine_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "refine_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: refine_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/refineMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

REFINE=("$BUILD/vela" refineMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && REFINE=(refineMesh)

STEPS="set few binary vertex skew wedge"

dictOf() {  # set name, directions -> refineMeshDict
    cat << EOF
FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }
set $1;
coordinateSystem global;
globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }
directions ( $2 );
useHexTopology true;
geometricCut false;
writeMesh false;
EOF
}

shearedCase() {  # copy, shear, directions -> a sheared block with cellSet c0
    local c=$1 s=$2 b
    b=$(python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_decompose_par2412_cases as m; print(m.BANNER, end='')")
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant"
    cat > "$c/system/controlDict" << EOF
${b}FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application refineMesh; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 10; writeCompression off;
timeFormat general; timePrecision 6;
EOF
    cat > "$c/system/fvSchemes" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    echo 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }' > "$c/system/fvSolution"
    cat > "$c/system/blockMeshDict" << EOF
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ( (0 0 0) (4 0 0) (4 3 0) (0 3 0) ($s 0 1) ($(python3 -c "print(4 + $s)") 0 1.3)
           ($(python3 -c "print(4 + $s)") 3 1) ($s 3 1.2) );
blocks ( hex (0 1 2 3 4 5 6 7) (4 3 3) simpleGrading (1 1.3 1) );
edges ();
boundary ( walls { type wall; faces ( (0 3 2 1) (4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) ); } );
EOF
    cat > "$c/system/topoSetDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( { name c0; type cellSet; action new; source boxToCell; box (-10 -10 -10) (100 100 100); } );
EOF
    cat > "$c/system/refineMeshDict" << EOF
FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }
set c0;
coordinateSystem global;
globalCoeffs { tan1 (1 0.1 0); tan2 (0 1 0.2); }
directions ( $3 );
useHexTopology false;
geometricCut true;
writeMesh false;
EOF
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    rm -f "$c"/log.*
}

wedgeCase() {  # copy, outer radius -> a 5-degree wedge about x with cellSet c0
    local c=$1
    shearedCase "$c" 0 tan1
    python3 - "$c/system/blockMeshDict" "$2" << 'PY'
import math, sys
r0, r1 = 0.2, float(sys.argv[2])
cs, sn = math.cos(math.radians(2.5)), math.sin(math.radians(2.5))
def v(x, r, s):
    return '(%r %r %r)' % (x, r * cs, s * r * sn)
pts = [v(0, r0, -1), v(4, r0, -1), v(4.3, r1, -1), v(0, r1, -1),
       v(0, r0, 1), v(4, r0, 1), v(4.3, r1, 1), v(0, r1, 1)]
body = ['FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }',
        'vertices ( ' + ' '.join(pts) + ' );',
        'blocks ( hex (0 1 2 3 4 5 6 7) (5 4 1) simpleGrading (1.4 1.2 1) );',
        'edges ();',
        'boundary',
        '(',
        '    front { type wedge; faces ( (0 3 2 1) ); }',
        '    back { type wedge; faces ( (4 5 6 7) ); }',
        '    walls { type wall; faces ( (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) ); }',
        ');']
open(sys.argv[1], 'w').write('\n'.join(body) + '\n')
PY
    sed -i 's/^globalCoeffs.*/globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }/' "$c/system/refineMeshDict"
    rm -rf "$c/constant/polyMesh"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    rm -f "$c"/log.*
}

prepare() {  # generated cases dir, copy, step -> meshed copy with sets
    local c=$2 more=0
    [ "$(basename "$1")" = control ] && more=0.01
    case $3 in
        vertex) shearedCase "$c" "$(python3 -c "print(0.9 + $more)")" "tan1 tan2"; return ;;
        skew) shearedCase "$c" "$(python3 -c "print(3.6 + $more)")" tan1; return ;;
        wedge) wedgeCase "$c" "$(python3 -c "print(1.1 + $more)")"; return ;;
    esac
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
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    rm -f "$c"/log.*
    case $3 in
        set) dictOf cBox "tan1 tan2 normal" > "$c/system/refineMeshDict" ;;
        few) dictOf cFew tan1 > "$c/system/refineMeshDict" ;;
        binary) sed -i 's/^writeFormat .*/writeFormat     binary;/' "$c/system/controlDict" ;;
    esac
}

argsOf() {  # step -> refineMesh options
    case $1 in
        binary) echo "" ;;
        *) echo "-dict system/refineMeshDict -overwrite" ;;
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
        (cd "$c" && "${REFINE[@]}" $(argsOf "$s") > log.refineMesh 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.refineMesh" "$c" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v refineMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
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
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.refineMesh; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== refineMesh2412 validation: PASS"; else echo "== refineMesh2412 validation: FAIL"; exit 1; fi

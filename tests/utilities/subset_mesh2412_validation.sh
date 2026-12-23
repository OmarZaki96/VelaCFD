#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's subsetMesh (polyMesh/pointMesh/boundary, sets in v2412
# form, "Adding exposed internal faces to existing/new patch: X", a new
# patch made for a missing -patch, v2412's mapper warnings, the patch types
# v2412 constructs, uniformFixedValue point patches evaluated on points new
# to the patch) against the files and logs v2412 wrote for the same
# synthetic case (stored gzipped in tests/utilities/data/subsetMesh2412; CI
# has no v2412). The case is make_decompose_par2412_cases.py's "cyclic"
# (cyclics, a cellZone, v2412 patch types), meshed by `vela blockMesh`,
# with cellSets from `vela topoSet` and a point field with
# uniformFixedValue patches:
#   bottom   keep -patch bottom -overwrite (fixedValue gaining faces)
#   front    keep -patch front -overwrite (uniformFixedValue on new points)
#   newPatch keep -patch newWall (a new patch, written to the next time)
#   default  keep -overwrite (oldInternalFaces)
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. `-patch top` (an inletOutlet whose
# inletValue v2412 leaves uninitialised on the exposed faces) must be
# refused. Must-fail control: the case with one vertex of "cyclic" moved
# by 0.01 must FAIL. MAKE_REFERENCE=1 with v2412 sourced rewrites the
# reference.
#
# Usage: tests/utilities/subset_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "subset_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: subset_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/subsetMesh2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

SUBSET=("$BUILD/vela" subsetMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && SUBSET=(subsetMesh)

STEPS="bottom front newPatch default"

prepare() {  # generated cases dir, copy -> meshed copy with sets and fields
    local c=$2
    rm -rf "$c" && cp -r "$1/cyclic" "$c"
    rm -rf "$c/0/finite-area" "$c/system/finite-area" "$c/args" "$c/faMesh"
    # (subsetMesh v2412 reads system/fvSchemes in full.)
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
    { name keep; type cellSet; action new; source boxToCell; box (-1 -1 -1) (0.55 0.62 1); }
    { name few; type cellSet; action new; source boxToCell; box (-1 -1 -1) (0.3 0.3 1); }
);
EOF
    cat > "$c/0/pointDisplacement" << 'EOF'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    left { type cyclic; }
    right { type cyclic; }
    bottom { type fixedValue; value uniform (0 0 0); }
    top { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (0.2 0 0))); }
    front { type uniformFixedValue; uniformValue table ((0 (0.1 0 0)) (1 (0.2 0 0))); }
    back { type zeroGradient; }
}
EOF
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && python3 post.py &&
        "$BUILD/vela" topoSet > log.topoSet 2>&1)
    rm -f "$c/post.py" "$c"/log.*
}

logBody() {  # log -> the log from "Create time" on
    sed -n '/^Create time/,$p' "$1"
}

run() {  # generated cases dir, out dir
    local g=$1 o=$2 s c args
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c"
        case $s in
            bottom) args=(keep -patch bottom -overwrite) ;;
            front) args=(keep -patch front -overwrite) ;;
            newPatch) args=(keep -patch newWall) ;;
            default) args=(keep -overwrite) ;;
        esac
        (cd "$c" && "${SUBSET[@]}" "${args[@]}" > log.subsetMesh 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.subsetMesh" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v subsetMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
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
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.subsetMesh; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== -patch top (inletValue uninitialised on the exposed faces in v2412) must be refused"
prepare "$WORK/cases" "$WORK/refuse"
rc=0
(cd "$WORK/refuse" && "${SUBSET[@]}" keep -patch top -overwrite > log.subsetMesh 2>&1) || rc=$?
if [ $rc = 2 ]; then echo "PASS refused: $(tail -n 1 "$WORK/refuse/log.subsetMesh")"; else echo "FAIL: exit $rc, not refused"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== subsetMesh2412 validation: PASS"; else echo "== subsetMesh2412 validation: FAIL"; exit 1; fi
